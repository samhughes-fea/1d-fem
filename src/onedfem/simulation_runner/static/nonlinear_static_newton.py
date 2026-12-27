# simulation_runner/static/nonlinear_static_newton.py
# The Newton-Raphson iteration of the nonlinear static runner, and its history file.

import csv
import logging
import numpy as np
import os
from scipy.sparse import coo_matrix

from onedfem.processing import (
    NonlinearEquilibriumIterationRecord,
    ROUND_OFF_STEP_EPS,
    solve_newton_equilibrium,
)

logger = logging.getLogger("onedfem.simulation_runner.static.nonlinear_static_simulation")

# Inner names, for this repository's other directories (docs/d/D4_testing.md, section 12).
__all__ = ["NonlinearStaticNewtonSteps"]


def _to_coo(Ke):
    """Convert element stiffness to COO for assembly."""
    if hasattr(Ke, "tocoo"):
        return Ke.tocoo() if not isinstance(Ke, coo_matrix) else Ke
    return coo_matrix(np.asarray(Ke, dtype=np.float64))


class NonlinearStaticNewtonSteps:
    """The Newton-Raphson steps of ``NonlinearStaticSimulationRunner``: the tangent and
    internal force of the current state, follower loads, the load schedule, the condensed
    residual and the iteration itself, with ``newton_history.csv``. A mixin: it uses the
    runner's elements, settings and solver steps."""

    def _init_newton_history_csv(self) -> None:
        """Create ``logs/newton_history.csv`` with header (one row per global Newton iteration)."""
        path = os.path.join(self.logs_dir, "newton_history.csv")
        os.makedirs(self.logs_dir, exist_ok=True)
        with open(path, "w", newline="", encoding="utf-8") as f:
            csv.writer(f).writerow(
                [
                    "load_increment_index",
                    "load_factor",
                    "newton_iter",
                    "norm_R_full",
                    "norm_F_cond",
                    "threshold",
                    "norm_delta_u",
                    "alpha",
                    "residual_ok",
                ]
            )

    def _append_newton_history_row(
        self,
        *,
        load_increment_index: int,
        load_factor: float,
        newton_iter: int,
        norm_R_full: float,
        norm_F_cond: float,
        threshold: float,
        norm_delta_u: float,
        alpha: float,
        residual_ok: bool,
    ) -> None:
        path = os.path.join(self.logs_dir, "newton_history.csv")
        with open(path, "a", newline="", encoding="utf-8") as f:
            csv.writer(f).writerow(
                [
                    load_increment_index,
                    f"{load_factor:.17e}",
                    newton_iter,
                    f"{norm_R_full:.17e}",
                    f"{norm_F_cond:.17e}",
                    f"{threshold:.17e}",
                    f"{norm_delta_u:.17e}",
                    f"{alpha:.17e}",
                    int(residual_ok),
                ]
            )

    # -------------------------------------------------------------------------
    # NEWTON HELPERS
    # -------------------------------------------------------------------------

    def _build_K_T_and_F_int(self, U_global: np.ndarray):
        """Build lists of tangent stiffness and internal force for current U (for Newton step)."""
        K_T_list = []
        F_int_list = []
        for i, elem in enumerate(self.elements):
            dof_map = elem.assemble_global_dof_indices()
            U_e = np.asarray(U_global[dof_map], dtype=np.float64).ravel()
            if hasattr(elem, "tangent_stiffness_matrix") and hasattr(elem, "internal_force_vector"):
                K_T_list.append(_to_coo(elem.tangent_stiffness_matrix(U_e)))
                F_int_list.append(np.asarray(elem.internal_force_vector(U_e), dtype=np.float64).ravel())
            else:
                Ke = self.element_stiffness_matrices[i]
                K_T_list.append(_to_coo(Ke))
                Ke_dense = Ke.toarray() if hasattr(Ke, "toarray") else np.asarray(Ke)
                F_int_list.append(Ke_dense @ U_e)
        return K_T_list, F_int_list

    def _update_ul_reference_configurations(self, U_global: np.ndarray) -> None:
        """After a converged increment, UL elements take the current geometry as the new reference.

        The element implements ``update_reference_configuration(U_e)``; the runner only decides when.
        """
        U_global = np.asarray(U_global, dtype=np.float64).ravel()
        for elem in self.elements:
            fn = getattr(elem, "update_reference_configuration", None)
            if not callable(fn):
                continue
            dof_map = elem.assemble_global_dof_indices()
            U_e = U_global[dof_map]
            fn(U_e)

    def _add_follower_loads(self, U_global: np.ndarray, R_global: np.ndarray, lam: float) -> np.ndarray:
        """Follower loads (``follower_load.txt``, ``onedfem.processing.static.follower_loads``): add
        ``lam g(U)`` to the residual and their load stiffness ``lam K_L(U)`` to ``K_global``."""
        rows = getattr(self, "follower_load_rows", None)
        if rows is None or not np.size(rows):
            return R_global
        fl = getattr(self, "_follower_loads", None)
        if fl is None:
            from onedfem.processing import FollowerLoads

            fl = self._follower_loads = FollowerLoads(
                rows, self.grid_dictionary["coordinates"], self.dof_per_node, self.total_dof)
        self.K_global = (self.K_global + lam * fl.stiffness(U_global)).tocsr()
        return R_global + lam * fl.forces(U_global)

    def _compute_load_factors(self) -> np.ndarray:
        """Return monotonic λ schedule for incremental loading (0 < λ ≤ 1)."""
        if self.nonlinear_load_factors is not None:
            arr = np.asarray(self.nonlinear_load_factors, dtype=np.float64).ravel()
            if arr.size == 0:
                raise ValueError("nonlinear.load_factors must be non-empty when set")
            return arr
        n = max(1, self.nonlinear_num_increments)
        return np.linspace(1.0 / n, 1.0, n)

    def _condensed_residual_norm(self, U_global: np.ndarray, F_ext_global: np.ndarray) -> float:
        """‖F_cond‖ for residual R = F_ext - F_int(U) after BC and condensation."""
        K_T_list, F_int_list = self._build_K_T_and_F_int(U_global)
        self.assemble_global_system(
            self.primary_results_dir,
            element_stiffness_matrices=K_T_list,
            element_force_vectors=F_int_list,
        )
        F_int_global = np.asarray(self.F_global, dtype=np.float64).ravel()
        R_global = F_ext_global - F_int_global
        R_global = self._add_follower_loads(U_global, R_global, float(getattr(self, "last_load_factor", 1.0)))
        self.modify_global_system(
            self.K_global,
            R_global,
            self.local_global_dof_map,
            self.primary_results_dir,
            prescribed_displacements=getattr(self, "prescribed_displacements", None),
        )
        R_mod = self.F_mod
        self.condense_modified_system(
            self.K_mod,
            np.asarray(R_mod).ravel(),
            self.fixed_dofs,
            self.local_global_dof_map,
            self.primary_results_dir,
            base_tol=self.condensation_config.get("base_tol", 1e-12),
        )
        return float(np.linalg.norm(np.asarray(self.F_cond, dtype=np.float64).ravel()))

    def _newton_raphson_solve(
        self,
        F_ext_global: np.ndarray,
        U_global: np.ndarray,
        load_factor: float,
    ) -> tuple[np.ndarray, np.ndarray | None, bool]:
        """
        Newton–Raphson for fixed external load F_ext_global and starting displacement U_global.

        Returns
        -------
        U_global, delta_U_cond, converged
        """
        def build_system(current_U: np.ndarray) -> tuple[float, float, np.ndarray]:
            with self.monitor.stage("NewtonBuildKT_Fint"):
                K_T_list, F_int_list = self._build_K_T_and_F_int(current_U)

            with self.monitor.stage("NewtonAssemble"):
                self.assemble_global_system(
                    self.primary_results_dir,
                    element_stiffness_matrices=K_T_list,
                    element_force_vectors=F_int_list,
                )
                F_int_global = np.asarray(self.F_global, dtype=np.float64).ravel()

            R_global = F_ext_global - F_int_global
            R_global = self._add_follower_loads(current_U, R_global, float(load_factor))

            with self.monitor.stage("NewtonModify"):
                self.modify_global_system(
                    self.K_global,
                    R_global,
                    self.local_global_dof_map,
                    self.primary_results_dir,
                    prescribed_displacements=getattr(self, "prescribed_displacements", None),
                )
                R_mod = self.F_mod

            with self.monitor.stage("NewtonCondense"):
                self.condense_modified_system(
                    self.K_mod,
                    np.asarray(R_mod).ravel(),
                    self.fixed_dofs,
                    self.local_global_dof_map,
                    self.primary_results_dir,
                    base_tol=self.condensation_config.get("base_tol", 1e-12),
                )

            F_cond_arr = np.asarray(self.F_cond, dtype=np.float64).ravel()
            norm_R_conv = float(np.linalg.norm(F_cond_arr))
            norm_R_full = float(np.linalg.norm(R_global))
            return norm_R_full, norm_R_conv, R_global

        def solve_condensed_step(iteration: int, lam: float) -> np.ndarray:
            with self.monitor.stage("NewtonSolve"):
                delta = self.solve_condensed_system(
                    self.K_cond,
                    self.F_cond,
                    self.primary_results_dir,
                    solver_name=self.solver_config.get("type", "cg"),
                    preconditioner="auto",
                    tolerance=self.solver_config.get("tolerance", 1e-6),
                    max_iterations=self.solver_config.get("max_iterations", 1000),
                    restart=self.solver_config.get("restart", 20),
                    ilu_drop_tol=self.solver_config.get("ilu_drop_tol", 1e-6),
                    ilu_fill_factor=self.solver_config.get("ilu_fill_factor", 1.0),
                    disable_scaling=self.solver_config.get("disable_scaling", False),
                    load_increment_index=self.load_increment_index,
                    newton_iter=iteration,
                    load_factor=float(lam),
                )
            if delta is None:
                raise RuntimeError("Newton step solve failed")
            return delta

        def reconstruct_delta(delta_U_cond: np.ndarray) -> np.ndarray:
            with self.monitor.stage("NewtonReconstruct"):
                return self.reconstruct_global_system(
                    self.condensed_dofs,
                    delta_U_cond,
                    self.total_dof,
                    self.primary_results_dir,
                    fixed_dofs=self.fixed_dofs,
                    inactive_dofs=self.inactive_dofs,
                    local_global_dof_map=self.local_global_dof_map,
                )

        def on_iteration(record: NonlinearEquilibriumIterationRecord) -> None:
            logger.info(
                "Newton iter %d: ||R||_full=%.4e ||F_cond||=%.4e (vs thr=%.4e) ||delta_U||=%.4e alpha=%.4e",
                record.newton_iter,
                record.norm_R_full,
                record.norm_F_cond,
                record.threshold,
                record.norm_delta_u,
                record.alpha,
            )
            self.newton_iterations_total += 1
            self.last_norm_F_cond = record.norm_F_cond
            self._append_newton_history_row(
                load_increment_index=record.load_increment_index,
                load_factor=record.load_factor,
                newton_iter=record.newton_iter,
                norm_R_full=record.norm_R_full,
                norm_F_cond=record.norm_F_cond,
                threshold=record.threshold,
                norm_delta_u=record.norm_delta_u,
                alpha=record.alpha,
                residual_ok=record.residual_ok,
            )

        result = solve_newton_equilibrium(
            U_global=U_global,
            F_ext_global=F_ext_global,
            load_factor=float(load_factor),
            load_increment_index=self.load_increment_index,
            newton_tol=self.newton_tol,
            newton_max_iter=self.newton_max_iter,
            newton_tol_delta_u=self.newton_tol_delta_u,
            newton_relative_tol=self.newton_relative_tol,
            newton_relative_reference=self.newton_relative_reference,
            build_system=build_system,
            solve_condensed_step=solve_condensed_step,
            reconstruct_delta=reconstruct_delta,
            condensed_residual_norm=self._condensed_residual_norm,
            iteration_callback=on_iteration,
            line_search_enabled=self.nonlinear_line_search,
            line_search_shrink=self.nonlinear_line_search_shrink,
            line_search_max_backtracks=self.nonlinear_line_search_max_backtracks,
        )
        if result.converged and result.round_off_floor:
            logger.info(
                "Newton converged at iteration %d at the round-off floor: ||F_cond||=%.4e stalled above "
                "the tolerance with a correction below %g eps ||U||",
                result.iterations_used,
                result.last_norm_F_cond,
                ROUND_OFF_STEP_EPS,
            )
        elif result.converged:
            logger.info("Newton converged at iteration %d", result.iterations_used)
        else:
            logger.warning("Newton did not converge within %d iterations", self.newton_max_iter)
        return result.U_global, result.delta_U_cond, result.converged
