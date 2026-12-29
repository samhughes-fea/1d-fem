from __future__ import annotations

import logging
import os

import numpy as np

from onedfem.processing import (
    BendingMeshCheck,
    ImperfectionConfig,
    append_continuation_displacements_row,
    append_continuation_history_row,
    seed_initial_imperfection,
    write_continuation_displacements_header,
    write_continuation_history_header,
    write_continuation_summary,
    ArcLengthSystem,
    arc_length_step,
)
from onedfem.simulation_runner.static import NonlinearStaticSimulationRunner

logger = logging.getLogger(__name__)


class NonlinearBucklingSimulationRunner:
    """Nonlinear buckling: load control or arc-length continuation (U13)."""

    def __init__(self, settings: dict, job_name: str):
        self.settings = settings
        self.job_name = job_name
        self.simulation_settings = settings.get("simulation_settings") or {}
        self.job_results_dir = settings.get("job_results_dir")
        self.primary_results_dir = os.path.join(self.job_results_dir, "primary_results")
        self.diagnostics_dir = os.path.join(self.job_results_dir, "diagnostics")
        self.nlb_results_dir = os.path.join(self.primary_results_dir, "nonlinear_buckling_results")

    def _build_nonlinear_settings(self) -> dict:
        sim = dict(self.simulation_settings)
        buckling = dict(sim.get("buckling") or {})
        nonlinear = dict(sim.get("nonlinear") or {})
        # [Buckling] keys win over the [Nonlinear] defaults the parser fills in.
        for key in ("num_increments", "load_factors", "line_search", "line_search_max_backtracks",
                    "line_search_shrink"):
            if buckling.get(key) is not None:
                nonlinear[key] = buckling[key]
        sim["nonlinear"] = nonlinear
        return sim

    def _continuation_method(self) -> str:
        buckling = dict(self.simulation_settings.get("buckling") or {})
        method = str(buckling.get("continuation_method", "load_control")).strip().lower()
        if method not in {"load_control", "arc_length"}:
            raise ValueError("buckling.continuation_method must be 'load_control' or 'arc_length'")
        return method

    def _arc_length_settings(self) -> tuple[float, float, int]:
        """``arc_length_radius`` (the arc length Δl, required), ``arc_length_alpha_scale`` (ψ,
        0 for the cylindrical constraint) and ``arc_length_max_cuts`` (halvings of Δl per step)."""
        buckling = dict(self.simulation_settings.get("buckling") or {})
        if buckling.get("arc_length_radius") is None:
            raise ValueError("continuation_method = arc_length needs arc_length_radius in [Buckling]")
        radius = float(buckling["arc_length_radius"])
        if radius <= 0.0:
            raise ValueError("arc_length_radius must be positive")
        alpha_scale = float(buckling.get("arc_length_alpha_scale") or 0.0)
        max_cuts = int(buckling.get("arc_length_max_cuts") or 8)
        return radius, alpha_scale, max_cuts

    def _imperfection_settings(self) -> tuple[str | None, int, float]:
        buckling = dict(self.simulation_settings.get("buckling") or {})
        source = buckling.get("imperfection_source")
        if source is None:
            return None, 0, 0.0
        source_s = str(source).strip().lower()
        mode_index = int(buckling.get("imperfection_mode_index", 0))
        scale = float(buckling.get("imperfection_scale", 0.0))
        return source_s, mode_index, scale

    def run(self) -> None:
        if not self.job_results_dir:
            raise ValueError("NonlinearBucklingSimulationRunner requires job_results_dir in settings")
        os.makedirs(self.diagnostics_dir, exist_ok=True)
        os.makedirs(self.nlb_results_dir, exist_ok=True)

        runner = NonlinearStaticSimulationRunner(
            elements=self.settings["elements"],
            grid_dictionary=self.settings["grid_dictionary"],
            element_dictionary=self.settings["element_dictionary"],
            material_dictionary=self.settings["material_dictionary"],
            section_dictionary=self.settings["section_dictionary"],
            point_load_array=self.settings["point_load_array"],
            distributed_load_array=self.settings["distributed_load_array"],
            element_objects=self.settings["element_objects"],
            force_objects=self.settings["force_objects"],
            job_name=self.job_name,
            job_results_dir=self.job_results_dir,
            simulation_settings=self._build_nonlinear_settings(),
        )
        # The job's supports (SV-003): without them ModifyGlobalSystem clamps DOFs 0-5.
        runner.prescribed_displacements = self.settings.get("prescribed_displacement_dict")
        runner.setup_simulation()
        runner.prepare_local_system(job_results_dir=runner.primary_results_dir)
        runner.assemble_global_system(runner.primary_results_dir)
        F_ext_full = np.asarray(runner.F_global, dtype=np.float64).ravel()

        U_global = np.zeros(runner.total_dof, dtype=np.float64)
        if runner.prescribed_displacements is not None:
            gd = np.asarray(runner.prescribed_displacements["global_dof"], dtype=np.int32)
            val = np.asarray(runner.prescribed_displacements["value"], dtype=np.float64)
            U_global[gd] = val
        source, mode_index, scale = self._imperfection_settings()
        U_global, imperfection_meta = seed_initial_imperfection(
            job_name=self.job_name,
            primary_results_dir=self.primary_results_dir,
            job_results_dir=self.job_results_dir,
            U_global=U_global,
            config=ImperfectionConfig(source=source, mode_index=mode_index, scale=scale),
        )

        load_factors = np.asarray(runner._compute_load_factors(), dtype=np.float64)
        continuation_method = self._continuation_method()
        history_path = os.path.join(self.nlb_results_dir, "continuation_history.csv")
        displacements_path = os.path.join(self.nlb_results_dir, "continuation_displacements.csv")
        write_continuation_history_header(history_path)
        write_continuation_displacements_header(displacements_path, runner.total_dof)
        append_continuation_displacements_row(displacements_path, 0, 0.0, U_global)
        tip_dof = int(max(0, runner.total_dof - runner.dof_per_node))
        self._mesh_check = BendingMeshCheck(runner.elements)
        if continuation_method == "arc_length":
            completed, last_load_factor, extra = self._run_arc_length(
                runner, U_global, F_ext_full, load_factors, history_path, displacements_path, tip_dof)
        else:
            completed, last_load_factor, extra = self._run_load_control(
                runner, U_global, F_ext_full, load_factors, history_path, displacements_path, tip_dof)
        self._mesh_check.warn()

        summary = {
            "job_name": self.job_name,
            "continuation_method": continuation_method,
            "increments_requested": int(len(load_factors)),
            "increments_completed": int(completed),
            "last_load_factor": float(last_load_factor),
            "history_csv": os.path.relpath(history_path, self.job_results_dir).replace("\\", "/"),
            "displacements_csv": os.path.relpath(displacements_path, self.job_results_dir).replace("\\", "/"),
            **extra,
        }
        if imperfection_meta is not None:
            summary["imperfection"] = imperfection_meta
        summary_path = os.path.join(self.diagnostics_dir, "nonlinear_buckling_summary.json")
        write_continuation_summary(summary_path, summary)
        diag_log = os.path.join(self.diagnostics_dir, "nonlinear_buckling_diagnostic.log")
        with open(diag_log, "w", encoding="utf-8") as f:
            f.write(
                f"Nonlinear buckling continuation ({continuation_method}).\n"
                f"increments_completed={completed}\n"
                f"history_csv={summary['history_csv']}\n"
                "See docs/u/U13_nonlinear_buckling.md\n"
            )
        logger.info("Nonlinear buckling continuation history written to %s", history_path)

    def _run_load_control(self, runner, U_global, F_ref, load_factors, history_path, displacements_path, tip_dof):
        """Newton at each load factor of the schedule, each from the last converged state."""
        completed, last = 0, 0.0
        for zero_i, lam in enumerate(load_factors):
            inc_i = zero_i + 1
            runner.load_increment_index = inc_i
            runner.last_load_factor = float(lam)
            before = runner.newton_iterations_total
            U_new, _, converged = runner._newton_raphson_solve(float(lam) * F_ref, U_global, float(lam))
            append_continuation_history_row(
                path=history_path, increment_index=inc_i, load_factor=float(lam), converged=bool(converged),
                iterations_used=int(runner.newton_iterations_total - before), residual_norm=runner.last_norm_F_cond,
                tip_dof=tip_dof, tip_displacement=float(U_new[tip_dof]) if runner.total_dof else 0.0,
                continuation_method="load_control", predictor_load_factor=float(lam))
            if not converged:
                break
            U_global = U_new
            runner._update_ul_reference_configurations(U_global)
            self._mesh_check.update(U_global)
            append_continuation_displacements_row(displacements_path, inc_i, float(lam), U_global)
            completed, last = inc_i, float(lam)
        return completed, last, {}

    def _run_arc_length(self, runner, U_global, F_ref, load_factors, history_path, displacements_path, tip_dof):
        """Crisfield arc length (``arc_length_step``): at most ``num_increments`` steps, stopping
        once the load factor passes the last one of the schedule. A step that fails is retried
        with half the radius, up to ``arc_length_max_cuts`` times; after a converged step the
        radius grows back by a factor of two towards ``arc_length_radius``."""
        radius0, psi, max_cuts = self._arc_length_settings()
        pd = runner.prescribed_displacements
        if pd is not None and np.any(np.abs(np.asarray(pd["value"], dtype=np.float64)) > 0.0):
            raise ValueError("continuation_method = arc_length needs supports with zero prescribed displacement")
        lam_end = float(load_factors[-1])
        n_steps = int(len(load_factors))

        def system(U_state: np.ndarray, lam_state: float) -> ArcLengthSystem:
            K_T_list, F_int_list = runner._build_K_T_and_F_int(U_state)
            runner.assemble_global_system(runner.primary_results_dir, element_stiffness_matrices=K_T_list,
                                          element_force_vectors=F_int_list)
            R_global = float(lam_state) * F_ref - np.asarray(runner.F_global, dtype=np.float64).ravel()
            runner.modify_global_system(runner.K_global, R_global, runner.local_global_dof_map,
                                        runner.primary_results_dir, prescribed_displacements=pd)
            runner.condense_modified_system(runner.K_mod, np.asarray(runner.F_mod).ravel(), runner.fixed_dofs,
                                            runner.local_global_dof_map, runner.primary_results_dir,
                                            base_tol=runner.condensation_config.get("base_tol", 1e-12))
            dofs = np.asarray(runner.condensed_dofs, dtype=np.int64)
            return ArcLengthSystem(K=runner.K_cond, R=np.asarray(runner.F_cond, dtype=np.float64).ravel(),
                                   F_ref=F_ref[dofs], dofs=dofs)

        def on_iteration(record):
            runner.newton_iterations_total += 1
            runner.last_norm_F_cond = record.norm_F_cond

        # A seeded start (imperfection_*) is not in equilibrium at λ = 0; the arc would have to
        # absorb that residual in its first step. Bring it to equilibrium first, as the first
        # Newton solve of load control does.
        extra_start = {}
        r0 = system(U_global, 0.0)
        if float(np.linalg.norm(r0.R)) > float(runner.newton_tol):
            U_eq, _, ok = runner._newton_raphson_solve(np.zeros_like(F_ref), U_global, 0.0)
            if not ok:
                raise RuntimeError("arc length: the seeded start does not reach equilibrium at zero load")
            extra_start = {"start_equilibrated": True,
                           "start_shift": float(np.linalg.norm(U_eq - U_global))}
            U_global = U_eq
        lam, radius, previous = 0.0, radius0, None
        completed, cuts_total, stop = 0, 0, "num_increments"
        for inc_i in range(1, n_steps + 1):
            runner.load_increment_index = inc_i
            cuts = 0
            while True:
                res = arc_length_step(
                    U_prev=U_global, load_factor_prev=lam, radius=radius, psi=psi, previous_increment=previous,
                    system=system, newton_tol=float(runner.newton_tol),
                    newton_relative_tol=runner.newton_relative_tol,
                    newton_tol_delta_u=float(runner.newton_tol_delta_u),
                    newton_max_iter=int(runner.newton_max_iter), load_increment_index=inc_i,
                    iteration_callback=on_iteration)
                if res.converged or cuts >= max_cuts:
                    break
                cuts += 1
                radius *= 0.5
                logger.info("Arc-length step %d did not converge; radius cut to %.4g", inc_i, radius)
            cuts_total += cuts
            append_continuation_history_row(
                path=history_path, increment_index=inc_i, load_factor=float(res.load_factor),
                converged=bool(res.converged), iterations_used=int(res.iterations_used),
                residual_norm=res.last_norm_F_cond, tip_dof=tip_dof,
                tip_displacement=float(res.U_global[tip_dof]) if runner.total_dof else 0.0,
                continuation_method="arc_length", predictor_load_factor=float(res.predictor_load_factor))
            if not res.converged:
                stop = "step_failed"
                break
            previous = (res.U_global - U_global, float(res.load_factor) - lam)
            U_global, lam = res.U_global, float(res.load_factor)
            runner._update_ul_reference_configurations(U_global)
            self._mesh_check.update(U_global)
            runner.last_load_factor = lam
            append_continuation_displacements_row(displacements_path, inc_i, lam, U_global)
            completed = inc_i
            radius = min(radius0, 2.0 * radius)
            if lam >= lam_end:
                stop = "load_factor_reached"
                break
        extra = {"arc_length_radius": float(radius0), "arc_length_alpha_scale": float(psi),
                 "arc_length_cuts": int(cuts_total), "stop_reason": stop, **extra_start}
        return completed, lam, extra
