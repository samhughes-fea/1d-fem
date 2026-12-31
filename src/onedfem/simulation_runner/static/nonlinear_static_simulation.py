# simulation_runner/static/nonlinear_static_simulation.py
# Nonlinear (geometric) static finite element analysis (Newton–Raphson iteration).

import datetime
import logging
import numpy as np
import os
from pathlib import Path

# Diagnostics
from onedfem.processing import BendingMeshCheck, RuntimeMonitorTelemetry

# Operations
from onedfem.processing import (
    PrepareLocalSystem,
    AssembleGlobalSystem,
    ModifyGlobalSystem,
    CondenseModifiedSystem,
    SolveCondensedSystem,
    ReconstructGlobalSystem,
    DisassembleGlobalSystem,
)

# Results: containers
from onedfem.processing import (
    GlobalResults,
    ElementalResults,
    NodalResults,
    GaussianResults,
    PrimaryResultSet,
    SecondaryResultSet,
    IndexMapSet,
)

# Results: compute
from onedfem.processing import ElementFormulationProcessor, PrimaryResultsOrchestrator
# Results: save
from onedfem.processing import (
    SavePrimaryResults,
    SavePrimaryResultsSummary,
    SaveIndexMaps,
    compute_secondary_result_set,
    compute_tertiary_result_set,
    save_secondary_outputs,
    save_tertiary_outputs,
    build_converged_formulation_cache,
    write_nonlinear_static_tip_history_summary,
)

from .nonlinear_static_newton import NonlinearStaticNewtonSteps

logger = logging.getLogger(__name__)


class NonlinearStaticSimulationRunner(NonlinearStaticNewtonSteps):
    """
    Nonlinear static finite element analysis via Newton–Raphson:
    R = F_ext - F_int(U), solve K_T(U) @ delta_U = R, U += delta_U until convergence.
    Supports mixed meshes (linear and nonlinear elements).
    """

    def __init__(
        self,
        elements,
        grid_dictionary,
        element_dictionary,
        material_dictionary,
        section_dictionary,
        point_load_array,
        distributed_load_array,
        element_objects,
        force_objects,
        job_name,
        job_results_dir,
        simulation_settings=None,
    ):
        from onedfem.processing import (
            FormulationResultSet,
            strict_shape_functions_validation_from_env,
            validate_shape_functions_populated,
        )

        self.elements = elements
        self.grid_dictionary = grid_dictionary
        self.element_dictionary = element_dictionary
        self.material_dictionary = material_dictionary
        self.section_dictionary = section_dictionary
        self.point_load_array = point_load_array
        self.distributed_load_array = distributed_load_array
        self.job_name = job_name

        self.formulation_cache = FormulationResultSet(
            element_objects=list(element_objects),
            force_objects=list(force_objects),
        )
        validate_shape_functions_populated(
            self.formulation_cache.element_objects,
            self.formulation_cache.force_objects,
            strict=strict_shape_functions_validation_from_env(),
        )

        # Initial K_e and F_e (nonlinear elements return tangent at U=0 and F_e from loads)
        self.element_stiffness_matrices = np.array([obj.K_e for obj in element_objects], dtype=object)
        self.element_force_vectors = np.array([obj.F_e for obj in force_objects], dtype=object)

        self.results_root = job_results_dir
        self.primary_results_dir = os.path.join(self.results_root, "primary_results")
        self.secondary_results_dir = os.path.join(self.results_root, "secondary_results")
        self.tertiary_results_dir = os.path.join(self.results_root, "tertiary_results")
        self.maps_dir = os.path.join(self.results_root, "maps")
        self.logs_dir = os.path.join(self.results_root, "logs")
        self.diagnostics_dir = os.path.join(self.results_root, "diagnostics")

        self.monitor = RuntimeMonitorTelemetry(job_results_dir=self.primary_results_dir)

        self.primary_results_set = PrimaryResultSet(
            gaussian_results=GaussianResults(),
            nodal_results=NodalResults(),
            elemental_results=ElementalResults(),
            global_results=GlobalResults(),
        )
        self.secondary_results_set = SecondaryResultSet(
            gaussian_results=GaussianResults(),
            nodal_results=NodalResults(),
            elemental_results=ElementalResults(),
            global_results=GlobalResults(),
        )
        self.maps = IndexMapSet()

        # Validate mesh and element data
        if len(self.elements) == 0 or not self.element_dictionary or not self.grid_dictionary:
            logger.error("❌ Error: Missing elements or mesh data in constructor!")
            raise ValueError("❌ Error: Missing elements or mesh data!")

        if "ids" in self.grid_dictionary:
            self.node_ids = self.grid_dictionary["ids"]
        elif "nodes" in self.grid_dictionary and "ids" in self.grid_dictionary["nodes"]:
            self.node_ids = self.grid_dictionary["nodes"]["ids"]
        else:
            raise KeyError("grid_dictionary must contain an 'ids' array of node IDs")

        from onedfem.pre_processing import mesh_dof_per_node

        _dpn = mesh_dof_per_node(self.element_dictionary)
        self.dof_per_node = _dpn
        self.total_dof = len(self.node_ids) * _dpn
        logger.debug(
            "Total DOFs initialised: %d (nodes %d × %d)",
            self.total_dof,
            len(self.node_ids),
            _dpn,
        )
# -----------------------------------------------------------------------

        simulation_settings = simulation_settings or {}
        self.solver_config = simulation_settings.get("solver", {
            "type": "cg",
            "tolerance": 1e-6,
            "max_iterations": 1000,
            "restart": 20,
            "ilu_drop_tol": 1e-6,
            "ilu_fill_factor": 1.0,
            "disable_scaling": False,
        })
        self.condensation_config = simulation_settings.get("condensation", {"base_tol": 1e-12})
        self.integration_config = simulation_settings.get("integration", {})
        self.output_config = simulation_settings.get("output", {})

        # Newton–Raphson settings
        newton = simulation_settings.get("newton", {})
        self.newton_tol = float(newton.get("tolerance", 1e-8))
        self.newton_max_iter = int(newton.get("max_iterations", 50))
        self.newton_tol_delta_u = float(newton.get("tolerance_delta_u", 1e-10))
        rel = newton.get("relative_tolerance", None)
        self.newton_relative_tol = None if rel is None else float(rel)
        ref_mode = str(newton.get("relative_reference", "first_residual")).lower().strip()
        if ref_mode not in ("first_residual", "external_force"):
            raise ValueError(
                "newton.relative_reference must be 'first_residual' or 'external_force', "
                f"got {ref_mode!r}",
            )
        self.newton_relative_reference = ref_mode

        nl = simulation_settings.get("nonlinear", {})
        self.nonlinear_num_increments = int(nl.get("num_increments", 1))
        lf = nl.get("load_factors", None)
        self.nonlinear_load_factors = lf if lf is None else list(lf)
        self.nonlinear_line_search = bool(nl.get("line_search", False))
        self.nonlinear_line_search_max_backtracks = int(nl.get("line_search_max_backtracks", 6))
        self.nonlinear_line_search_shrink = float(nl.get("line_search_shrink", 0.5))

        self.prescribed_displacements = None
        self.newton_converged = False
        self.load_increment_index = 0
        self.last_load_factor = 1.0
        self.last_norm_F_cond = None
        self.newton_iterations_total = 0
        self.load_increments_completed = 0
        self.load_increments_requested = 0
        self.load_factor_reached = 0.0
        self.result_status = None
        self._validation_tip_history = []

        # Intermediate system storage
        self.K_global = None
        self.F_global = None
        self.K_mod = None
        self.F_mod = None
        self.fixed_dofs = None
        self.condensed_dofs = None
        self.inactive_dofs = None
        self.K_cond = None
        self.F_cond = None
        self.U_cond = None
        self.U_global = None
        self.local_global_dof_map = None

    def setup_simulation(self):
        """Create the necessary output directory structure."""
        logger.info("✅ Setting up nonlinear static simulation for job: %s...", self.job_name)
        os.makedirs(self.primary_results_dir, exist_ok=True)
        os.makedirs(self.secondary_results_dir, exist_ok=True)
        os.makedirs(self.tertiary_results_dir, exist_ok=True)
        os.makedirs(self.maps_dir, exist_ok=True)
        os.makedirs(self.logs_dir, exist_ok=True)
        os.makedirs(self.diagnostics_dir, exist_ok=True)
        logger.info("📁 Results will be saved to: %s", self.results_root)

    # -------------------------------------------------------------------------
    # 0) PREPARE LOCAL SYSTEM
    # -------------------------------------------------------------------------

    def prepare_local_system(self, job_results_dir: str):
        """
        Validate and format local element stiffness matrices (Ke) and force vectors (Fe)
        using the PrepareLocalSystem helper for assembly.

        Parameters
        ----------
        job_results_dir : str
            Directory for logging local system processing.

        Returns
        -------
        element_stiffness_matrices : list of scipy.sparse.coo_matrix
        element_force_vectors : list of numpy.ndarray
        """
        logger.info("📦 Preparing local element stiffness matrices and force vectors...")

        preparer = PrepareLocalSystem(
            Ke_raw=self.element_stiffness_matrices,
            Fe_raw=self.element_force_vectors,
            job_results_dir=job_results_dir,
        )

        try:
            Ke_formatted, Fe_formatted = preparer.validate_and_format()
        except Exception:
            logger.error("❌ Local system preparation failed – see prepare_local_system.log for details")
            raise

        self.element_stiffness_matrices = Ke_formatted
        self.element_force_vectors = Fe_formatted

        logger.info("✅ Local element systems validated and formatted for assembly")
        return Ke_formatted, Fe_formatted

    # -------------------------------------------------------------------------
    # 1) ASSEMBLE GLOBAL SYSTEM
    # -------------------------------------------------------------------------

    def assemble_global_system(
        self,
        job_results_dir: str,
        *,
        element_stiffness_matrices=None,
        element_force_vectors=None,
    ):
        """
        Assemble the global stiffness matrix and force vector from element data.

        Parameters
        ----------
        job_results_dir : str
            Directory for assembly logs.
        element_stiffness_matrices : array-like, optional
            Per-element stiffness (default: self.element_stiffness_matrices).
        element_force_vectors : array-like, optional
            Per-element force vectors (default: self.element_force_vectors).

        Returns
        -------
        K_global : scipy.sparse matrix
        F_global : np.ndarray
        local_global_dof_map : list
        assembly_map : dict
        """
        logger.info("🔧 Assembling global stiffness and force matrices...")

        Ke = self.element_stiffness_matrices if element_stiffness_matrices is None else element_stiffness_matrices
        Fe = self.element_force_vectors if element_force_vectors is None else element_force_vectors

        assembler = AssembleGlobalSystem(
            elements=self.elements,
            element_stiffness_matrices=Ke,
            element_force_vectors=Fe,
            total_dof=self.total_dof,
            job_results_dir=job_results_dir,
        )

        try:
            K_global, F_global, local_global_dof_map, assembly_map = assembler.assemble()
        except Exception:
            logger.error("❌ Assembly failed – see assembly.log for details")
            raise

        F_global = np.asarray(F_global, dtype=np.float64).ravel()

        self.K_global = K_global
        self.F_global = F_global
        self.local_global_dof_map = local_global_dof_map
        self.maps.assembly_map = assembly_map
        self.primary_results_set.global_results.F_global = self.F_global
        self.primary_results_set.global_results.K_global = self.K_global

        logger.info("✅ Global stiffness matrix and force vector successfully assembled")
        return K_global, F_global, local_global_dof_map, assembly_map

    # -------------------------------------------------------------------------
    # 2) MODIFY GLOBAL SYSTEM (BOUNDARY CONDITIONS)
    # -------------------------------------------------------------------------

    def modify_global_system(
        self,
        K_global,
        F_global,
        local_global_dof_map,
        job_results_dir: str,
        *,
        fixed_dofs: np.ndarray | None = None,
        prescribed_displacements: dict | None = None,
    ):
        """
        Apply boundary conditions to the global system.

        Parameters
        ----------
        K_global : scipy.sparse matrix
            Global stiffness matrix.
        F_global : np.ndarray
            Global force vector.
        local_global_dof_map : list
            Local to global DOF mapping.
        job_results_dir : str
            Results directory.
        fixed_dofs : np.ndarray | None, optional
            Fixed DOF indices.
        prescribed_displacements : dict | None, optional
            Dictionary with 'global_dof' and 'value' arrays.

        Returns
        -------
        K_mod : scipy.sparse matrix
        F_mod : np.ndarray
        fixed_dofs : np.ndarray
        modification_map : dict
        """
        logger.info("🔒 Applying boundary conditions to global matrices…")

        modifier = ModifyGlobalSystem(
            K_global=K_global,
            F_global=np.asarray(F_global).ravel(),
            job_results_dir=job_results_dir,
            fixed_dofs=fixed_dofs,
            prescribed_displacements=prescribed_displacements,
            local_global_dof_map=local_global_dof_map,
        )

        try:
            K_mod, F_mod, fixed_dofs, modification_map = modifier.apply_boundary_conditions()
        except Exception:
            logger.error("❌ Boundary-condition step failed – see ModifyGlobalSystem.log")
            raise

        self.K_mod = K_mod
        self.F_mod = F_mod
        self.fixed_dofs = fixed_dofs
        self.maps.modification_map = modification_map
        self.primary_results_set.global_results.K_mod = K_mod
        self.primary_results_set.global_results.F_mod = F_mod

        logger.info("✅ Boundary conditions successfully applied")
        return K_mod, F_mod, fixed_dofs, modification_map

    # -------------------------------------------------------------------------
    # 3) CONDENSE MODIFIED SYSTEM
    # -------------------------------------------------------------------------

    def condense_modified_system(
        self,
        K_mod,
        F_mod,
        fixed_dofs,
        local_global_dof_map,
        job_results_dir: str,
        *,
        base_tol: float = 1e-12,
    ):
        """
        Perform static condensation on the boundary-conditioned system.

        Parameters
        ----------
        K_mod : scipy.sparse matrix
            Stiffness matrix after boundary conditions.
        F_mod : np.ndarray
            Force vector (flattened).
        fixed_dofs : np.ndarray
            Fixed DOF indices.
        local_global_dof_map : list
            Local-to-global DOF map.
        job_results_dir : str
            Directory for condensation logs.
        base_tol : float, optional
            Baseline tolerance for condensation.

        Returns
        -------
        condensed_dofs : np.ndarray
        inactive_dofs : np.ndarray
        K_cond : scipy.sparse matrix
        F_cond : np.ndarray
        condensation_map : dict
        """
        logger.info("📉 Condensing modified system…")

        condenser = CondenseModifiedSystem(
            K_mod=K_mod,
            F_mod=np.asarray(F_mod).ravel(),
            fixed_dofs=fixed_dofs,
            local_global_dof_map=local_global_dof_map,
            job_results_dir=job_results_dir,
            base_tol=base_tol,
        )

        try:
            condensed_dofs, inactive_dofs, K_cond, F_cond, cond_map = condenser.apply_condensation()
        except Exception:
            logger.error("❌ Condensation failed – see condensation.log for details")
            raise

        self.K_cond = K_cond
        self.F_cond = F_cond
        self.inactive_dofs = inactive_dofs
        self.condensed_dofs = condensed_dofs
        self.maps.condensation_map = cond_map
        self.primary_results_set.global_results.K_cond = K_cond
        self.primary_results_set.global_results.F_cond = F_cond

        logger.info(
            "✅ Static condensation complete "
            "(%d DOFs retained, %d pruned)",
            len(condensed_dofs), len(inactive_dofs),
        )
        return condensed_dofs, inactive_dofs, K_cond, F_cond, cond_map

    # -------------------------------------------------------------------------
    # 4) SOLVE CONDENSED SYSTEM
    # -------------------------------------------------------------------------

    def solve_condensed_system(
        self,
        K_cond,
        F_cond,
        job_results_dir: str,
        *,
        solver_name: str = "cg",
        preconditioner: str | None = "auto",
        tolerance: float = 1e-6,
        max_iterations: int = 1000,
        restart: int = 20,
        ilu_drop_tol: float = 1e-6,
        ilu_fill_factor: float = 1.0,
        disable_scaling: bool = False,
        load_increment_index: int | None = None,
        newton_iter: int | None = None,
        load_factor: float | None = None,
    ):
        """
        Solve the condensed linear system K_cond · U_cond = F_cond.

        Parameters
        ----------
        K_cond, F_cond : scipy.sparse matrix, np.ndarray
            Condensed stiffness and force vector.
        job_results_dir : str
            Folder for solver logs and output.
        solver_name : str, optional
            Solver type (default "cg").
        preconditioner : str | None, optional
            Preconditioning strategy (default "auto").
        tolerance : float, optional
            Solver tolerance.
        max_iterations : int, optional
            Maximum iterations.
        restart : int, optional
            GMRES restart.
        ilu_drop_tol, ilu_fill_factor : float, optional
            ILU options.
        disable_scaling : bool, optional
            Disable scaling.
        load_increment_index, newton_iter, load_factor : optional
            When set (nonlinear Newton loop), written to inner-solve logs/CSV
            for joining with ``newton_history.csv``.

        Returns
        -------
        U_cond : np.ndarray
        """
        logger.info("🧮 Solving condensed system…")

        solver = SolveCondensedSystem(
            K_cond=K_cond,
            F_cond=F_cond,
            solver_name=solver_name,
            job_results_dir=job_results_dir,
            preconditioner=preconditioner,
            tolerance=tolerance,
            max_iterations=max_iterations,
            restart=restart,
            ilu_drop_tol=ilu_drop_tol,
            ilu_fill_factor=ilu_fill_factor,
            disable_scaling=disable_scaling,
        )

        U_cond = solver.solve(
            load_increment_index=load_increment_index,
            newton_iter=newton_iter,
            load_factor=load_factor,
        )
        if U_cond is None:
            raise RuntimeError("Condensed solver failed – see SolveCondensedSystem.log")

        self.U_cond = U_cond
        self.primary_results_set.global_results.U_cond = U_cond

        logger.info("✅ Condensed system successfully solved")
        return U_cond

    # -------------------------------------------------------------------------
    # 5) RECONSTRUCT GLOBAL SYSTEM
    # -------------------------------------------------------------------------

    def reconstruct_global_system(
        self,
        condensed_dofs: np.ndarray,
        U_cond: np.ndarray,
        total_dof: int,
        job_results_dir: str | Path,
        *,
        fixed_dofs: np.ndarray | None = None,
        inactive_dofs: np.ndarray | None = None,
        local_global_dof_map=None,
    ) -> np.ndarray:
        """
        Reconstruct the full displacement vector from the condensed solution.

        Parameters
        ----------
        condensed_dofs : np.ndarray
            Active DOF indices in original numbering.
        U_cond : np.ndarray
            Displacements in condensed ordering.
        total_dof : int
            Total DOFs in the original system.
        job_results_dir : str | Path
            Directory for reconstruction logs.
        fixed_dofs : np.ndarray | None, optional
            Fixed DOF indices.
        inactive_dofs : np.ndarray | None, optional
            Inactive DOFs removed during condensation.
        local_global_dof_map : list, optional
            Local-to-global DOF map (default: self.local_global_dof_map).

        Returns
        -------
        U_global : np.ndarray
        """
        logger.info("🔄 Reconstructing global displacement vector…")

        dof_map = local_global_dof_map if local_global_dof_map is not None else self.local_global_dof_map
        reconstructor = ReconstructGlobalSystem(
            active_dofs=condensed_dofs,
            U_cond=U_cond,
            total_dofs=total_dof,
            job_results_dir=Path(job_results_dir),
            fixed_dofs=fixed_dofs,
            inactive_dofs=inactive_dofs,
            local_global_dof_map=dof_map,
        )

        try:
            U_global, reconstruction_map = reconstructor.reconstruct()
        except Exception:
            logger.error("❌ Reconstruction failed – see ReconstructGlobalSystem.log")
            raise

        self.U_global = U_global
        self.primary_results_set.global_results.U_global = U_global
        self.maps.reconstruction_map = reconstruction_map

        logger.info(
            "✅ Displacement reconstruction complete "
            "(min=%.3e, max=%.3e)", U_global.min(), U_global.max(),
        )
        return U_global

    # -------------------------------------------------------------------------
    # 6) PRIMARY RESULTS PIPELINE
    # -------------------------------------------------------------------------

    def compute_primary_results(self) -> None:
        """
        Build global-level primary outputs (reactions), disassemble U_global and R_global
        onto elements, cache results, and save CSVs.

        For nonlinear runs, element_stiffness_matrices and element_force_vectors are
        expected to be the converged formulation (K_T, F_int) after BuildConvergedFormulationCache.
        """
        logger.info("📊 Computing primary results…")

        # Step 1: Validate and standardise element matrices (COO → CSR)
        self.element_stiffness_matrices, self.element_force_vectors = ElementFormulationProcessor(
            F_e=self.element_force_vectors,
            K_e=self.element_stiffness_matrices,
        ).process()

        # Step 2: Compute reactions and residuals. K_global is the tangent, so K_T U - F is not
        # the reaction of a nonlinear state (PP-008): take them from the internal force instead.
        self.R_global, self.R_residual = PrimaryResultsOrchestrator(
            K_global=self.K_global,
            F_global=self.F_global,
            U_global=self.U_global,
            fixed_dofs=self.fixed_dofs,
            job_results_dir=self.primary_results_dir,
        ).compute()
        self.R_global, self.R_residual = self._internal_force_reactions()

        # Step 3: Disassemble element-level primary results
        self.R_e, self.R_residual_e, self.U_e = DisassembleGlobalSystem(
            U_global=self.U_global,
            R_global=self.R_global,
            R_residual=self.R_residual,
            F_e=self.element_force_vectors,
            local_global_dof_map=self.local_global_dof_map,
            job_results_dir=self.primary_results_dir,
        ).disassemble()

        # Step 4: Construct global results
        global_results = GlobalResults(
            F_global=self.F_global,
            K_global=self.K_global,
            F_mod=self.F_mod,
            K_mod=self.K_mod,
            F_cond=self.F_cond,
            K_cond=self.K_cond,
            U_cond=self.U_cond,
            U_global=self.U_global,
            R_global=self.R_global,
            R_residual=self.R_residual,
        )
        global_results.newton_converged = getattr(self, "newton_converged", None)
        global_results.newton_iterations_total = getattr(self, "newton_iterations_total", None)
        global_results.load_increments_completed = getattr(self, "load_increments_completed", None)
        global_results.load_increments_requested = getattr(self, "load_increments_requested", None)
        global_results.load_factor_reached = getattr(self, "load_factor_reached", None)
        global_results.result_status = getattr(self, "result_status", None)

        # Step 5: Construct element results
        elemental_results = ElementalResults(
            K_e=self.element_stiffness_matrices,
            F_e=self.element_force_vectors,
            U_e=self.U_e,
            R_e=self.R_e,
            R_residual_e=self.R_residual_e,
        )

        # Step 6: Cache results
        self.primary_results = PrimaryResultSet(
            global_results=global_results,
            elemental_results=elemental_results,
        )

        # Step 7: Save CSVs
        SavePrimaryResults(
            primary_results_set=self.primary_results,
            index_map_set=self.maps,
            save_dir=self.primary_results_dir,
        ).run()
        SavePrimaryResultsSummary(primary_results_set=self.primary_results, save_dir=self.primary_results_dir).save()
        SaveIndexMaps(index_map_set=self.maps, save_dir=self.maps_dir).run()

        logger.info("✅ Primary results computed, written and saved")

    # -------------------------------------------------------------------------
    # 7) SECONDARY RESULTS PIPELINE
    # -------------------------------------------------------------------------

    def compute_secondary_results(self) -> None:
        """Compute and save secondary results (stresses, strains, etc.)."""
        logger.info("📈 Computing secondary results using cached formulation data...")

        self.secondary_results_set = compute_secondary_result_set(
            elements=self.elements,
            grid_dictionary=self.grid_dictionary,
            element_dictionary=self.element_dictionary,
            material_dictionary=self.material_dictionary,
            section_dictionary=self.section_dictionary,
            U_global=self.U_global,
            formulation_cache=self.formulation_cache,
            job_results_dir=self.secondary_results_dir,
            large_displacement=True,
        )
        save_secondary_outputs(self.secondary_results_set, self.secondary_results_dir)

        logger.info("✅ Secondary results computed and saved")

    # -------------------------------------------------------------------------
    # 8) TERTIARY RESULTS PIPELINE
    # -------------------------------------------------------------------------

    def compute_tertiary_results(self) -> None:
        """Compute and save tertiary results (section forces, etc.)."""
        logger.info("📊 Computing tertiary results...")

        self.tertiary_results = compute_tertiary_result_set(
            secondary_results_set=self.secondary_results_set,
            formulation_cache=self.formulation_cache,
            element_dictionary=self.element_dictionary,
            grid_dictionary=self.grid_dictionary,
            tertiary_results_dir=self.tertiary_results_dir,
        )
        save_tertiary_outputs(self.tertiary_results, self.results_root)

        logger.info("✅ Tertiary results computed and saved")

    def _internal_force_reactions(self):
        """Reactions and residual of the written state from the internal force ``F_int(U)``.

        ``R = F_int(U) - F_ext(U)`` at the held DOFs (zero elsewhere) and ``F_ext(U) - F_int(U)``
        everywhere, with ``F_ext`` the dead load written (``self.F_global``) plus the follower
        loads at ``U``: the same signs as the linear runner's ``K U - F`` and ``F - K U``.
        """
        U = np.asarray(self.U_global, dtype=np.float64).ravel()
        _, F_int_list = self._build_K_T_and_F_int(U)
        F_int = np.zeros(self.total_dof, dtype=np.float64)
        for elem, f in zip(self.elements, F_int_list):
            np.add.at(F_int, np.asarray(elem.assemble_global_dof_indices(), dtype=np.int64), np.asarray(f).ravel())
        F_ext = np.asarray(self.F_global, dtype=np.float64).ravel()
        rows = getattr(self, "follower_load_rows", None)
        if rows is not None and np.size(rows):
            from onedfem.processing import FollowerLoads

            fl = getattr(self, "_follower_loads", None) or FollowerLoads(
                rows, self.grid_dictionary["coordinates"], self.dof_per_node, self.total_dof)
            F_ext = F_ext + float(getattr(self, "last_load_factor", 1.0)) * np.asarray(fl.forces(U)).ravel()
        R_raw = F_int - F_ext
        R_global = np.zeros_like(R_raw)
        fixed = np.asarray(self.fixed_dofs, dtype=np.int64)
        R_global[fixed] = R_raw[fixed]
        return R_global, -R_raw

    # -------------------------------------------------------------------------
    # TOP-LEVEL SIMULATION FLOW
    # -------------------------------------------------------------------------

    def run(self) -> None:
        """Execute the complete nonlinear static workflow (Newton–Raphson then primary/secondary/tertiary)."""
        try:
            self.monitor = RuntimeMonitorTelemetry(job_results_dir=self.diagnostics_dir)

            # -----------------------------------------------------------------
            # 0  Housekeeping and local systems
            # -----------------------------------------------------------------
            self.setup_simulation()
            self.start_time = datetime.datetime.now()
            self.newton_iterations_total = 0
            self.load_increments_completed = 0
            self._init_newton_history_csv()

            with self.monitor.stage("PrepareLocalSystem"):
                self.prepare_local_system(job_results_dir=self.primary_results_dir)

            # -----------------------------------------------------------------
            # Initial assembly (F_ext and DOF map; initial K not used in Newton loop)
            # -----------------------------------------------------------------
            with self.monitor.stage("AssembleInitial"):
                self.assemble_global_system(self.primary_results_dir)
                F_ext_full = np.asarray(self.F_global, dtype=np.float64).ravel()

            # -----------------------------------------------------------------
            # Load increments + Newton–Raphson per level
            # -----------------------------------------------------------------
            U_global = np.zeros(self.total_dof, dtype=np.float64)
            if self.prescribed_displacements is not None:
                gd = np.asarray(self.prescribed_displacements["global_dof"], dtype=np.int32)
                val = np.asarray(self.prescribed_displacements["value"], dtype=np.float64)
                U_global[gd] = val

            load_factors = self._compute_load_factors()
            delta_U_cond = None
            self.newton_converged = False
            self.load_increments_requested = int(len(load_factors))
            self.load_factor_reached = 0.0
            self.result_status = "partial"
            # last converged state: the start state until an increment converges
            U_converged = U_global.copy()
            delta_U_cond_converged = None
            mesh_check = BendingMeshCheck(self.elements)
            for inc_i, lam in enumerate(load_factors):
                self.load_increment_index = inc_i + 1
                self.last_load_factor = float(lam)
                F_ext_global = lam * F_ext_full
                logger.info(
                    "Load increment %d / %d: lambda=%.6f",
                    inc_i + 1,
                    len(load_factors),
                    lam,
                )
                U_global, delta_U_cond, converged = self._newton_raphson_solve(
                    F_ext_global,
                    U_global,
                    lam,
                )
                self.newton_converged = converged
                if converged:
                    self.load_increments_completed = inc_i + 1
                    self.load_factor_reached = float(lam)
                    U_converged = U_global.copy()
                    delta_U_cond_converged = delta_U_cond
                    self._update_ul_reference_configurations(U_global)
                    mesh_check.update(U_global)
                    tip_dof = max(0, self.total_dof - self.dof_per_node + 1)
                    self._validation_tip_history.append((float(lam), float(U_global[tip_dof]) if U_global.size else 0.0))
                if not converged:
                    logger.warning(
                        "Stopping after failed Newton at load increment %d (lambda=%.6f)",
                        inc_i + 1,
                        lam,
                    )
                    break

            mesh_check.warn()
            if self.newton_converged:
                self.result_status = "converged"
                F_result = F_ext_full
            else:
                # Never report an unconverged iterate as the solution (SV-005): go back to the
                # last converged increment, rebuild the system there and mark the result partial.
                U_global = U_converged
                delta_U_cond = delta_U_cond_converged
                lam_reached = self.load_factor_reached
                F_result = lam_reached * F_ext_full
                self.last_load_factor = lam_reached
                self._condensed_residual_norm(U_global, F_result)
                logger.error(
                    "PARTIAL RESULT: Newton failed at load increment %d of %d; the results written are "
                    "the last converged state, load factor %.6f (%d increments), not the full load",
                    self.load_increment_index,
                    self.load_increments_requested,
                    lam_reached,
                    self.load_increments_completed,
                )

            self.U_global = U_global
            self.F_global = F_result
            self.primary_results_set.global_results.U_global = self.U_global
            self.primary_results_set.global_results.K_global = self.K_global
            self.primary_results_set.global_results.F_global = self.F_global
            self.primary_results_set.global_results.K_mod = self.K_mod
            self.primary_results_set.global_results.F_mod = self.F_mod
            self.primary_results_set.global_results.K_cond = self.K_cond
            self.primary_results_set.global_results.F_cond = self.F_cond
            self.primary_results_set.global_results.U_cond = delta_U_cond

            # -----------------------------------------------------------------
            # 6  Build converged formulation cache (Option B)
            # -----------------------------------------------------------------
            with self.monitor.stage("BuildConvergedFormulationCache"):
                converged_cache = build_converged_formulation_cache(
                    elements=self.elements,
                    reference_cache=self.formulation_cache,
                    U_global=self.U_global,
                )
                self.formulation_cache = converged_cache
                self.element_stiffness_matrices = np.array(
                    [obj.K_e for obj in converged_cache.element_objects], dtype=object
                )
                self.element_force_vectors = np.array(
                    [obj.F_e for obj in converged_cache.force_objects], dtype=object
                )

            # -----------------------------------------------------------------
            # 7  Primary results (disassembly and CSV export)
            # -----------------------------------------------------------------
            with self.monitor.stage("ComputePrimaryResults"):
                self.compute_primary_results()

            if self._validation_tip_history:
                lam_hist = np.array([x[0] for x in self._validation_tip_history], dtype=np.float64)
                tip_hist = np.array([x[1] for x in self._validation_tip_history], dtype=np.float64)
                write_nonlinear_static_tip_history_summary(
                    primary_results_dir=self.primary_results_dir,
                    job_name=self.job_name,
                    load_factors=lam_hist,
                    tip_displacements=tip_hist,
                )

            # -----------------------------------------------------------------
            # 8  Save formulation cache
            # -----------------------------------------------------------------
            with self.monitor.stage("SaveFormulationCache"):
                from onedfem.processing import SaveFormulationData
                SaveFormulationData(
                    formulation_cache=self.formulation_cache,
                    save_dir=self.primary_results_dir,
                    save_gauss_data=False,
                ).save_all()

            # -----------------------------------------------------------------
            # 9  Secondary (derived) results
            # -----------------------------------------------------------------
            with self.monitor.stage("ComputeSecondaryResults"):
                self.compute_secondary_results()

            # -----------------------------------------------------------------
            # 10  Tertiary (design/verification) results
            # -----------------------------------------------------------------
            with self.monitor.stage("ComputeTertiaryResults"):
                self.compute_tertiary_results()

            logger.info("🏁 Nonlinear static simulation completed successfully → %s", self.results_root)

        except Exception as exc:
            logger.exception("💥 Simulation failed with critical error")
            raise RuntimeError("Simulation aborted") from exc
