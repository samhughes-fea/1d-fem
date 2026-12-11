from __future__ import annotations

import copy
from contextlib import nullcontext
import logging
import numpy as np
import os
import datetime
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse import spmatrix

from onedfem.processing.static.diagnostics.runtime_monitor_telemetry import RuntimeMonitorTelemetry
from onedfem.stage_log import stage
from onedfem.processing.spectral.operations import (
    AssembleBucklingGeometricStiffness,
    AssembleSpectralGlobalSystem,
    ModifyBucklingGlobalMatrices,
    ModifySpectralGlobalSystem,
    PrepareSpectralLocalMatrices,
    SolveGeneralizedEigenproblem,
    SolveLinearBucklingEigenpairs,
)
from onedfem.pre_processing.parsing.simulation_settings_resolution import (
    effective_buckling_config,
    effective_eigen_config,
)
from onedfem.processing.boundary_supports import resolve_penalty_fixed_dofs
from onedfem.pre_processing.element_library.rotating_frame import rotation_from_settings
from onedfem.processing.eigen.added_mass import add_labelled_added_mass, mesh_arrays
from onedfem.processing.eigen.hydrostatic import (
    assemble_hydrostatic,
    hydrostatic_prestress,
    write_hydrostatic,
)
from onedfem.pre_processing.element_library.hydrostatic import hydrostatic_per_element
from onedfem.processing.common.primary_artifact_manifest import write_primary_artifact_manifest
from onedfem.processing.transient.assembly import assemble_global_force_vector
from onedfem.processing.eigen.metrics.directional_effective_mass import modal_effective_mass_fraction_z
from onedfem.pre_processing.element_library.dof_layout import mesh_dof_per_node

logger = logging.getLogger(__name__)

def _nonlinear_twin(type_name: str):
    """The type's ``nonlinear_counterpart`` (declared on its own class), or ``None``."""
    from onedfem.pre_processing.element_library.element_factory import ElementFactory

    return ElementFactory.capability(type_name, "nonlinear_counterpart", None, own=True)


def _nonlinear_twin_element_dictionary(element_dictionary: dict) -> dict:
    """Return a copy of *element_dictionary* with beam types swapped to nonlinear twins."""
    ed = dict(element_dictionary)
    # Must use dtype=object so longer nonlinear type names are not truncated (Unicode arrays).
    types = np.asarray(ed["types"], dtype=object).copy()
    for i, t in enumerate(types):
        ts = str(t)
        twin = _nonlinear_twin(ts)
        if twin is None:
            from onedfem.pre_processing.element_library.element_factory import ElementFactory

            raise ValueError(
                "modal.buckling_nonlinear_prestress_twins: unsupported element type "
                f"{ts!r}; registered twins for "
                f"{sorted(t for t in ElementFactory.ELEMENT_CLASS_MAP if _nonlinear_twin(t))}"
            )
        types[i] = twin
    ed["types"] = types
    return ed


class VibrationBucklingBackend:
    """
    Shared implementation for Section 2 eigen vibration and Section 5 linear buckling (undamped
    :math:`K` / :math:`M` and buckling pencil). Subclass with a concrete ``run()`` in
    :class:`~onedfem.simulation_runner.eigen.eigen_simulation.EigenSimulationRunner` or
    :class:`~onedfem.simulation_runner.buckling.buckling_simulation.LinearBucklingSimulationRunner`.

    Staged instance methods (``prepare_spectral_local_matrices``, ``assemble_spectral_global_system``,
    etc.) mirror the decomposition style of :class:`~onedfem.simulation_runner.static.linear_static_simulation.LinearStaticSimulationRunner`.
    """

    def __init__(self, settings, job_name):
        self.settings = settings
        self.job_name = job_name
        self.start_time = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")

        self.primary_results = {"global": {}, "element": {"data": []}}
        self.secondary_results = {"global": {}, "element": {"data": []}}

        raw_el = self.settings.get("elements", np.array([]))
        self.elements = (
            raw_el if isinstance(raw_el, np.ndarray) else np.asarray(raw_el, dtype=object)
        )
        self.mesh_dictionary = self.settings.get("mesh_dictionary", {})

        if self.elements.size == 0 or not self.mesh_dictionary:
            logger.error("Missing elements or mesh data in settings!")
            raise ValueError("Missing elements or mesh data in settings!")

        self.solver_name = self.settings.get("solver_name", "eigen")
        self.element_stiffness_matrices = self._ensure_sparse_format(
            self.settings.get("element_stiffness_matrices", None)
        )
        self.element_mass_matrices = self._ensure_sparse_format(
            self.settings.get("element_mass_matrices", None)
        )

        job_results_dir = self.settings.get("job_results_dir")
        if job_results_dir:
            self.results_root = job_results_dir
            self.primary_results_dir = os.path.join(job_results_dir, "primary_results")
            self.secondary_results_dir = os.path.join(job_results_dir, "secondary_results")
            self.tertiary_results_dir = os.path.join(job_results_dir, "tertiary_results")
            self.diagnostics_dir = os.path.join(job_results_dir, "diagnostics")
            self.logs_dir = os.path.join(job_results_dir, "logs")
        else:
            self.results_root = os.path.join(
                "results", f"{self.job_name}_{self.start_time}"
            )
            self.primary_results_dir = os.path.join(self.results_root, "primary_results")
            self.secondary_results_dir = os.path.join(self.results_root, "secondary_results")
            self.tertiary_results_dir = os.path.join(self.results_root, "tertiary_results")
            self.diagnostics_dir = os.path.join(self.results_root, "diagnostics")
            self.logs_dir = os.path.join(self.results_root, "logs")

        self.simulation_settings = self.settings.get("simulation_settings", {})
        self.added_mass_objects = None

        # Cached global matrices / solutions (last vibration or elastic buckling branch).
        self.K_global = None
        self.M_global = None
        self.K_mod = None
        self.M_mod = None
        self.vibration_frequencies_hz = None
        self.vibration_mode_shapes = None
        self.buckling_load_factors = None
        self.buckling_mode_shapes = None

    def _ensure_sparse_format(self, matrices):
        """Converts matrices to sparse COO format if needed."""
        if matrices is None:
            return None
        out = []
        for matrix in matrices:
            if isinstance(matrix, spmatrix):
                out.append(matrix.tocoo() if not isinstance(matrix, coo_matrix) else matrix)
            else:
                dense = np.asarray(matrix, dtype=np.float64)
                out.append(coo_matrix(dense))
        return np.array(out, dtype=object)

    def setup_simulation(self):
        """Create output directory structure under results root."""
        logger.info("Setting up modal simulation for job: %s", self.job_name)
        os.makedirs(self.primary_results_dir, exist_ok=True)
        os.makedirs(self.secondary_results_dir, exist_ok=True)
        os.makedirs(self.tertiary_results_dir, exist_ok=True)
        os.makedirs(self.diagnostics_dir, exist_ok=True)
        os.makedirs(self.logs_dir, exist_ok=True)
        logger.info("Results will be saved to: %s", self.results_root)

    # -------------------------------------------------------------------------
    # 1) ASSEMBLE GLOBAL MATRICES
    # -------------------------------------------------------------------------

    def _dof_per_node(self) -> int:
        ed = self.settings.get("element_dictionary")
        return mesh_dof_per_node(ed)

    def _total_dof(self) -> int:
        num_nodes = len(self.mesh_dictionary["node_ids"])
        return int(num_nodes * self._dof_per_node())

    def _resolved_penalty_fixed_dofs(self) -> np.ndarray | None:
        """Penalty BC ``fixed_dofs`` from prescribed zeros + optional ``[Eigen] fixed_node_id``."""
        return resolve_penalty_fixed_dofs(
            total_dof=self._total_dof(),
            dof_per_node=self._dof_per_node(),
            prescribed_displacement_dict=self.settings.get("prescribed_displacement_dict"),
            section_settings=self.simulation_settings.get("eigen") or {},
            grid_node_ids=self.mesh_dictionary.get("node_ids"),
        )

    def _assemble_global_matrices(self, job_results_dir, ke_list=None, me_list=None):
        """Assemble global K and M via :class:`AssembleSpectralGlobalSystem` (optional pre-prepared lists)."""
        logger.info("Assembling global stiffness and mass matrices...")
        total_dof = self._total_dof()
        if ke_list is None or me_list is None:
            ke_list, me_list = PrepareSpectralLocalMatrices(
                element_stiffness_matrices=self.element_stiffness_matrices,
                element_mass_matrices=self.element_mass_matrices,
                job_results_dir=job_results_dir,
            ).run()
        K_global, M_global, _ = AssembleSpectralGlobalSystem(
            elements=list(self.elements),
            element_stiffness_matrices=ke_list,
            element_mass_matrices=me_list,
            total_dof=total_dof,
            job_results_dir=job_results_dir,
        ).run()
        coords, conn = mesh_arrays(self.settings)
        if coords is not None and conn is not None:
            M_global, self.added_mass_objects = add_labelled_added_mass(
                M_global,
                elements=list(self.elements),
                coordinates=coords,
                connectivity=conn,
                simulation_settings=self.simulation_settings,
                total_dof=total_dof,
                results_dir=self.primary_results_dir,
            )
        logger.info("Global stiffness and mass matrices assembled.")
        return K_global, M_global

    # -------------------------------------------------------------------------
    # 2) APPLY BOUNDARY CONDITIONS
    # -------------------------------------------------------------------------

    def _modify_global_matrices(self, K_global, M_global, job_results_dir):
        """Apply boundary conditions via :class:`ModifySpectralGlobalSystem`."""
        logger.info("Applying boundary conditions to global matrices...")
        prescribed = self.settings.get("prescribed_displacement_dict")
        fixed_dofs = self._resolved_penalty_fixed_dofs()
        K_mod, M_mod, bc_dofs = ModifySpectralGlobalSystem(
            job_results_dir=job_results_dir,
            fixed_dofs=fixed_dofs,
            prescribed_displacements=prescribed,
        ).run(K_global, M_global)
        logger.info("Boundary conditions applied.")
        return K_mod, M_mod, bc_dofs

    # --- Staged API (linear-static-style orchestration) ---------------------------------

    def prepare_spectral_local_matrices(self, job_results_dir: str):
        """
        Format element stiffness/mass to COO lists (analogue of ``PrepareLocalSystem`` for spectral).
        """
        return PrepareSpectralLocalMatrices(
            element_stiffness_matrices=self.element_stiffness_matrices,
            element_mass_matrices=self.element_mass_matrices,
            job_results_dir=job_results_dir,
        ).run()

    def assemble_spectral_global_system(self, job_results_dir: str, ke_list, me_list):
        """
        Assemble global ``K``, ``M`` (analogue of ``AssembleGlobalSystem`` for the undamped pencil).
        Caches ``self.K_global``, ``self.M_global``.
        """
        K_global, M_global = self._assemble_global_matrices(
            job_results_dir, ke_list=ke_list, me_list=me_list
        )
        self.K_global = K_global
        self.M_global = M_global
        return K_global, M_global

    def modify_spectral_global_system(self, K_global, M_global, job_results_dir: str):
        """
        Apply spectral BCs (analogue of ``ModifyGlobalSystem`` for :math:`K`, :math:`M` only).
        Caches ``self.K_mod``, ``self.M_mod``.
        """
        K_mod, M_mod, bc_dofs = self._modify_global_matrices(K_global, M_global, job_results_dir)
        self.K_mod = K_mod
        self.M_mod = M_mod
        return K_mod, M_mod, bc_dofs

    def solve_vibration_eigenpairs(
        self,
        K_mod,
        M_mod,
        num_modes: int,
        job_results_dir: str,
        *,
        dense_threshold: int = 512,
    ):
        """
        Solve :math:`K x = \\lambda M x` for the smallest modes (analogue of ``SolveCondensedSystem``).
        Caches ``self.vibration_frequencies_hz``, ``self.vibration_mode_shapes``.
        """
        frequencies, mode_shapes = self.solve_modal_vibration(
            K_mod, M_mod, num_modes, job_results_dir, dense_threshold=dense_threshold
        )
        self.vibration_frequencies_hz = frequencies
        self.vibration_mode_shapes = mode_shapes
        return frequencies, mode_shapes

    def save_vibration_primary_results(self, frequencies, mode_shapes) -> None:
        """Write modal primary text outputs and primary-artifact manifest."""
        self._save_primary_results(frequencies, mode_shapes)

    def finalize_vibration_secondary_or_post(
        self, frequencies, mode_shapes, M_mod
    ) -> None:
        """Either formulation-cache post or native secondary .txt metrics."""
        self._compute_modal_element_strain_energy(mode_shapes)
        self._save_modal_element_strain_energy()
        if self._modal_post_processing_enabled():
            U_snap = self._snapshot_u_vibration(mode_shapes)
            self._run_secondary_tertiary_from_formulation_cache(U_snap)
        else:
            self._compute_secondary_results(frequencies, mode_shapes, M_mod=M_mod)
            self._save_secondary_results()

    def solve_buckling_linearized_problem(
        self,
        K_global,
        job_results_dir: str,
        num_modes: int,
        buck_cfg: dict,
        monitor: RuntimeMonitorTelemetry | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Prestress, :math:`K_g`, BCs, and linear buckling eigenpairs (buckling-only stages)."""
        return self._run_linear_buckling(K_global, job_results_dir, num_modes, buck_cfg, monitor=monitor)

    def save_buckling_primary_results(self, load_factors: np.ndarray, mode_shapes: np.ndarray) -> None:
        """Write buckling primary outputs; cache factors and modes on ``self``."""
        self._save_buckling_results(load_factors, mode_shapes)
        self.buckling_load_factors = load_factors
        self.buckling_mode_shapes = mode_shapes

    def finalize_buckling_optional_post(self, mode_shapes: np.ndarray) -> None:
        """Optional formulation-cache post from a buckling or prestress snapshot."""
        if self._modal_post_processing_enabled():
            U_snap = self._snapshot_u_buckling(mode_shapes)
            self._run_secondary_tertiary_from_formulation_cache(U_snap)

    # -------------------------------------------------------------------------
    # 3) SOLVE MODAL SYSTEM
    # -------------------------------------------------------------------------

    def solve_modal_vibration(self, K_mod, M_mod, num_modes, job_results_dir, *, dense_threshold=512):
        """
        Solves the modal system for natural frequencies and mode shapes.

        Parameters:
            K_mod (csr_matrix): Modified stiffness matrix.
            M_mod (csr_matrix): Modified mass matrix.
            num_modes (int): Number of modes to compute.
            job_results_dir (str): Directory for logging results.

        Returns:
            frequencies (np.ndarray): Natural frequencies (Hz).
            mode_shapes (np.ndarray): Mode shape vectors.
        """
        logger.info("Solving for %s natural frequencies and mode shapes...", num_modes)
        try:
            _ev, mode_shapes, frequencies = SolveGeneralizedEigenproblem(
                num_modes=num_modes,
                context="eigen vibration",
                dense_threshold=int(dense_threshold),
                job_results_dir=job_results_dir,
            ).run(K_mod, M_mod)
            logger.info("Computed %s natural frequencies.", num_modes)
            return frequencies, mode_shapes
        except Exception as e:
            logger.error("Modal solver failure: %s", e)
            raise

    # -------------------------------------------------------------------------
    # 4) SAVE PRIMARY RESULTS
    # -------------------------------------------------------------------------

    def _save_primary_results(self, frequencies, mode_shapes):
        """Save natural frequencies and mode shapes to files."""
        results_dir = os.path.join(self.primary_results_dir, "modal_results")
        os.makedirs(results_dir, exist_ok=True)
        np.savetxt(os.path.join(results_dir, f"{self.job_name}_frequencies.txt"), frequencies, fmt="%.6f")
        np.savetxt(os.path.join(results_dir, f"{self.job_name}_mode_shapes.txt"), mode_shapes, fmt="%.6f")
        logger.info("Saved modal results.")
        mr = "primary_results/modal_results"
        write_primary_artifact_manifest(
            self.results_root,
            family="eigen_vibration",
            job_name=self.job_name,
            artifacts={
                "frequencies_hz": f"{mr}/{self.job_name}_frequencies.txt",
                "mode_shapes": f"{mr}/{self.job_name}_mode_shapes.txt",
            },
        )

    def _save_buckling_results(self, load_factors: np.ndarray, mode_shapes: np.ndarray) -> None:
        results_dir = os.path.join(self.primary_results_dir, "modal_results")
        os.makedirs(results_dir, exist_ok=True)
        np.savetxt(
            os.path.join(results_dir, f"{self.job_name}_buckling_load_factors.txt"),
            load_factors,
            fmt="%.8e",
        )
        np.savetxt(
            os.path.join(results_dir, f"{self.job_name}_buckling_mode_shapes.txt"),
            mode_shapes,
            fmt="%.8e",
        )
        logger.info("Saved linear buckling results (load factors and modes).")
        mr = "primary_results/modal_results"
        write_primary_artifact_manifest(
            self.results_root,
            family="buckling",
            job_name=self.job_name,
            artifacts={
                "buckling_load_factors": f"{mr}/{self.job_name}_buckling_load_factors.txt",
                "buckling_mode_shapes": f"{mr}/{self.job_name}_buckling_mode_shapes.txt",
            },
        )

    def _instantiate_nonlinear_prestress_twins(self, twin_root_dir: str):
        """
        Nonlinear beam elements plus cached ``element_objects`` / ``force_objects`` for prestress.

        Used when ``modal.buckling_nonlinear_prestress_twins`` is true so ``element.txt`` may list
        linear types while the nonlinear static prestress run uses registered nonlinear twins.
        """
        from onedfem.pre_processing.element_library.element_factory import ElementFactory

        ed = self.settings["element_dictionary"]
        nl_ed = _nonlinear_twin_element_dictionary(ed)
        twin_jrd = os.path.join(twin_root_dir, "twin_elements")
        for sub in ("element_stiffness_matrices", "element_force_vectors", "logs"):
            os.makedirs(os.path.join(twin_jrd, sub), exist_ok=True)
        factory = ElementFactory(job_results_dir=twin_jrd)
        eids = np.asarray(ed["ids"], dtype=np.int64)
        nl_elements = factory.create_elements_batch(
            element_ids=eids,
            element_dictionary=nl_ed,
            grid_dictionary=self.settings["grid_dictionary"],
            material_dictionary=self.settings["material_dictionary"],
            section_dictionary=self.settings["section_dictionary"],
            point_load_array=self.settings.get("point_load_array", np.empty((0, 9))),
            distributed_load_array=self.settings.get("distributed_load_array", np.empty((0, 9))),
            simulation_settings=self.simulation_settings,
        )
        nl_eos = [e.element_stiffness_matrix() for e in nl_elements]
        nl_fos = [e.element_force_vector() for e in nl_elements]
        return list(nl_elements), nl_eos, nl_fos

    def _run_linear_buckling(
        self,
        K_global,
        job_results_dir: str,
        num_modes: int,
        buck_cfg: dict,
        monitor: RuntimeMonitorTelemetry | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Prestress via linear static solve, assemble :math:`\\mathbf{K}_g`, solve buckling eigenpairs."""
        prestress = str(buck_cfg.get("buckling_prestress", "linear_static")).lower()
        if prestress == "none":
            raise ValueError(
                "modal.buckling_prestress='none' cannot define reference internal forces for linear buckling "
                "(geometric stiffness K_sigma would be zero). Use buckling_prestress=linear_static or nonlinear_static."
            )
        if prestress not in ("linear_static", "nonlinear_static"):
            raise ValueError(
                "modal.buckling_prestress must be 'linear_static' or 'nonlinear_static' "
                "(reference prestress for K_sigma)."
            )

        def _stage(name: str):
            return monitor.stage(name) if monitor is not None else nullcontext()

        eo = self.settings.get("element_objects")
        fo = self.settings.get("force_objects")
        if eo is None or fo is None:
            raise ValueError(
                "Buckling requires element_objects and force_objects in modal settings (run_job wiring)."
            )
        element_objects_list = list(np.asarray(eo, dtype=object).ravel())
        force_objects_list = list(np.asarray(fo, dtype=object).ravel())
        load_scale = float(buck_cfg.get("buckling_load_factor", 1.0))

        if prestress == "linear_static":
            from onedfem.simulation_runner.static.linear_static_simulation import LinearStaticSimulationRunner

            static_runner = LinearStaticSimulationRunner(
                elements=list(self.elements),
                grid_dictionary=self.settings["grid_dictionary"],
                element_dictionary=self.settings["element_dictionary"],
                material_dictionary=self.settings["material_dictionary"],
                section_dictionary=self.settings["section_dictionary"],
                point_load_array=self.settings.get("point_load_array", np.empty((0, 9))),
                distributed_load_array=self.settings.get("distributed_load_array", np.empty((0, 9))),
                element_objects=np.asarray(element_objects_list, dtype=object),
                force_objects=np.asarray(force_objects_list, dtype=object),
                job_name=f"{self.job_name}_prestress",
                job_results_dir=os.path.join(job_results_dir, "linear_prestress"),
                simulation_settings=self.simulation_settings,
            )
            pd = self.settings.get("prescribed_displacement_dict")
            if pd is not None:
                static_runner.prescribed_displacements = pd

            with _stage("LinearStaticPrestress"):
                static_runner.solve_linear_system_only(force_scale=load_scale)
                U_global = static_runner.U_global
        else:
            use_twins = bool(buck_cfg.get("buckling_nonlinear_prestress_twins", False))
            nl_elements_run = list(self.elements)
            nl_eo = element_objects_list
            nl_fo = force_objects_list
            nl_element_dictionary = self.settings["element_dictionary"]
            if use_twins:
                nl_elements_run, nl_eo, nl_fo = self._instantiate_nonlinear_prestress_twins(
                    os.path.join(job_results_dir, "nonlinear_prestress")
                )
                nl_element_dictionary = _nonlinear_twin_element_dictionary(
                    self.settings["element_dictionary"]
                )
            else:
                for i, elem in enumerate(self.elements):
                    if not callable(getattr(elem, "tangent_stiffness_matrix", None)):
                        raise ValueError(
                            "modal.buckling_prestress='nonlinear_static' requires nonlinear beam elements "
                            "(tangent_stiffness_matrix), or set modal.buckling_nonlinear_prestress_twins=true "
                            "to build nonlinear twins from linear types. "
                            f"Element {i} ({type(elem).__name__}) is not supported."
                        )

            from onedfem.simulation_runner.static.nonlinear_static_simulation import NonlinearStaticSimulationRunner

            nl_settings = copy.deepcopy(self.simulation_settings)
            nl_cfg = nl_settings.setdefault("nonlinear", {})
            nl_cfg["num_increments"] = 1
            nl_cfg["load_factors"] = [load_scale]

            nl_runner = NonlinearStaticSimulationRunner(
                elements=nl_elements_run,
                grid_dictionary=self.settings["grid_dictionary"],
                element_dictionary=nl_element_dictionary,
                material_dictionary=self.settings["material_dictionary"],
                section_dictionary=self.settings["section_dictionary"],
                point_load_array=self.settings.get("point_load_array", np.empty((0, 9))),
                distributed_load_array=self.settings.get("distributed_load_array", np.empty((0, 9))),
                element_objects=np.asarray(nl_eo, dtype=object),
                force_objects=np.asarray(nl_fo, dtype=object),
                job_name=f"{self.job_name}_prestress_nl",
                job_results_dir=os.path.join(job_results_dir, "nonlinear_prestress"),
                simulation_settings=nl_settings,
            )
            pd = self.settings.get("prescribed_displacement_dict")
            if pd is not None:
                nl_runner.prescribed_displacements = pd

            with _stage("NonlinearStaticPrestress"):
                nl_runner.run()
                if not getattr(nl_runner, "newton_converged", False):
                    raise RuntimeError(
                        "Nonlinear prestress for buckling did not converge (Newton). "
                        "Adjust [Newton] / [Nonlinear] settings, loads, or boundary conditions."
                    )
                U_global = nl_runner.U_global
        self._buckling_prestress_u = np.asarray(U_global, dtype=np.float64).copy()
        self.buckling_prestress_u = self._buckling_prestress_u
        self.buckling_stiffness = K_global
        total_dof = self._total_dof()

        with stage("onedfem", "geometric_stiffness") as rec:
            with _stage("AssembleBucklingGeometricStiffness"):
                Kg_global = AssembleBucklingGeometricStiffness(
                    elements=list(self.elements),
                    U_global=U_global,
                    total_dof=total_dof,
                    job_results_dir=job_results_dir,
                ).run()
            nnz = getattr(Kg_global, "nnz", None)
            if isinstance(nnz, int) and not isinstance(nnz, bool):
                rec.set("nonzeros", nnz)
        prescribed = self.settings.get("prescribed_displacement_dict")
        buck_fixed = self._resolved_penalty_fixed_dofs()
        with _stage("ModifyBucklingGlobalMatrices"):
            K_mod, Kg_mod, bc_dofs = ModifyBucklingGlobalMatrices(
                job_results_dir=job_results_dir,
                prescribed_displacements=prescribed,
                fixed_dofs=buck_fixed,
            ).run(K_global, Kg_global)
        self.buckling_constrained_dofs = np.asarray(bc_dofs)
        with stage("onedfem", "eigen_solve") as rec:
            with _stage("SolveLinearBucklingEigenpairs"):
                lambdas, modes = SolveLinearBucklingEigenpairs(
                    num_modes=num_modes,
                    job_results_dir=job_results_dir,
                ).run(K_mod, Kg_mod, bc_dofs)
            rec.set("modes", int(np.asarray(lambdas).size))
        return lambdas, modes

    # -------------------------------------------------------------------------
    # 5) OPTIONAL: formulation-cache secondary / tertiary (static-style pipeline)
    # -------------------------------------------------------------------------

    def _modal_post_processing_cfg(self) -> dict:
        return self.simulation_settings.get("post_processing") or {}

    def _modal_post_processing_enabled(self) -> bool:
        return bool(self._modal_post_processing_cfg().get("run_secondary_tertiary_modal", False))

    def _snapshot_u_vibration(self, mode_shapes: np.ndarray) -> np.ndarray:
        cfg = self._modal_post_processing_cfg()
        k = int(cfg.get("modal_mode_index", 0))
        amp = float(cfg.get("modal_amplitude", 1.0))
        ms = np.asarray(mode_shapes, dtype=np.float64)
        if ms.ndim != 2:
            raise ValueError("mode_shapes must be 2-D (n_dof × n_modes)")
        if k < 0 or k >= ms.shape[1]:
            raise IndexError(f"modal_mode_index={k} out of range for {ms.shape[1]} modes")
        return ms[:, k] * amp

    def _snapshot_u_buckling(self, buckling_modes: np.ndarray) -> np.ndarray:
        cfg = self._modal_post_processing_cfg()
        policy = str(cfg.get("buckling_displacement", "mode")).strip().lower()
        amp = float(cfg.get("modal_amplitude", 1.0))
        if policy == "prestress":
            u0 = getattr(self, "_buckling_prestress_u", None)
            if u0 is None:
                raise RuntimeError("buckling prestress displacement not stored")
            return np.asarray(u0, dtype=np.float64).ravel() * amp
        if policy != "mode":
            raise ValueError("onedfem.post_processing.buckling_displacement must be 'mode' or 'prestress'")
        k = int(cfg.get("buckling_mode_index", cfg.get("modal_mode_index", 0)))
        bm = np.asarray(buckling_modes, dtype=np.float64)
        if bm.ndim != 2:
            raise ValueError("buckling mode matrix must be 2-D")
        if k < 0 or k >= bm.shape[1]:
            raise IndexError(f"buckling_mode_index={k} out of range for {bm.shape[1]} modes")
        return bm[:, k] * amp

    def _run_secondary_tertiary_from_formulation_cache(self, U_global: np.ndarray) -> None:
        from onedfem.processing.static.results.containers.formulation_results import (
            FormulationResultSet,
            strict_shape_functions_validation_from_env,
            validate_shape_functions_populated,
        )
        from onedfem.processing.static.results.postprocess_secondary_tertiary import (
            run_secondary_tertiary_from_formulation_cache,
        )

        eo = self.settings.get("element_objects")
        fo = self.settings.get("force_objects")
        if eo is None or fo is None:
            raise ValueError(
                "onedfem.post_processing.run_secondary_tertiary_modal requires element_objects and force_objects "
                "(run_job wiring)."
            )
        cache = FormulationResultSet(
            element_objects=list(np.asarray(eo, dtype=object).ravel()),
            force_objects=list(np.asarray(fo, dtype=object).ravel()),
        )
        validate_shape_functions_populated(
            cache.element_objects,
            cache.force_objects,
            strict=strict_shape_functions_validation_from_env(),
        )
        U = np.asarray(U_global, dtype=np.float64).ravel()
        run_secondary_tertiary_from_formulation_cache(
            elements=list(self.elements),
            grid_dictionary=self.settings["grid_dictionary"],
            element_dictionary=self.settings["element_dictionary"],
            material_dictionary=self.settings["material_dictionary"],
            section_dictionary=self.settings["section_dictionary"],
            U_global=U,
            formulation_cache=cache,
            results_root=self.results_root,
            secondary_results_dir=self.secondary_results_dir,
            tertiary_results_dir=self.tertiary_results_dir,
        )

    # -------------------------------------------------------------------------
    # 6) COMPUTE SECONDARY RESULTS (PLACEHOLDERS)
    # -------------------------------------------------------------------------

    def _assemble_modal_reference_nodal_load(self) -> np.ndarray | None:
        """Global reference load from element ``F_e`` (same scatter as transient); no static imports."""
        fo = self.settings.get("force_objects")
        if fo is None:
            return None
        el_list = list(np.asarray(self.elements, dtype=object).ravel())
        fos = list(np.asarray(fo, dtype=object).ravel())
        if len(fos) != len(el_list):
            logger.warning("force_objects length does not match elements; skipping modal load assembly")
            return None
        total = self._total_dof()
        Fe_list = [np.asarray(obj.F_e).ravel() for obj in fos]
        jrd = os.path.join(self.primary_results_dir, "modal_force_assembly")
        return assemble_global_force_vector(el_list, Fe_list, total, job_results_dir=jrd)

    def _compute_secondary_results(self, frequencies, mode_shapes, M_mod=None):
        """
        Modal secondary metrics: generalized mass ``φ_jᵀ M_mod φ_j`` per mode.

        These are not modal participation factors (which require a chosen static load
        pattern); they quantify the norm of each mode in the constrained mass matrix.
        """
        del frequencies  # reserved for frequency-weighted extensions
        phi = np.asarray(mode_shapes, dtype=np.float64)
        if phi.ndim != 2 or M_mod is None:
            self.secondary_results["global"]["modal_generalized_mass"] = np.array([0.0])
            self.secondary_results["global"]["modal_load_participation"] = np.array([0.0])
            logger.info("Secondary modal metrics skipped (missing M_mod or invalid mode_shapes).")
            return
        n_modes = phi.shape[1]
        masses = np.empty(n_modes, dtype=np.float64)
        for j in range(n_modes):
            v = phi[:, j]
            masses[j] = float(np.dot(v, M_mod @ v))

        F_ref = self._assemble_modal_reference_nodal_load()
        participation = np.zeros(n_modes, dtype=np.float64)
        if F_ref is not None and np.max(np.abs(F_ref)) > 1e-18:
            Fv = np.asarray(F_ref, dtype=np.float64).ravel()
            for j in range(n_modes):
                mjj = max(masses[j], 1e-30)
                ph = phi[:, j] / np.sqrt(mjj)
                participation[j] = abs(float(np.dot(ph, Fv)))

        self.secondary_results["global"]["modal_generalized_mass"] = masses
        self.secondary_results["global"]["modal_load_participation"] = participation
        ed = self.settings.get("element_dictionary")
        dof_pn = mesh_dof_per_node(ed)
        mez = modal_effective_mass_fraction_z(M_mod, phi, dof_per_node=dof_pn)
        if mez is not None:
            self.secondary_results["global"]["modal_effective_mass_fraction_z"] = mez
        else:
            self.secondary_results["global"].pop("modal_effective_mass_fraction_z", None)
        logger.info(
            "Computed modal generalized mass and load participation for %s mode(s).", n_modes
        )

    def _compute_modal_element_strain_energy(self, mode_shapes) -> np.ndarray:
        """Per-element modal strain energy ``0.5 φ_e^T K_e φ_e`` for each mode.

        Shape is ``(n_elements, n_modes)``. The sum over elements of a column
        is ``0.5 φ^T K φ`` of the unpenalized assembled stiffness.
        """
        phi = np.asarray(mode_shapes, dtype=np.float64)
        el_list = list(np.asarray(self.elements, dtype=object).ravel())
        if phi.ndim != 2 or not el_list:
            energy = np.zeros((0, 0), dtype=np.float64)
            self.secondary_results["element"]["modal_strain_energy"] = energy
            self.modal_element_strain_energy = energy
            return energy
        n_modes = phi.shape[1]
        stiffness = self.element_stiffness_matrices
        energy = np.zeros((len(el_list), n_modes), dtype=np.float64)
        for i, element in enumerate(el_list):
            dof = np.asarray(element.assemble_global_dof_indices(), dtype=int)
            if stiffness is not None and i < len(stiffness):
                Ke = stiffness[i]
            else:
                Ke = element.element_stiffness_matrix().K_e
            if isinstance(Ke, spmatrix):
                Ke = Ke.toarray()
            Ke = np.asarray(Ke, dtype=np.float64)
            for j in range(n_modes):
                phi_e = phi[dof, j]
                energy[i, j] = 0.5 * float(phi_e @ Ke @ phi_e)
        self.secondary_results["element"]["modal_strain_energy"] = energy
        self.modal_element_strain_energy = energy
        logger.info(
            "Computed per-element modal strain energy for %s element(s) and %s mode(s).",
            energy.shape[0],
            energy.shape[1],
        )
        return energy

    def _save_modal_element_strain_energy(self) -> None:
        energy = np.asarray(
            self.secondary_results.get("element", {}).get("modal_strain_energy", np.zeros((0, 0))),
            dtype=np.float64,
        )
        results_dir = os.path.join(self.primary_results_dir, "modal_results")
        os.makedirs(results_dir, exist_ok=True)
        path = os.path.join(results_dir, f"{self.job_name}_modal_element_strain_energy.csv")
        n_modes = int(energy.shape[1]) if energy.ndim == 2 else 0
        header = "element_id" + "".join(f",mode_{j}" for j in range(n_modes))
        if energy.size == 0:
            np.savetxt(path, np.zeros((0, 1 + n_modes)), delimiter=",", header=header, comments="")
        else:
            rows = np.column_stack([np.arange(energy.shape[0], dtype=np.float64), energy])
            np.savetxt(path, rows, delimiter=",", fmt="%.16e", header=header, comments="")
        logger.info("Saved per-element modal strain energy.")

    def _save_secondary_results(self):
        """Save secondary modal results."""
        results_dir = os.path.join(self.primary_results_dir, "modal_results")
        os.makedirs(results_dir, exist_ok=True)
        masses = self.secondary_results["global"].get(
            "modal_generalized_mass", np.array([0.0])
        )
        np.savetxt(
            os.path.join(results_dir, f"{self.job_name}_modal_generalized_mass.txt"),
            masses,
            fmt="%.6e",
        )
        part = self.secondary_results["global"].get(
            "modal_load_participation", np.zeros_like(masses)
        )
        np.savetxt(
            os.path.join(results_dir, f"{self.job_name}_modal_load_participation.txt"),
            np.asarray(part, dtype=np.float64).ravel(),
            fmt="%.6e",
        )
        mez = self.secondary_results["global"].get("modal_effective_mass_fraction_z")
        if mez is not None:
            np.savetxt(
                os.path.join(results_dir, f"{self.job_name}_modal_effective_mass_fraction_z.txt"),
                np.asarray(mez, dtype=np.float64).ravel(),
                fmt="%.6e",
            )
        logger.info("Saved secondary modal results (generalized mass and load participation).")

    # -------------------------------------------------------------------------
    # Vibration / buckling analysis bodies (shared with Eigen/Buckling runners)
    # -------------------------------------------------------------------------

    def _run_vibration_analysis(self) -> None:
        eigen_cfg = effective_eigen_config(self.simulation_settings)
        num_modes = int(eigen_cfg["num_modes"])
        dense_th = int(eigen_cfg.get("dense_threshold", 512))
        job_results_dir = self.primary_results_dir
        monitor = RuntimeMonitorTelemetry(job_results_dir=self.diagnostics_dir)
        with monitor.stage("PrepareSpectralLocalMatrices"):
            ke_list, me_list = self.prepare_spectral_local_matrices(job_results_dir)
        with monitor.stage("AssembleSpectralGlobalSystem"):
            K_global, M_global = self.assemble_spectral_global_system(
                job_results_dir, ke_list, me_list
            )
        with monitor.stage("ModifySpectralGlobalSystem"):
            K_mod, M_mod, bc_dofs = self.modify_spectral_global_system(
                K_global, M_global, job_results_dir
            )
        rot_cfg = self.simulation_settings.get("rotation") or {}
        rotating = rotation_from_settings(self.simulation_settings) is not None or rot_cfg.get("omega_sweep")
        if not rotating and hydrostatic_per_element(self.simulation_settings, len(self.elements)):
            with monitor.stage("HydrostaticPrestress"):
                coords, conn = mesh_arrays(self.settings)
                state = hydrostatic_prestress(list(self.elements), coords, conn, K_global, bc_dofs,
                                              self.simulation_settings)
                write_hydrostatic(state.element_objects, state.f_s, state.U_s,
                                  os.path.join(job_results_dir, "hydrostatic"))
                self.hydrostatic_state = state
                K_mod, M_mod, bc_dofs = self.modify_spectral_global_system(
                    (csr_matrix(K_global) + state.K_h).tocsr(), M_global, job_results_dir
                )
        if rotating:
            with stage("onedfem", "eigen_solve") as rec:
                with monitor.stage("RotatingFrameVibration"):
                    frequencies, mode_shapes = self._run_rotating_frame_vibration(
                        K_global, M_global, bc_dofs, num_modes, rot_cfg
                    )
                    self.vibration_frequencies_hz = frequencies
                    self.vibration_mode_shapes = mode_shapes
                rec.set("modes", int(np.asarray(frequencies).size))
        else:
            with stage("onedfem", "eigen_solve") as rec:
                with monitor.stage("SolveGeneralizedEigenproblem"):
                    frequencies, mode_shapes = self.solve_vibration_eigenpairs(
                        K_mod, M_mod, num_modes, job_results_dir, dense_threshold=dense_th
                    )
                rec.set("modes", int(np.asarray(frequencies).size))
        self.save_vibration_primary_results(frequencies, mode_shapes)
        self.finalize_vibration_secondary_or_post(frequencies, mode_shapes, M_mod)
        logger.info("Modal simulation completed successfully -> %s", self.results_root)

    def _run_rotating_frame_vibration(self, K_global, M_global, bc_dofs, num_modes: int, rot_cfg: dict):
        """Rotating-frame vibration (``onedfem.processing.eigen.rotating_frame``); writes ``primary_results/rotation``.

        Returns the frequencies (Hz) and the real part of the modes, each scaled so its largest
        component is 1; the complex modes of a gyroscopic run are written in full as well.
        """
        from onedfem.processing.eigen.rotating_frame import campbell, rotating_frame_vibration
        from onedfem.pre_processing.element_library.rotating_frame import Rotation

        rotation = rotation_from_settings(self.simulation_settings)
        base = rotation or Rotation(1.0, tuple(rot_cfg.get("axis", (0.0, 0.0, 1.0))),
                                    tuple(rot_cfg.get("origin", (0.0, 0.0, 0.0))))
        gyro = bool(rot_cfg.get("gyroscopic", True))
        pre = bool(rot_cfg.get("prestress", True))
        coords = self.settings["grid_dictionary"]["coordinates"]
        conn = self.settings["element_dictionary"]["connectivity"]
        elements = list(self.elements)
        out_dir = os.path.join(self.primary_results_dir, "rotation")
        os.makedirs(out_dir, exist_ok=True)
        static_load = None
        hydro = hydrostatic_per_element(self.simulation_settings, len(elements))
        if hydro is not None:
            f_s, K_load, h_objs = assemble_hydrostatic(elements, coords, conn, hydro, K_global.shape[0])
            static_load = (f_s, K_load)
            write_hydrostatic(h_objs, f_s, np.zeros_like(f_s),
                              os.path.join(self.primary_results_dir, "hydrostatic"))
        sweep = rot_cfg.get("omega_sweep")
        if sweep:
            rows = campbell(elements, coords, conn, K_global, M_global, bc_dofs, base, sweep, num_modes, gyro, pre,
                            static_load)
            header = "omega_rad_s," + ",".join(f"f{j + 1}_hz" for j in range(num_modes))
            np.savetxt(os.path.join(out_dir, "campbell.csv"), rows, delimiter=",", header=header, comments="")
        if rotation is None:
            rotation = base.with_omega(float(sweep[-1]))
        res = rotating_frame_vibration(elements, coords, conn, K_global, M_global, bc_dofs, rotation, num_modes,
                                       gyro, pre, static_load)
        self.rotating_frame_result = res
        np.savetxt(os.path.join(out_dir, "U_centrifugal.csv"), res.U_centrifugal, delimiter=",")
        np.savetxt(os.path.join(out_dir, "f_centrifugal.csv"), res.f_centrifugal, delimiter=",")
        np.savetxt(os.path.join(out_dir, "modes_real.csv"), res.modes.real, delimiter=",")
        np.savetxt(os.path.join(out_dir, "modes_imag.csv"), res.modes.imag, delimiter=",")
        with open(os.path.join(out_dir, "rotating_frame_gauss.csv"), "w", encoding="utf-8") as f:
            f.write("element_id,xi,weight,jacobian,point,mass,X,Y,Z,r_x,r_y,r_z,f_x,f_y,f_z\n")
            for o in res.element_objects:
                for g in o.gauss_data:
                    for k in range(g.masses.size):
                        f.write(",".join(str(v) for v in (
                            o.element_id, g.xi, g.weight, g.jacobian, k, g.masses[k], *g.positions[k],
                            *g.offsets[k], *g.forces[k])) + "\n")
        with open(os.path.join(out_dir, "rotation.txt"), "w", encoding="utf-8") as f:
            f.write(f"omega_rad_s = {rotation.omega!r}\naxis = {rotation.axis}\norigin = {rotation.origin}\n"
                    f"gyroscopic = {gyro}\nprestress = {pre}\n")
        return res.frequencies_hz, res.modes.real

    def _run_buckling_analysis(self) -> None:
        buck_cfg = effective_buckling_config(self.simulation_settings)
        num_modes = int(buck_cfg["num_modes"])
        job_results_dir = self.primary_results_dir
        monitor = RuntimeMonitorTelemetry(job_results_dir=self.diagnostics_dir)
        with monitor.stage("PrepareSpectralLocalMatrices"):
            b_ke, b_me = self.prepare_spectral_local_matrices(job_results_dir)
        with monitor.stage("AssembleSpectralGlobalSystem"):
            K_global, M_global = self.assemble_spectral_global_system(
                job_results_dir, b_ke, b_me
            )
        with monitor.stage("BucklingPrestress"):
            lambdas, mode_shapes = self.solve_buckling_linearized_problem(
                K_global, job_results_dir, num_modes, buck_cfg, monitor=monitor
            )
        self.save_buckling_primary_results(lambdas, mode_shapes)
        self.secondary_results["global"]["buckling_load_factors"] = lambdas
        self.finalize_buckling_optional_post(mode_shapes)
        logger.info("Modal buckling simulation completed -> %s", self.results_root)