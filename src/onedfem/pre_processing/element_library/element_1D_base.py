# pre_processing/element_library/element_1D_base.py

import logging
import numpy as np
import numpy.typing as npt
from typing import Optional, Dict, Any
from abc import ABC, abstractmethod
import os
from onedfem.pre_processing.element_library.base_logger_operator import BaseLoggerOperator
from onedfem.pre_processing.element_library.gauss_point_data import ElementObject, ForceObject
from onedfem.pre_processing.parsing import element_reference_strain_voigt
from onedfem.sections import (element_curvature, element_pretwist, element_solved_section, element_solved_thin_walled,
                              to_element_section)

# Configure module-level logger
logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)

# Console handler for real-time monitoring
console_handler = logging.StreamHandler()
console_handler.setLevel(logging.INFO)
console_formatter = logging.Formatter(
    "%(asctime)s - %(levelname)s - %(message)s")
console_handler.setFormatter(console_formatter)
logger.addHandler(console_handler)


class Element1DBase(ABC):
    """
    Abstract base class for 1-D structural finite elements.

    Parameters
    ----------
    element_id
        Unique identifier for the element.
    element_dictionary, grid_dictionary, material_dictionary, section_dictionary
        Parsed master dictionaries for the whole model.
    point_load_array, distributed_load_array
        Load tables (may be ``np.empty``).
    job_results_dir
        Directory that already contains ``element_stiffness_matrices`` and
        ``element_force_vectors`` sub-folders.
    dof_per_node
        Number of degrees of freedom per node (default 6).

    Notes
    -----
    ``self._E_0_voigt`` is always set to the six-component beam reference strain from optional
    ``precurvature_per_element`` (zeros if absent); subclasses map it to their ``B``/``D`` shapes.
    """

    #: Element types that build their ``D`` from ``self.section_analysis`` set this to True.
    supports_section_analysis: bool = False
    #: Element types that may be rotated off the global axes or curved (``framed_element``).
    supports_element_frame: bool = False
    #: whether the type takes ``thermal_load.txt`` (an initial strain of its 2D section)
    supports_thermal_load: bool = False
    #: whether the type takes ``section_load.txt`` (loads on the nodes of its 2D section)
    supports_section_load: bool = False
    #: Element types that may be rotated off the global axes but stay straight, such as bars.
    #: Their kernels run in the element's own axes like the framed types; no curvature.
    supports_rotated_frame: bool = False
    #: some element of the mesh is tilted, twisted or curved, so all work in their own axes (set by ``setup_frame``)
    _frame_mesh: bool
    #: Extra nodal DOFs the type always carries (``dof_layout``), e.g. the slopes of third-order beams.
    extra_dofs: int = 0
    #: How the type's transverse fields are interpolated: ``"hermite"`` (cubic, slopes from
    #: rotations) or ``"linear"``. Line loads and field plots use the same interpolation.
    bending_interpolation: str = "linear"
    #: The type carries a warping amplitude (the ``[warping]`` column of ``element.txt``).
    restrained_warping: bool = False
    #: Set by ``framed_element.setup_frame``: the element is rotated or curved.
    _frame_on: bool = False
    #: The type carries cross-section (GBT) mode amplitudes (``[modes]`` in ``element_section.txt``).
    cross_section_modes: bool = False
    #: The geometrically nonlinear type that prestressed vibration swaps this type for. Read
    #: from the class itself only (``ElementFactory.capability(..., own=True)``), not inherited.
    nonlinear_counterpart: Optional[str] = None
    #: How layup sensitivities differentiate this type: ``"section"`` (stiffness and mass linear
    #: in the section's 6 x 6), ``"benscoter"`` or ``"gbt"``; ``None`` = not supported. Own class only.
    layup_sensitivity: Optional[str] = None
    #: Whether buckling-load sensitivities are supported (geometric stiffness linear in the
    #: section terms). Own class only.
    layup_buckling_sensitivity: bool = False
    #: ``reduced_blade_beam_job`` can write this type from an isotropic ``section.txt``
    #: (six DOFs, element frames). Own class only, so a subclass does not inherit it.
    reduced_isotropic_section: bool = False

    def __init_subclass__(cls, **kwargs):
        """Wrap each subclass's element kernels so rotated and curved elements answer in global axes."""
        super().__init_subclass__(**kwargs)
        from onedfem.pre_processing.element_library.framed_element import FRAMED_KERNELS, frame_kernel

        for name in FRAMED_KERNELS:
            fn = getattr(cls, name, None)          # own, inherited or from a mixin
            if fn is not None and callable(fn) and not getattr(fn, "_frame_wrapped", False):
                setattr(cls, name, frame_kernel(name, fn))

    # ------------------------------------------------------------------ #
    def __init__(
        self,
        *,
        element_id: int,
        element_dictionary: Dict[str, Any],
        grid_dictionary: Dict[str, Any],
        material_dictionary: Dict[str, Any],
        section_dictionary: Dict[str, Any],
        point_load_array: np.ndarray,
        distributed_load_array: np.ndarray,
        job_results_dir: str,
        dof_per_node: int = 6,
    ):
        # --- basic validation ----------------------------------------- #
        if not isinstance(job_results_dir, str):
            raise TypeError("job_results_dir must be a string")
        if not isinstance(element_id, int):
            raise TypeError("element_id must be an integer")

        # --- locate this element’s row -------------------------------- #
        try:
            idx = int(np.where(element_dictionary["ids"] == element_id)[0][0])
        except IndexError as exc:
            raise ValueError(
                f"element_id {element_id} not present in element_dictionary"
            ) from exc

        # ─── build per-element array data access ─────────────────────────── #

        # Connectivity for this element ─ two node indices (int64, shape = (2,))
        node_ids = element_dictionary["connectivity"][idx]                 # [n1, n2]

        # 1) GRID slice  → coordinates only (float64, shape = (2, 3))
        #    rows  : node-0, node-1
        #    cols  : [x, y, z]
        self.grid_array = grid_dictionary["coordinates"][node_ids].astype(
            np.float64, copy=False
        )

        # 2) ELEMENT slice  → id, connectivity, integration orders (int64, shape = (10,))
        self.element_array = np.asarray(
            [
                element_dictionary["ids"][idx],            # element id
                node_ids[0],                               # node-1 id
                node_ids[1],                               # node-2 id
                element_dictionary["integration_orders"]["axial"][idx],
                element_dictionary["integration_orders"]["bending_y"][idx],
                element_dictionary["integration_orders"]["bending_z"][idx],
                element_dictionary["integration_orders"]["shear_y"][idx],
                element_dictionary["integration_orders"]["shear_z"][idx],
                element_dictionary["integration_orders"]["torsion"][idx],
                element_dictionary["integration_orders"]["load"][idx],
            ],
            dtype=np.int64
        )

        #   3) SECTION slice  → cross-section properties (float64)
        #   Indices: 0=A, 1=I_x, 2=I_y, 3=I_z, 4=J_t; 5=kappa, 6=alpha (optional);
        #   7=y_sc, 8=z_sc (optional, shear centre); 9=Gamma (optional, warping).
        section_list: list = [
            section_dictionary["A"][idx],
            section_dictionary["I_x"][idx],
            section_dictionary["I_y"][idx],
            section_dictionary["I_z"][idx],
            section_dictionary["J_t"][idx],
        ]
        if "kappa" in section_dictionary and "alpha" in section_dictionary:
            section_list.append(section_dictionary["kappa"][idx])
            section_list.append(section_dictionary["alpha"][idx])
        if "y_sc" in section_dictionary and "z_sc" in section_dictionary:
            section_list.append(section_dictionary["y_sc"][idx])
            section_list.append(section_dictionary["z_sc"][idx])
        if "Gamma" in section_dictionary:
            section_list.append(section_dictionary["Gamma"][idx])
        self.section_array = np.asarray(section_list, dtype=np.float64)

        # 4) MATERIAL slice  → material properties (float64, shape = (4,))
        self.material_array = np.asarray(
            [
                material_dictionary["E"][idx],
                material_dictionary["G"][idx],
                material_dictionary["nu"][idx],
                material_dictionary["rho"][idx],
            ],
            dtype=np.float64
        )

        # --- store remaining arguments -------------------------------- #
        self.point_load_array       = point_load_array
        self.distributed_load_array = distributed_load_array
        self.job_results_dir        = job_results_dir
        self.element_id             = element_id
        self.dof_per_node           = dof_per_node
        # Nodal stride of the global numbering (``dof_layout``); at least this element's own count.
        from onedfem.pre_processing.element_library.dof_layout import mesh_dof_per_node

        self.mesh_dof_per_node      = max(int(dof_per_node), mesh_dof_per_node(element_dictionary))

        # Reference strain ``E_0`` (6,) from optional ``precurvature_per_element``; Voigt order ``FORMULATION_DOCSTRING_STANDARDS``.
        self._E_0_voigt = element_reference_strain_voigt(element_dictionary, element_id)
        if np.any(self._E_0_voigt != 0.0) and not getattr(type(self), "supports_element_frame", False):
            from onedfem.pre_processing.element_library.element_factory import ElementFactory

            raise ValueError(
                f"Element {element_id} ({type(self).__name__}): precurvature.txt gives an element "
                "curved or twisted geometry, which only the types with supports_element_frame take: "
                f"{', '.join(ElementFactory.types_with('supports_element_frame'))}. "
                "Use one of them, or mesh the curved axis as a chain of straight elements.")

        # Element frame: rotated (off the global x axis, [twist]) or curved (precurvature.txt)
        from onedfem.pre_processing.element_library.framed_element import setup_frame

        setup_frame(self, element_dictionary, grid_dictionary, idx, dict(
            element_id=element_id, element_dictionary=element_dictionary, grid_dictionary=grid_dictionary,
            material_dictionary=material_dictionary, section_dictionary=section_dictionary,
            point_load_array=point_load_array, distributed_load_array=distributed_load_array,
            job_results_dir=job_results_dir))
        if self._frame_mesh:
            # the kernels work in the element's own axes: node 1 at the origin, node 2 on its x axis.
            # An element along global x too, wherever it starts: the kernels of a framed mesh read
            # the length from node 2 (bugs EL-010, EL-012, PP-006)
            L_chord = float(np.linalg.norm(self.grid_array[1] - self.grid_array[0]))
            self.grid_array = np.array([[0.0, 0.0, 0.0], [L_chord, 0.0, 0.0]])
        # free strains of a temperature or moisture change (thermal_load.txt), in the element's axes
        thermal = element_dictionary.get("thermal_load_per_element")
        self.thermal_load: Any = None if thermal is None else thermal[idx]
        if self.thermal_load is not None:
            self._set_thermal_strain()
        pretwist = element_dictionary.get("pretwist_rate")
        self._pretwist_rate = 0.0 if pretwist is None else float(np.asarray(pretwist)[idx])
        # bending curvature (k_y, k_z) of the curved element this one is a sub-element of
        curv = element_dictionary.get("section_curvature")
        self._section_curvature = (0.0, 0.0) if curv is None else \
            tuple(float(v) for v in np.asarray(curv, dtype=np.float64)[idx])
        mode = element_dictionary.get("section_curvature_mode")
        self._section_curvature_mode = 1 if mode is None else int(np.asarray(mode)[idx])
        # the [winkler] column as precurvature.txt gives it, for elements that build no chain
        asked = element_dictionary.get("winkler_curvature")
        self._winkler_asked = 1 if asked is None else int(np.asarray(asked)[idx])
        # a 2D section's solver and taper, to solve it again on the curved, twisted beam (modes 2 and 3)
        solid = element_dictionary.get("solid_analysis_per_element")
        self._solid_analysis = None if solid is None else solid[idx]
        # a thin-walled section's analysis, to solve it again on the curved, twisted beam (mode 3)
        thin = element_dictionary.get("thin_walled_analysis_per_element")
        self._thin_walled_analysis = None if thin is None else thin[idx]
        tapers = element_dictionary.get("section_taper_per_element")
        self._section_taper = None if tapers is None else tapers[idx]
        # a GBT section that changes shape along the element ([Section_Taper_GBT])
        gbt_tapers = element_dictionary.get("gbt_taper_per_element")
        self._gbt_taper = gbt_tapers is not None and bool(gbt_tapers[idx])
        # warping amplitudes held at zero: the Saint-Venant fields its GBT section was padded with
        # (section_job.pad_gbt_warping), one column each over the element's warping fields
        null_warping = element_dictionary.get("gbt_null_warping_per_element")
        self._gbt_null_vectors = None if null_warping is None else null_warping[idx]
        self._gbt_null_warping = 0 if self._gbt_null_vectors is None else int(self._gbt_null_vectors.shape[1])
        # turns (Rw, Rm) of its GBT section's fields towards the neighbour's (align_gbt_sections)
        turns = element_dictionary.get("gbt_turn_per_element")
        self._gbt_turn = None if turns is None else turns[idx]

        # Thin-walled anisotropic section assigned through element_section.txt (None if absent).
        per_element = element_dictionary.get("section_analysis_per_element")
        # the provider's section, as the elements read it (onedfem.sections, element signs)
        self._assigned_section_analysis = None if per_element is None else to_element_section(per_element[idx])
        if self._assigned_section_analysis is not None and not self.supports_section_analysis:
            raise NotImplementedError(
                f"Element {element_id} ({type(self).__name__}) is assigned thin-walled section "
                f"{self._assigned_section_analysis.section_id}, but this element type does not "
                "use SectionAnalysis stiffness yet. Remove it from element_section.txt."
            )

        # optional placeholders for cached results
        self.Ke: Optional[np.ndarray] = None   # stiffness matrix cache
        self.Fe: Optional[np.ndarray] = None   # force vector cache


        # --- logging setup -------------------------------------------- #
        self.logger_operator = BaseLoggerOperator(
            element_id=self.element_id, job_results_dir=self.job_results_dir
        )

        self._assert_logging_ready()
    
    @property
    def section_analysis(self):
        """Section constitutive data (``SectionAnalysis``) with the element signs
        (``onedfem.sections.to_element_section``: ``frame == "element"``).

        The thin-walled, 2D or table section assigned in ``element_section.txt`` when there
        is one; otherwise built from ``section_array`` and ``material_array``
        (``kappa`` defaults to 5/6 when absent).
        """
        base = self._base_section_analysis()
        k = getattr(self, "_pretwist_rate", 0.0)
        ky, kz = getattr(self, "_section_curvature", (0.0, 0.0))
        if (not k and not ky and not kz) or getattr(base, "source", None) == "matrix":
            # a table section (section_matrix.txt) is complete as given
            return base
        cached = self.__dict__.get("_pretwisted_section_analysis")
        if cached is None:
            solid = getattr(self, "_solid_analysis", None)
            thin = getattr(self, "_thin_walled_analysis", None)
            mode = getattr(self, "_section_curvature_mode", 1)
            source = getattr(base, "source", None)
            if mode in (2, 3) and solid is not None and source == "solid":
                if getattr(base, "gbt_stiffness", None) is not None:
                    raise ValueError(
                        f"element {self.element_id}: precurvature.txt [winkler] {mode} solves a 2D section again "
                        "on the curved beam, which the provider does not do for GBT sections yet; use 1")
                cached = element_solved_section(solid, k, ky, kz, taper=getattr(self, "_section_taper", None),
                                                section_id=getattr(base, "section_id", None))
            elif mode == 3 and thin is not None and source == "thin_walled":
                # the section is solved once with its rates: it never also gets with_pretwist (#430)
                if getattr(base, "gbt_stiffness", None) is not None:
                    raise ValueError(
                        f"element {self.element_id}: precurvature.txt [winkler] 3 solves a thin-walled section "
                        "again on the curved beam, which the provider does not do for GBT sections; use 1")
                if getattr(self, "_section_taper", None) is not None:
                    raise ValueError(
                        f"element {self.element_id}: precurvature.txt [winkler] 3 with a taper in "
                        "section_taper.txt: a taper of cuts in fixed axes already carries the turning of a "
                        "twisted member, which the solved section would count again (#430); use 1")
                cached = element_solved_thin_walled(thin, k, ky, kz, section_id=getattr(base, "section_id", None))
            else:
                cached = element_curvature(element_pretwist(base, k), ky, kz)
            self._pretwisted_section_analysis = cached
        return cached

    def _check_thermal_load(self) -> None:
        """Refuse a ``thermal_load.txt`` row the element cannot take."""
        if not self.supports_thermal_load:
            raise NotImplementedError(f"Element {self.element_id}: {type(self).__name__} takes no thermal or "
                                      "moisture load (thermal_load.txt)")
        if getattr(self, "_frame_arc", None) is not None:
            raise NotImplementedError(f"Element {self.element_id}: thermal and moisture loads (thermal_load.txt) on "
                                      "curved or twisted elements (precurvature.txt) are not available")

    def _set_thermal_strain(self) -> None:
        """Add the free strains ``psi_T`` of the thermal load to the initial strain ``E_0``."""
        self._check_thermal_load()
        self._E_0_voigt = self._E_0_voigt + self.thermal_load.free_strains

    def thermal_strain(self, n: int) -> npt.NDArray[np.float64]:
        """The free strains of the thermal load in the first ``n`` strains of the element's ``B``
        (zero in the warping rows)."""
        e = np.zeros(n)
        k = min(n, self._E_0_voigt.size)
        e[:k] = self._E_0_voigt[:k]
        return e

    def _base_section_analysis(self):
        if self._assigned_section_analysis is not None:
            return self._assigned_section_analysis
        return self.isotropic_section_analysis

    @property
    def I_p(self) -> float:
        """Polar second moment of area ``I_p = int (y^2 + z^2) dA`` [m⁴] about the centroid.

        A geometric constant: the ``I_x`` column of ``section.txt``, or ``I_y + I_z`` when that
        is 0. It enters the twist rotary inertia ``rho I_p`` [kg m] (mass ``M[3, 3]`` about the
        beam reference axis, the centroid). Not the Saint-Venant torsion constant ``J_t``, which
        enters the torsional stiffness ``G J_t``; the two agree only for circular sections.
        """
        sa = np.asarray(self.section_array, dtype=np.float64)
        I_x = float(sa[1]) if sa.size > 1 else 0.0
        return I_x if I_x > 0.0 else float(sa[2] + sa[3]) if sa.size > 3 else 0.0

    @property
    def isotropic_section_analysis(self):
        """The provider's ``SectionAnalysis.from_isotropic`` for this element's ``section.txt``
        and ``material.txt`` constants (``kappa`` 5/6 when absent, ``I_x <= 0`` as ``I_y + I_z``).

        Every isotropic element reads its ``D`` and its section mass from this; 1D-FEM keeps
        no isotropic formulas of its own (``isotropic_section``).
        """
        cached = self.__dict__.get("_isotropic_section_analysis")
        if cached is None:
            from onedfem.pre_processing.element_library.isotropic_section import isotropic_section_of

            cached = to_element_section(isotropic_section_of(self))
            self._isotropic_section_analysis = cached
        return cached

    @property
    def has_thin_walled_section(self) -> bool:
        """True when ``element_section.txt`` assigns this element a thin-walled section."""
        return self._assigned_section_analysis is not None

    def set_logging_directory(self, job_results_dir: str) -> None:
        """Re-point this element’s log files to a new directory."""
        self.job_results_dir = job_results_dir
        self.logger_operator = BaseLoggerOperator(
            element_id=self.element_id,
            job_results_dir=job_results_dir,
        )
        self._assert_logging_ready()        # ← same check
        logger.info("Logging directory updated: %s", job_results_dir)

    def _assert_logging_ready(self) -> None:
        """Ensure required sub-folders exist and are writable."""
        required = ("element_stiffness_matrices", "element_force_vectors")
        for sub in required:
            path = os.path.join(self.job_results_dir, sub)
            if not os.path.isdir(path):
                raise FileNotFoundError(f"Missing logging directory: {path}")
            if not os.access(path, os.W_OK):
                raise PermissionError(f"Write access denied: {path}")

    # Logging wrappers for BaseLoggingOperator interface ------------------------------
    
    def log_matrix(self, category: str, matrix: np.ndarray, metadata: Optional[Dict] = None):
        """Log numerical matrix with structural metadata.

        Parameters
        ----------
        category : str
            Logging category ('stiffness' or 'force')
        matrix : np.ndarray
            Numerical matrix to log
        metadata : Dict, optional
            Additional metadata fields:
            - 'name': Matrix description
            - 'precision': Display precision
            - 'max_line_width': Formatting width

        Notes
        -----
        Buffers data for batch writing. Actual I/O occurs during flush_logs().
        """
        if self.logger_operator:
            self.logger_operator.log_matrix(category, matrix, metadata)

    def log_text(self, category: str, message: str):
        """Log textual information to category-specific stream.

        Parameters
        ----------
        category : str
            Logging category ('stiffness' or 'force')
        message : str
            Textual message to log
        """
        if self.logger_operator:
            self.logger_operator.log_text(category, message)

    def flush_logs(self, category: Optional[str] = None):
        """Flush logged data to persistent storage.

        Parameters
        ----------
        category : Optional[str], optional
            Specific category to flush, by default flushes all

        Notes
        -----
        Critical for I/O performance in large-scale systems. Batch writing
        reduces filesystem operations by 2-3 orders of magnitude vs per-write.
        """
        if self.logger_operator:
            if category:
                self.logger_operator.flush(category)
            else:
                self.logger_operator.flush_all()

    # Finite element kernels, replaced by subclass

    @abstractmethod
    def element_stiffness_matrix(self) -> ElementObject:
        """Return the local stiffness matrix (``K_e``) with its Gauss point data."""
        raise NotImplementedError

    @abstractmethod
    def element_force_vector(self) -> ForceObject:
        """Return the local equivalent nodal force vector (``F_e``) with its Gauss point data."""
        raise NotImplementedError

    def element_mass_matrix(self):
        """Return local element mass matrix (for modal/dynamic). Override in subclasses; default raises NotImplementedError."""
        raise NotImplementedError(
            f"{self.__class__.__name__} does not implement element_mass_matrix(); "
            "required for modal/dynamic simulation."
        )

    def assemble_global_dof_indices(self) -> np.ndarray:
        """Compute global DOF indices for element assembly.

        Returns
        -------
        np.ndarray
            Global DOF indices array of shape (2*dof_per_node,), in the element's own DOF order.

        Raises
        ------
        ValueError
            For negative node indices

        Notes
        -----
        Global numbering is node-major with the mesh stride
        (``global_dof = node_id * mesh_dof_per_node + local_dof``, see ``dof_layout``).
        Element vectors put the six standard DOFs of both nodes first and the element's
        extra DOFs last, node 1 then node 2: ``[n1 0..5, n2 0..5, n1 6.., n2 6..]``. This is
        the layout every 14-DOF beam element builds ``K_e`` and ``F_e`` in. An element with
        fewer DOFs than the mesh stride (a truss on a warping mesh) uses the first ones.
        """
        eid, n1, n2 = self.element_array[:3]
        for nid in (n1, n2):
            if nid < 0:
                raise ValueError(f"Invalid node ID {nid} in element {eid}")

        dpn = int(self.dof_per_node)
        stride = int(getattr(self, "mesh_dof_per_node", dpn))
        n_std = min(dpn, 6)
        dof_indices: list = []
        for nid in (n1, n2):
            start = int(nid) * stride
            dof_indices.extend(range(start, start + n_std))
        for nid in (n1, n2):
            start = int(nid) * stride
            dof_indices.extend(range(start + n_std, start + dpn))

        return np.asarray(dof_indices, dtype=int)
