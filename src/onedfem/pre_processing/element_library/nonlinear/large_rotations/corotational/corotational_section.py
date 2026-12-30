# pre_processing/element_library/nonlinear/large_rotations/corotational/corotational_section.py
"""Corotational beam elements on any SectionAnalysis, with third- and fourth-order local energy.

A linear element (Euler-Bernoulli, Timoshenko or Benscoter, with its coupled section
stiffness) is the local core. The corotational frame takes out the rigid motion of each
element, and the element is left with small local displacements ``p``:

- ``p`` holds the stretch ``l - l0`` of the chord and the two nodal rotations relative to
  the frame, ``theta_i = log(R_r^T R_i)``. Extra DOFs that are scalars of the section (the
  Benscoter warping amplitude, the GBT warping and distortional mode amplitudes) pass
  through unchanged. The third-order beams (Reddy, Levinson) hold the section shear
  strains ``[gamma_xy, gamma_xz]`` at the nodes, in the node's own rotating frame, and
  their local slopes are ``v' = gamma_xy + theta_z`` and ``w' = gamma_xz - theta_y`` with
  the local nodal rotations (``_local_extras``).
- The frame ``R_r`` has its first axis along the current chord. Its second axis is the
  mean of the nodal second axes made orthogonal to the chord (Battini and Pacoste 2002).

Nodal rotations are total rotation vectors, ``R_i = exp(theta_i) E_0``, so the
additive Newton update of the runner is consistent.

Local energy, in the core element's DOFs::

    Pi(p) = 1/2 p^T K p + 1/2 p^T K_sigma(p) p + Pi_4(p)

``K`` is the core's linear stiffness and ``K_sigma`` its second-order geometric stiffness
(``docs/r/R7_second_order.md``), which is linear in ``p``. The cubic term is
the work of the stresses on the quadratic strains of the rigid in-plane section motion.
It carries the shear-centre and tension-centre offsets, the Wagner term and the bimoment.
``Pi_4 = 1/2 int sum_k k (eps_2)^2`` with
``eps_2 = 1/2 [(v' - z phi')^2 + (w' + y phi')^2]`` over the section's axial points
completes the axial strain of large twist (Wagner torsional stiffening).

A prebend or presweep in ``precurvature.txt`` makes the element an arc, stress-free at
rest: ``E_0`` is then the arc's chord frame and ``K`` and ``K_sigma`` are those of the
linear curved element (condensed straight sub-elements with the Winkler section) in that
frame, so ``p = 0`` is the arc (``_cr_setup_curved``).

Global force ``F = B^T f(p)`` with ``B = dp/dU``. The tangent is
``B^T H(p) B + sum_i f_i d2p_i/dU2``. ``B`` comes from the complex step on the closed-form
map ``p(U)``, exact to round-off, so the residual is exact. ``d2p/dU2`` comes from central
differences, and ``f`` and ``H`` are exact.

Public API
----------
CorotationalEulerBernoulliBeamElement3D, CorotationalTimoshenkoBeamElement3D,
CorotationalBenscoterBeamElement3D, CorotationalGBTBeamElement3D,
CorotationalGeneralisedModeBeamElement3D, CorotationalReddyBeamElement3D, CorotationalLevinsonBeamElement3D, rotation_exp, rotation_log.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, List, Optional, Tuple

import numpy as np
import numpy.typing as npt

from onedfem.pre_processing.element_library.linear import (
    LinearBenscoterBeamElement3D,
    LinearGBTBeamElement3D,
    LinearGeneralisedModeBeamElement3D,
    GeometricStiffnessMixin,
    linear_rows,
    LinearLevinsonBeamElement3D,
    LinearReddyBeamElement3D,
    LinearTimoshenkoBeamElement3D,
    LinearEulerBernoulliBeamElement3D,
)
from onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational.utilities import (
    reference_frame as _reference_frame,
    cubic_quartic_force_and_tangent,
    battini_p_batch,
    gauss_states,
)
# re-exported: tests and the API reference import them from here
from onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational.utilities import (  # noqa: F401
    rotation_exp,
    rotation_log,
)

_GAUSS_X, _GAUSS_W = np.polynomial.legendre.leggauss(4)
#: central-difference step for d2p/dU2 (rotations; translations scale with l0)
_H2 = 1e-4


class CorotationalMixin:
    """Corotational large-displacement behaviour on top of a linear element core."""

    supports_element_frame = True

    supports_section_analysis = True

    #: rows of the shear forces (``None``: not the whole shear force) and of the torque, and ``R`` with ``R F`` those forces as
    #: ``[N, M_y, M_z, V_y, V_z, T]`` in element signs (the columns of ``geometric_terms``)
    _shear_rows: Optional[List[int]] = [3, 4]
    _torque_row = 5
    _element_force_order: npt.NDArray[np.float64] = np.eye(6)

    if TYPE_CHECKING:  # provided by the linear element core the mixin is combined with
        element_id: int
        section_analysis: Any
        n_modes: int
        n_shear: int
        node_coords: npt.NDArray[np.float64]
        logger_operator: Any
        _n_dof: int
        _E_0_voigt: npt.NDArray[np.float64]
        _pretwist_rate: float
        _frame_p0: npt.NDArray[np.float64]

        def element_stiffness_matrix(self) -> Any: ...
        def linear_geometric_stiffness_matrix(self, U_e: Any) -> Any: ...
        def _geometric_state(self, xi: float, U_e: np.ndarray) -> Any: ...
        def _precurvature_equivalent_load(self) -> np.ndarray: ...

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._apply_cr_reference_curvature()

    def _sync_pretwisted_section_operators(self) -> None:
        """Rebuild cores that snapshot ``D`` in ``__init__`` before pretwist is applied.

        Timoshenko reads ``section_analysis.stiffness`` at assembly time. Benscoter, GBT
        and tosdt copy ``D`` during ``super().__init__``, which runs before this mixin
        sets ``_pretwist_rate`` from ``k_x0``.
        """
        sa = self.section_analysis
        if getattr(self, "benscoter_material_stiffness_operator", None) is not None:
            if sa.benscoter_stiffness is None:
                # keeping the straight section's warping stiffness would be a silent wrong number
                raise ValueError(
                    f"Element {self.element_id}: its pretwisted section has no Benscoter stiffness (a section "
                    "solved on the curved beam, precurvature.txt [winkler] 3); use [winkler] 1")
            from onedfem.pre_processing.element_library.linear import (
                BenscoterMaterialStiffnessOperator as BenscoterD,
            )

            self.benscoter_material_stiffness_operator = BenscoterD(
                D=np.array(sa.benscoter_stiffness, dtype=np.float64)
            )
        if getattr(self, "gbt_material_stiffness_operator", None) is not None:
            from onedfem.pre_processing.element_library.linear import GBTMaterialStiffnessOperator as GBTD

            K, M = sa.gbt_matrices(self.n_modes, self.n_shear)
            self.gbt_material_stiffness_operator = GBTD(D=K, M=M)
            self._D_gbt, self._M_gbt = K, M
        if getattr(self, "_D8", None) is not None and sa.third_order_stiffness is not None:
            from onedfem.pre_processing.element_library.linear import (
                ThirdOrderMaterialStiffnessOperator as ThirdOrderD,
            )

            self._D8 = np.asarray(sa.third_order_stiffness, dtype=np.float64)
            self.third_order_material_stiffness_operator = ThirdOrderD(D=self._D8)

    def _apply_cr_reference_curvature(self) -> None:
        """Take ``precurvature.txt`` as geometry: the element is stress-free on its arc.

        A prebend ``k_y0`` or presweep ``k_z0`` keeps the element's arc
        (``element_frame.arc_geometry``). The corotational frame follows the arc's chord,
        and the local stiffness is the linear stiffness of the arc between its end nodes,
        condensed from straight sub-elements with the Winkler section
        (``framed_element._Chain``), written in the chord frame. The local DOFs are zero on
        the arc, so the unloaded element carries no force (``_cr_setup``).

        A pretwist rate ``k_x0`` alone keeps a straight core with the section frame at
        mid-length and the pretwist coupling in its section.
        """
        E = np.array(self._E_0_voigt, dtype=np.float64, copy=True)
        if E.size < 6:
            E = np.zeros(6, dtype=np.float64)
        if getattr(self, "_frame_arc", None) is not None:
            E[5] = 0.0                      # the twist is geometry; a thermal twist rate stays a strain
        self._cr_chord_R = None
        arc = getattr(self, "_frame_arc", None)
        if arc is not None:
            k = np.asarray(arc.curvature, dtype=np.float64).reshape(3)
            kx, ky, kz = (float(v) for v in k)
            if abs(ky) > 0.0 or abs(kz) > 0.0:
                from onedfem.pre_processing.element_library.element_frame import _align, _chord_integral

                # curved: the arc stays; the corotational frame starts on its chord
                c = _chord_integral(k, arc.length)
                S = _align(c / np.linalg.norm(c), np.array([1.0, 0.0, 0.0]))
                self._cr_chord_R = np.asarray(arc.R_mid, dtype=np.float64) @ S.T
            else:
                if getattr(self, "_winkler_asked", 1) == 3:
                    # this path keeps the modifiers whatever [winkler] asks (bug EL-014): refuse the new mode
                    raise ValueError(
                        f"Element {self.element_id}: precurvature.txt [winkler] 3 is not available on a "
                        f"corotational element with a pretwist rate alone (EL-014); use [winkler] 1")
                self._frame_arc = None
                self._frame_ctor = None
                self._frame_R0 = self._frame_R1 = arc.R_mid
                self._pretwist_rate = kx
                self.__dict__.pop("_pretwisted_section_analysis", None)
                self._sync_pretwisted_section_operators()
        self._E_0_voigt = E

    def _cr_chord_transform(self) -> np.ndarray:
        """``T`` with ``u_chord = T u_global`` on the curved element's own DOFs (slopes included)."""
        from onedfem.pre_processing.element_library.framed_element import _T

        R = self._cr_chord_R
        return _T(self, self._n_dof, R, R)

    def _cr_setup_curved(self) -> None:
        """Local ``K``, ``C`` of the arc in the chord frame; no reference-strain load."""
        n = self._n_dof
        T = self._cr_chord_transform()
        Ti = np.linalg.inv(T)               # T is orthogonal unless the element has slope DOFs
        self._cr_Ti = Ti
        # the framed kernels condense the arc's sub-elements (Winkler section) in global axes
        K_arc = np.asarray(self.element_stiffness_matrix().K_e, dtype=np.float64)
        self._K_core = Ti.T @ K_arc @ Ti
        eye = np.eye(n)
        self._C = np.array([Ti.T @ np.asarray(self.linear_geometric_stiffness_matrix(Ti @ eye[j]),
                                              dtype=np.float64) @ Ti for j in range(n)])
        self._K_sigma0 = np.zeros((n, n))
        self._f_E0 = np.zeros(n)

    # ------------------------------------------------------------------ #
    def _cr_setup(self) -> None:
        if getattr(self, "_cr_ready", False):
            return
        X = np.asarray(self.node_coords, dtype=np.float64)
        curved = getattr(self, "_cr_chord_R", None) is not None
        if getattr(self, "_frame_mesh", False):
            # framed mesh: the kernels work in the element's axes; the frame gives the geometry
            l0 = float(X[1, 0])
            R = self._cr_chord_R if curved else self._frame_R0
            self._E0 = np.asarray(R, dtype=np.float64).copy()
            self._X1 = np.asarray(self._frame_p0, dtype=np.float64).copy()
            self._X2 = self._X1 + l0 * self._E0[:, 0]
        else:
            self._X1, self._X2 = X[0].copy(), X[1].copy()
            self._E0 = _reference_frame(self._X2 - self._X1)
        self._l0 = float(np.linalg.norm(self._X2 - self._X1))
        n = self._n_dof
        logger, self.logger_operator = self.logger_operator, None
        depth = self.__dict__.get("_frame_depth", 0)
        self._frame_depth = 1        # the core's own (local) matrices, not turned to global
        try:
            if curved:
                self._frame_depth = depth     # the arc's matrices come from its framed kernels
                self._cr_setup_curved()
            else:
                self._cr_setup_straight()
        finally:
            self.logger_operator = logger
            self._frame_depth = depth
        pts = self.section_analysis.axial_points
        self._axial_pts = None if pts is None else np.asarray(pts, dtype=np.float64)
        # the quartic (Wagner) term is integrated on the straight chord, also for an arc
        self._G_gauss = [self._geometric_state(float(x), np.zeros(n))[0] for x in _GAUSS_X]
        self._cr_ready = True

    def _cr_setup_straight(self) -> None:
        """Local ``K``, ``C``, ``K_sigma(E_0)`` and ``B^T D E_0`` of the straight core."""
        n = self._n_dof
        self._K_core = np.asarray(self.element_stiffness_matrix().K_e, dtype=np.float64)
        E_saved = np.array(self._E_0_voigt, dtype=np.float64, copy=True)
        self._E_0_voigt = np.zeros_like(E_saved)
        try:
            eye = np.eye(n)
            self._C = np.array([self.linear_geometric_stiffness_matrix(eye[j]) for j in range(n)])
        finally:
            self._E_0_voigt = E_saved
        z = np.zeros(n, dtype=np.float64)
        self._K_sigma0 = np.asarray(self.linear_geometric_stiffness_matrix(z), dtype=np.float64)
        self._f_E0 = np.asarray(self._precurvature_equivalent_load(), dtype=np.float64)

    # ------------------------------------------------------------------ #
    # Kinematics
    # ------------------------------------------------------------------ #
    def _local_dofs(self, U_e: np.ndarray) -> np.ndarray:
        """Local deformational DOFs ``p`` (core element order) of the global state ``U_e``."""
        return self._local_dofs_batch(np.asarray(U_e, dtype=np.float64)[None, :])[0]

    def _local_dofs_batch(self, U: np.ndarray) -> np.ndarray:
        """``p`` (m, n) for global states ``U`` (m, n)."""
        return battini_p_batch(
            U,
            self._X1,
            self._X2,
            self._E0,
            self._l0,
            self._local_extras,
            self.element_id,
        )

    def _local_extras(self, U: np.ndarray, p: np.ndarray) -> np.ndarray:
        """Core-element extra DOFs from the global ones (scalars of the section: unchanged)."""
        return U[:, 12:]

    def _steps(self, h: float) -> np.ndarray:
        s = np.full(12, h)
        s[[0, 1, 2, 6, 7, 8]] *= self._l0
        return s

    def _local_jacobian(self, U_e: np.ndarray) -> np.ndarray:
        """``B = dp/dU`` by the complex step (exact to round-off)."""
        n = self._n_dof
        h = 1e-30
        Z = np.tile(U_e.astype(np.complex128), (n, 1))
        Z[np.arange(n), np.arange(n)] += 1j * h
        return (self._local_dofs_batch(Z).imag / h).T

    def _local_hessian_contraction(self, U_e: np.ndarray, f: np.ndarray) -> np.ndarray:
        """``sum_i f_i d2p_i/dU2`` on the twelve standard DOFs (``p`` is linear in the extras,
        with coefficients that do not depend on the standard DOFs)."""
        n = self._n_dof
        hs = self._steps(_H2)
        j, k = np.triu_indices(12)
        m = j.size
        D = np.zeros((4, m, n))
        for c, (sj, sk) in enumerate(((1, 1), (1, -1), (-1, 1), (-1, -1))):
            D[c, np.arange(m), j] += sj * hs[j]
            D[c, np.arange(m), k] += sk * hs[k]
        vals = (self._local_dofs_batch((U_e[None, :] + D.reshape(-1, n))) @ f).reshape(4, m)
        h2 = (vals[0] - vals[1] - vals[2] + vals[3]) / (4 * hs[j] * hs[k])
        Kg = np.zeros((n, n))
        Kg[j, k] = h2
        Kg[k, j] = h2
        return Kg

    # ------------------------------------------------------------------ #
    # Local energy
    # ------------------------------------------------------------------ #
    def _local_force_and_tangent(self, p: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        return cubic_quartic_force_and_tangent(
            p,
            self._K_core,
            self._C,
            self._axial_pts,
            self._G_gauss,
            _GAUSS_W,
            self._l0,
            f_E0=self._f_E0,
            K_sigma0=self._K_sigma0,
        )

    # ------------------------------------------------------------------ #
    # Nonlinear element interface
    # ------------------------------------------------------------------ #
    def local_deformation(self, U_e: np.ndarray) -> np.ndarray:
        """Local deformational DOFs ``p`` (for results and tests)."""
        self._cr_setup()
        return self._local_dofs(np.asarray(U_e, dtype=np.float64).ravel())

    def gauss_point_states(self, U_e: np.ndarray, gauss_data: List[Any]) -> List[Tuple[np.ndarray, np.ndarray, float]]:
        """``(strain, section forces, energy per length)`` at the cached Gauss points of the element's
        stiffness, for the global state ``U_e``, in the section's own turned axes
        (``utilities/gauss_states.py``)."""
        return gauss_states(self, U_e, gauss_data)

    def _warping_geometric_terms(self) -> Optional[np.ndarray]:
        """Second-order section terms (7, k) per unit of the core's strains from row 6 on, or ``None``."""
        return None

    def _extra_section_state(self, xi: float, p: np.ndarray, n: int) -> Tuple[Any, float]:
        """Section forces (n,) and energy at ``xi`` of energy terms the other elements do not have."""
        return 0.0, 0.0

    def bending_mesh_measure(self, U: np.ndarray) -> np.ndarray:
        """``(m,)``: the element's own bending rotation times its length over the radius of gyration, for
        global states ``U`` (m, n). Above about 0.5 the element is too long (EL-013, membrane locking).

        The radii come from the element's stiffness: in pure bending a plane has the rotational
        stiffness ``2 EI / l`` and the axial one is ``EA / l``.
        """
        self._cr_setup()
        p, K = self._local_dofs_batch(np.asarray(U, dtype=np.float64)), self._K_core
        q2 = np.zeros(p.shape[0])
        for i, j in ((4, 10), (5, 11)):
            r2 = 0.5 * (K[i, i] - K[i, j]) / K[0, 0]
            q2 += (p[:, j] - p[:, i]) ** 2 * self._l0 ** 2 / r2
        return np.sqrt(q2)

    def element_force_vector(self):
        """The external loads. The initial strain's load ``int B^T D E_0`` turns with the element,
        so it is in ``internal_force_vector`` (``_f_E0``), not here."""
        E = self._E_0_voigt
        self._E_0_voigt = np.zeros_like(E)
        try:
            return super().element_force_vector()
        finally:
            self._E_0_voigt = E

    def internal_force_vector(self, U_e: np.ndarray) -> np.ndarray:
        self._cr_setup()
        U = np.asarray(U_e, dtype=np.float64).ravel()
        p = self._local_dofs(U)
        f, _ = self._local_force_and_tangent(p)
        return self._local_jacobian(U).T @ f

    def tangent_stiffness_matrix(self, U_e: np.ndarray) -> np.ndarray:
        self._cr_setup()
        U = np.asarray(U_e, dtype=np.float64).ravel()
        p = self._local_dofs(U)
        f, H = self._local_force_and_tangent(p)
        B = self._local_jacobian(U)
        K = B.T @ H @ B + self._local_hessian_contraction(U, f)
        return 0.5 * (K + K.T) if np.allclose(self._K_core, self._K_core.T) else K


class CorotationalEulerBernoulliBeamElement3D(CorotationalMixin, LinearEulerBernoulliBeamElement3D):
    """Corotational Euler-Bernoulli beam (shear-rigid core, classical section stiffness)."""

    reduced_isotropic_section = True
    element_type_name = "Corotational-EB-3D"


class CorotationalTimoshenkoBeamElement3D(CorotationalMixin, LinearTimoshenkoBeamElement3D):
    """Corotational Timoshenko beam on the coupled Saint-Venant section stiffness."""

    reduced_isotropic_section = True
    element_type_name = "Corotational-Timoshenko-3D"


class CorotationalBenscoterBeamElement3D(CorotationalMixin, LinearBenscoterBeamElement3D):
    """Corotational Benscoter beam: restrained warping and large twist on thin-walled sections."""

    element_type_name = "Corotational-Benscoter-3D"

    def _warping_geometric_terms(self) -> Optional[np.ndarray]:
        X: Optional[np.ndarray] = self.section_analysis.benscoter_geometric_terms
        return X


class CorotationalGBTBeamElement3D(CorotationalMixin, LinearGBTBeamElement3D):
    """Corotational GBT beam: large rotations of the section, with its warping and
    distortional modes linear in the element's own frame.

    The second-order terms are those of the global section forces (``_geometric_state``):
    the corotational frame carries the large rotations, and the cubic and quartic terms
    the Wagner, offset and stretch effects of moderate local rotation. The distortional
    modes have no wall-level geometric stiffness, so local and distortional buckling are
    not captured here (``LinearGBTBeamElement3D.linear_geometric_stiffness_matrix`` has them).

    **Brazier flattening.** A mode moves the walls in the section plane, so the beam
    curvature strains the moved fibres: ``e_B = sum_k a_k g_k . kappa``
    (``SectionAnalysis.gbt_brazier_terms``). Its work against the wall stresses of the GBT
    strains, ``sum_k a_k kappa^T T_k E``, and its own energy
    ``1/2 sum_kl a_k a_l kappa^T Q_kl kappa`` are added to the local energy at the Gauss
    points: the compressed flange of a bent box bows towards the neutral axis and the
    bending stiffness falls (Brazier 1927). Both are of third and fourth order in the local
    DOFs, as the other corotational terms.
    """

    element_type_name = "Corotational-GBT-3D"

    linear_geometric_stiffness_matrix = GeometricStiffnessMixin.linear_geometric_stiffness_matrix

    def _cr_setup(self) -> None:
        if getattr(self, "_cr_ready", False):
            return
        super()._cr_setup()
        bz = self.section_analysis.gbt_brazier_terms(self.n_modes, self.n_shear) if self.n_modes else None
        self._brazier = None
        if bz is not None:
            self._brazier = (bz[0], bz[1], [self._brazier_rows(float(x)) for x in _GAUSS_X])

    def _brazier_rows(self, xi: float) -> np.ndarray:
        """``z = [a, kappa, E]`` at ``xi`` from the local DOFs."""
        m, p, r = self.n_modes, self.n_warping, self._reduced_rows
        B = self._B_at(xi)[0].copy()
        B[r] = self._B_at(0.0)[0][r]
        return np.vstack([self._field_interpolation(xi)[6 + p:6 + p + m], B[1:3], B])

    def _extra_section_state(self, xi: float, p: np.ndarray, n: int) -> Tuple[Any, float]:
        if self._brazier is None:
            return 0.0, 0.0
        T, Q, _ = self._brazier
        return _brazier_section_state(T, Q, self._brazier_rows(xi) @ p, slice(1, 3))

    def _local_force_and_tangent(self, p: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        f, H = super()._local_force_and_tangent(p)
        if self._brazier is None:
            return f, H
        T, Q, rows = self._brazier
        detJ = 0.5 * self._l0
        for Z, wg in zip(rows, _GAUSS_W):
            g, Hz = brazier_energy_derivatives(T, Q, Z @ p)
            f = f + wg * detJ * Z.T @ g
            H = H + wg * detJ * Z.T @ Hz @ Z
        return f, H

    def _geometric_state(self, xi: float, U_e: np.ndarray):
        """Timoshenko rows of ``[v', w', phi', phi]`` and the terms of the GBT section forces.

        The section forces are the first six rows of ``D (B U_e - E_0)``: the resultants on
        the plane-section strains, with the warping amplitudes' part. The shear strains are
        taken at the centre, as the reduced shear rule sees them.
        """
        U_e = np.asarray(U_e, dtype=np.float64).ravel()
        e = self._B_at(float(xi))[0] @ U_e
        r = self._reduced_rows
        e[r] = (self._B_at(0.0)[0] @ U_e)[r]
        e[:6] -= self._E_0_voigt
        F = self._D_gbt[:6] @ e
        return linear_rows(self.L, float(xi), self._n_dof), self._geometric_terms_matrix() @ F


class CorotationalGeneralisedModeBeamElement3D(CorotationalMixin, LinearGeneralisedModeBeamElement3D):
    """Corotational beam on a provider's mode basis: large rotations of the section, with
    every field of the basis linear in the element's own frame (R23 step 4, E3c).

    The frame takes the rigid motion out of the six plane-section amplitudes; the other
    amplitudes are scalars of the section and pass through. The local energy is the core's
    ``1/2 p^T K p`` plus

    - the second-order terms of the section forces on the plane-section motions
      (``_geometric_state``, R7), as the other corotational beams have them: the cubic term
      ``1/2 p^T K_sigma(p) p`` and the quartic Wagner term. The section forces are the first
      six rows of the basis' stiffness on ``[q'; q]`` at the element's centre, so the other
      fields' share of them is included;
    - **Brazier flattening** (``mode_basis.brazier``, contract 3.19): a field that moves the
      section in its plane changes the lever arm of the bending strain, so with the
      non-rigid amplitudes ``a``, the bending curvatures ``kappa = (theta_y', theta_z')`` and
      the state ``E = [q'; q]`` the energy per unit length gains
      ``a_k kappa_c T_kce E_e + 1/2 Q_klcd a_k a_l kappa_c kappa_d``, at the element's centre
      (the stiffness' own one-point rule).

    The provider's geometric tensor of the basis is not used here. Its cubic energy, the
    stresses of the whole state on its own quadratic strains, has no quartic partner in the
    contract, and without it a field that turns the walls (ovalisation) drives the hoop
    stretch through the quadratic strain and softens itself without bound. Local and
    distortional buckling are therefore those of the linear element's buckling jobs
    (``LinearGeneralisedModeBeamElement3D.linear_geometric_stiffness_matrix``), not of this
    element's load path, as for ``CorotationalGBTBeamElement3D``.

    The section must carry the Brazier terms (``attach_section_analyses`` asks for them
    where a job has this element).
    """

    element_type_name = "Corotational-GeneralisedMode-3D"
    supports_element_frame = False
    supports_section_load = False        # a load on the section would have to turn with it
    needs_mode_basis_brazier = True      # the job builds mode_basis.brazier for it

    #: the basis' forces are ``[N, V_y, V_z, T, M_y, M_z]``, right-handed
    _shear_rows, _torque_row = [1, 2], 3
    _element_force_order = np.array([[1.0, 0, 0, 0, 0, 0], [0, 0, 0, 0, -1.0, 0], [0, 0, 0, 0, 0, 1.0],
                                     [0, 1.0, 0, 0, 0, 0], [0, 0, 1.0, 0, 0, 0], [0, 0, 0, 1.0, 0, 0]])

    linear_geometric_stiffness_matrix = GeometricStiffnessMixin.linear_geometric_stiffness_matrix

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        if getattr(self.mode_basis, "brazier", None) is None:
            raise ValueError(
                f"Element {self.element_id}: CorotationalGeneralisedModeBeamElement3D needs a mode basis with "
                "its Brazier terms (contract 3.19; SectionAnalysis.from_solid(mode_basis_brazier=True))")

    def _geometric_state(self, xi: float, U_e: np.ndarray):
        """Timoshenko rows of ``[v', w', phi', phi]`` and the terms of the basis' section forces.

        The section forces are the first six rows of ``K [q'; q]`` at the centre: the
        resultants that work on the plane-section rates, with every field's part.
        """
        U_e = np.asarray(U_e, dtype=np.float64).ravel()
        F = self._element_force_order @ self._D_q[:6] @ (self.strain_operator(0.0) @ U_e - self._E_0_voigt)
        return linear_rows(self.L, float(xi), self._n_dof), self._geometric_terms_matrix() @ F

    def _cr_setup(self) -> None:
        if getattr(self, "_cr_ready", False):
            return
        super()._cr_setup()
        T, Q = (np.asarray(x, dtype=np.float64) for x in self.mode_basis.brazier)
        self._brazier = None
        if T.shape[0]:
            G = self.strain_operator(0.0)
            Z = np.vstack([self.interpolation(0.0)[6:], G[4:6], G])
            self._brazier = (T, Q, Z)

    def _local_force_and_tangent(self, p: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        f, H = super()._local_force_and_tangent(p)
        if self._brazier is None:
            return f, H
        T, Q, Z = self._brazier
        z = self._brazier_state(Z, p)
        g, Hz = brazier_energy_derivatives(T, Q, z)
        return f + self._l0 * Z.T @ g, H + self._l0 * Z.T @ Hz @ Z

    def _brazier_state(self, Z: np.ndarray, p: np.ndarray) -> np.ndarray:
        """``z = [a, kappa, E]`` at the centre, with ``E`` the elastic state, whose axial stress it is."""
        z: np.ndarray = Z @ p
        z[-self._E_0_voigt.size:] -= self._E_0_voigt
        return z

    def _extra_section_state(self, xi: float, p: np.ndarray, n: int) -> Tuple[Any, float]:
        if self._brazier is None:
            return 0.0, 0.0
        T, Q, Z = self._brazier
        return _brazier_section_state(T, Q, self._brazier_state(Z, p), slice(4, 6))


def _brazier_section_state(T: np.ndarray, Q: np.ndarray, z: np.ndarray, curvatures: slice) -> Tuple[np.ndarray, float]:
    """Section forces on ``E`` and energy of the Brazier terms at ``z = [a, kappa, E]``. ``kappa`` are the rows
    ``curvatures`` of ``E`` and ``a`` its last ones."""
    m = T.shape[0]
    g, _ = brazier_energy_derivatives(T, Q, z)
    a, k, E = z[:m], z[m:m + 2], z[m + 2:]
    F = g[m + 2:].copy()
    F[curvatures] += g[m:m + 2]
    F[-m:] += g[:m]
    return F, float(a @ ((T @ E) @ k) + 0.5 * np.einsum("klcd,k,l,c,d->", Q, a, a, k, k))


def brazier_energy_derivatives(T: np.ndarray, Q: np.ndarray, z: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Gradient and Hessian of ``W = a^T (kappa . T E) + 1/2 a a kappa kappa . Q`` in ``z = [a, kappa, E]``.

    ``T`` is ``(m, 2, n)`` and ``Q`` ``(m, m, 2, 2)`` (``SectionAnalysis.gbt_brazier_terms``).
    """
    m, n = T.shape[0], T.shape[2]
    a, k, E = z[:m], z[m:m + 2], z[m + 2:]
    ia, ik, ie = slice(0, m), slice(m, m + 2), slice(m + 2, m + 2 + n)
    TE = T @ E                                   # (m, 2)
    Tk = np.einsum("kce,c->ke", T, k)            # (m, n)
    g = np.zeros(m + 2 + n)
    H = np.zeros((m + 2 + n, m + 2 + n))
    g[ia] = TE @ k
    g[ik] = a @ TE
    g[ie] = a @ Tk
    H[ia, ik] = TE
    H[ia, ie] = Tk
    H[ik, ie] = np.einsum("k,kce->ce", a, T)
    # quartic part
    Qkk = np.einsum("klcd,c,d->kl", Q, k, k)     # (m, m)
    Qaa = np.einsum("klcd,k,l->cd", Q, a, a)     # (2, 2)
    Qak = np.einsum("klcd,l,d->kc", Q, a, k) + np.einsum("klcd,l,c->kd", Q, a, k)
    g[ia] += Qkk @ a
    g[ik] += Qaa @ k
    H[ia, ia] += Qkk
    H[ik, ik] += Qaa
    H[ia, ik] += Qak
    H = np.triu(H) + np.triu(H, 1).T
    return g, H


class _CorotationalThirdOrder(CorotationalMixin):
    """Third-order beams: nodal shear strains in the node's own frame give the local slopes."""

    _shear_rows = None

    def _cr_setup(self) -> None:
        if getattr(self, "_cr_ready", False):
            return
        super()._cr_setup()
        # shear strains are held in the node frame N (kinked or twisted meshes); the
        # element's section axes at the node are its own frame E0 there
        Q = []
        for N in (getattr(self, "_frame_N0", None), getattr(self, "_frame_N1", None)):
            Q.append(np.eye(2) if N is None else (self._E0.T @ np.asarray(N, dtype=np.float64))[1:, 1:])
        self._slope_Q = Q

    def _local_extras(self, U: np.ndarray, p: np.ndarray) -> np.ndarray:
        Q0, Q1 = self._slope_Q
        g0 = U[:, 12:14] @ Q0.T
        g1 = U[:, 14:16] @ Q1.T
        out = U[:, 12:].copy()
        out[:, 0] = g0[:, 0] + p[:, 5]
        out[:, 1] = g0[:, 1] - p[:, 4]
        out[:, 2] = g1[:, 0] + p[:, 11]
        out[:, 3] = g1[:, 1] - p[:, 10]
        return out


class CorotationalReddyBeamElement3D(_CorotationalThirdOrder, LinearReddyBeamElement3D):
    """Corotational Reddy beam: third-order shear (shear lag of the slaved warping) at large rotation."""

    element_type_name = "Corotational-Reddy-3D"


class CorotationalLevinsonBeamElement3D(_CorotationalThirdOrder, LinearLevinsonBeamElement3D):
    """Corotational Levinson beam (non-variational third-order shear; unsymmetric tangent)."""

    element_type_name = "Corotational-Levinson-3D"
