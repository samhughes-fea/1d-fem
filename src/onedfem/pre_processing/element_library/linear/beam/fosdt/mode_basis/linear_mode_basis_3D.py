# pre_processing/element_library/linear/beam/fosdt/mode_basis/linear_mode_basis_3D.py
"""
2-node 3D beam on any basis of section fields from the section provider ([R23](docs/r/R23_generalised_mode_beam.md)).

**Kinematics:** the section displacement is ``U(x) = Phi q(x)``, with ``Phi`` the provider's
fields (never seen here) and ``q`` their ``n`` amplitudes. The first six fields are the
plane-section motions, so a node carries ``[u, v, w, theta_x, theta_y, theta_z, q_7, ..., q_n]``
and supports, point loads and distributed loads act on the first six as for every beam.

**DOFs:** per node the six standard DOFs, then the ``n - 6`` other amplitudes. Element order:
the 12 standard DOFs (node 1, node 2), then the extra DOFs of node 1, then those of node 2
(as ``LinearGBTBeamElement3D``).

**Strains:** ``[q', q]`` (``2n``); ``D`` is ``SectionAnalysis.mode_basis.stiffness``
``[[A, B], [B^T, C]]`` in the element frame. Only first derivatives appear, so the
amplitudes are linear Lagrange (C0): no Hermite interpolation and no slaving.
On a straight section the rows and columns of the translation amplitudes
are set to zero (``translation_free_stiffness``): a translation strains nothing there, and
the provider's round-off would act as an elastic foundation.

**Quadrature:** one point at the centre for the whole energy. ``q'`` is constant on the
element, so the ``q'q'`` block is exact; the terms with ``q`` are reduced, as the shear of
the Timoshenko element, so the element does not lock. ``A`` is positive definite for any
basis and, with ``q' = 0``, ``q^T C q`` vanishes only for rigid motion, so the element has no
spurious zero-energy modes.

**Mass:** ``int N^T M_q N dx`` (two-point rule, exact) with ``M_q = mode_basis.mass``.

**Geometric stiffness:** ``K_sigma(U_e) = int G^T S G dx`` with
``S = mode_basis.prestress_stiffness(state=G U_e)``, the provider's geometric tensor
(contract 3.19) contracted with the element's own strains ``[q'; q]``: the prebuckling
stresses are those of the whole basis state, so warping restraint, shear lag and
distortion of the prebuckling state act, and the extra rows give local and distortional
buckling. Same one-point rule as the stiffness. The section needs
``SectionAnalysis.from_solid(mode_basis_geometric_tensor=True)`` (job sections build it
for buckling and P-delta jobs).

**Thermal and moisture loads** (``thermal_load.txt``): the section's free beam enters as the
initial state ``e_T`` of ``[q'; q]`` (``_free_amplitudes``), so the section forces are
``D ([q'; q] - e_T)`` and the geometric stiffness sees the elastic state.

**Loads on the section's mesh** (``section_load.txt``, R25): ``int N^T Phi^T f dx`` and end
loads ``Phi^T f`` on every amplitude, with ``Phi = mode_basis.fields``.

**Limits:** no precurvature or pretwist frame, no wall loads, no corotational version;
supports other than whole-node clamps come with the job input.
"""

from __future__ import annotations

import numpy as np

from ..gbt import gbt_modes_of_row
from ..timoshenko import (
    LinearTimoshenkoBeamElement3D,
)

_N_STD = 12
TRANSLATION_ROUND_OFF = 1e-10     # largest translation entry of D allowed, relative to D's largest


def translation_free_stiffness(stiffness, n: int, element_id: int = -1, rates=(0.0, 0.0, 0.0)) -> np.ndarray:
    """The mode-basis stiffness ``D`` (2n, 2n) with the rows and columns of the translation
    amplitudes ``q`` of ``u, v, w`` (strains ``n``, ``n + 1``, ``n + 2``) set to zero.

    A translation strains nothing, so those entries are zero by construction; a provider's
    ``D`` carries round-off there (about 1e-14 of its largest entry, depending on the BLAS
    that summed it). In a beam that round-off is an elastic foundation on the translations, and
    over a long beam with large displacements its lever ``k L^4 / EI`` turns it into errors of
    1e-5 (a free 8 m box under a thermal load). The derivatives ``q'`` of the translations
    are kept. An entry larger than ``TRANSLATION_ROUND_OFF`` times ``D``'s largest is not
    round-off, and the matrix is refused.

    ``rates`` are the basis' ``rates`` (``ModeBasis.rates``): a section solved on a curved or
    twisted beam strains under a translation (``gamma = u' + k x u``), so its translation
    entries are true terms, and its ``D`` is returned unchanged.
    """
    D = np.array(stiffness, dtype=np.float64)
    if np.any(np.asarray(rates, dtype=np.float64) != 0.0):
        return D
    rows = np.arange(n, n + 3)
    scale = float(np.abs(D).max()) if D.size else 0.0
    worst = max(float(np.abs(D[rows]).max()), float(np.abs(D[:, rows]).max())) if D.size else 0.0
    if worst > TRANSLATION_ROUND_OFF * scale:
        raise ValueError(f"Element {element_id}: the mode-basis stiffness gives the translations u, v, w a "
                         f"stiffness of {worst:.3e}, {worst / scale:.1e} of its largest entry; a translation "
                         "strains nothing, so the section provider's stiffness is wrong")
    D[rows, :] = 0.0
    D[:, rows] = 0.0
    return D


class LinearGeneralisedModeBeamElement3D(LinearTimoshenkoBeamElement3D):
    """Beam whose nodes carry the amplitudes of a provider's mode basis (``SectionAnalysis.mode_basis``).

    ``element_dictionary["extra_dofs"]`` gives ``n - 6`` per element (the basis' fields after
    the six plane-section motions).
    """

    supports_element_frame = False
    supports_section_load = True
    needs_mode_basis = True          # built only on a provider section with a mode basis
    element_type_name = "GeneralisedMode-3D"
    _thin_walled_warping_dof = True

    @classmethod
    def _nodal_dof_count(cls, element_dictionary: dict, idx: int, warp_mesh: bool) -> int:
        n = gbt_modes_of_row(element_dictionary, idx, "extra_dofs")
        if n < 0:
            raise ValueError("LinearGeneralisedModeBeamElement3D needs element_dictionary['extra_dofs'] >= 0")
        return 6 + n

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._read_section(kwargs["element_dictionary"])

    def _read_section(self, element_dictionary: dict) -> None:
        """What the element takes from its section: here the provider's mode basis."""
        eid = self.element_id
        if not self.has_thin_walled_section:
            raise ValueError(f"Element {eid}: LinearGeneralisedModeBeamElement3D needs a provider section")
        mb = getattr(self.section_analysis, "mode_basis", None)
        if mb is None:
            raise ValueError(f"Element {eid}: the section carries no mode_basis (contract 3.5; "
                             "SectionAnalysis.from_solid(mode_basis=...))")
        self.mode_basis = mb
        self.n_fields = int(mb.n)
        if self.dof_per_node != self.n_fields:
            raise ValueError(f"Element {eid}: {self.dof_per_node} DOFs per node, the mode basis has "
                             f"{self.n_fields} fields")
        if self._wall_load_q is not None:
            raise NotImplementedError(f"Element {eid}: wall loads are not available for "
                                      "LinearGeneralisedModeBeamElement3D yet")
        self._D_q = translation_free_stiffness(mb.stiffness, self.n_fields, eid,
                                               rates=getattr(mb, "rates", (0.0, 0.0, 0.0)))
        self._M_q = np.asarray(mb.mass, dtype=np.float64)
        self._E_0_voigt = self._free_amplitudes()        # (2n,), zero without a thermal load
        self._T = self._support_frames(element_dictionary)
        self._section_line, self._section_ends = self._section_loads(element_dictionary)

    def _section_loads(self, element_dictionary: dict):
        """``Phi^T f`` of the loads on the section's nodes (``section_load.txt``, R25): per unit
        length (n,) or ``None``, and ``{end: (n,)}`` at the element's nodes."""
        from onedfem.pre_processing.element_library.element_dictionary_keys import SECTION_LOAD_KEY

        per_element = element_dictionary.get(SECTION_LOAD_KEY)
        load = None if per_element is None else per_element[self._element_index(element_dictionary)]
        if load is None:
            return None, {}
        if not self.supports_section_load:
            raise NotImplementedError(f"Element {self.element_id}: {type(self).__name__} takes no loads on the "
                                      "section's mesh (section_load.txt)")
        if self.mode_basis.fields is None:
            raise ValueError(f"Element {self.element_id}: the mode basis carries no nodal fields for section_load.txt")
        Phi = np.asarray(self.mode_basis.fields, dtype=np.float64)
        return (None if load.line is None else Phi.T @ load.line), {k: Phi.T @ f for k, f in load.ends.items()}

    def _element_index(self, element_dictionary: dict) -> int:
        return int(np.flatnonzero(np.asarray(element_dictionary["ids"]) == self.element_id)[0])

    def _set_thermal_strain(self) -> None:
        """The free amplitudes come from the basis (``_free_amplitudes``), which is not read yet."""
        self._check_thermal_load()

    def _free_amplitudes(self) -> np.ndarray:
        """``e_T`` (2n,): the free beam of the thermal load as amplitudes ``[q'; q]`` (R24).

        Its strains ``psi_T`` are the rates of the plane-section motions, and its warping
        ``g_T`` is projected on the basis' fields (nodal least squares). What the fields
        cannot take of ``g_T`` stays outside the amplitudes: the interior of the beam is exact
        for any basis, and a held node restrains the projected part. Sets ``_f_residual`` (n,),
        the work of the residual stresses on the fields' rates: it loads the ends of the beam
        only, where those stresses have to die out.
        """
        n = self.n_fields
        self._f_residual = np.zeros(n)
        e = np.zeros(2 * n)
        if self.thermal_load is None:
            return e
        mb, response = self.mode_basis, self.thermal_load.response
        if mb.fields is None:
            raise ValueError(f"Element {self.element_id}: the mode basis carries no nodal fields for a thermal load")
        # [eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi] -> rates of [u, v, w, theta_x, theta_y, theta_z]
        e[:6] = np.asarray(response.free_strains, dtype=np.float64)[[0, 3, 4, 5, 1, 2]]
        e[n:] = np.linalg.lstsq(np.asarray(mb.fields, dtype=np.float64),
                                np.asarray(response.warping, dtype=np.float64), rcond=None)[0]
        # the rates of the six plane-section motions meet the section forces of the residual stresses: zero
        self._f_residual[6:] = np.asarray(mb.fields)[:, 6:].T @ self.thermal_load.residual_rate_load
        return e

    def _support_frames(self, element_dictionary: dict) -> np.ndarray:
        """``T`` (n_dof, n_dof): element DOFs from support-frame coordinates (identity without one).

        At a node with a support frame ``Q`` (``mode_basis_supports``) the extra DOFs are ``z``
        and the amplitudes ``q_extra = Q z``.
        """
        from onedfem.pre_processing.element_library.element_dictionary_keys import NODE_FRAMES_KEY

        T = np.eye(self._n_dof)
        frames = element_dictionary.get(NODE_FRAMES_KEY) or {}
        e = self.n_fields - 6
        for end, node in enumerate((int(self.element_array[1]), int(self.element_array[2]))):
            Q = frames.get(node)
            if Q is None:
                continue
            Q = np.asarray(Q, dtype=np.float64)
            if Q.shape != (e, e):
                raise ValueError(f"Element {self.element_id}: support frame at node {node} is {Q.shape}, "
                                 f"the basis has {e} extra fields")
            c = _N_STD + end * e
            T[c:c + e, c:c + e] = Q
        return T

    # ------------------------------------------------------------------ #
    def field_columns(self, k: int):
        """Element columns of amplitude ``k`` at node 1 and node 2."""
        if k < 6:
            return k, 6 + k
        e = self.n_fields - 6
        c1 = _N_STD + (k - 6)
        return c1, c1 + e

    @property
    def _columns(self) -> np.ndarray:
        """``(n, 2)``: the element columns of each amplitude at the two nodes."""
        if not hasattr(self, "_columns_cache"):
            self._columns_cache = np.array([self.field_columns(k) for k in range(self.n_fields)])
        return self._columns_cache

    def interpolation(self, xi: float) -> np.ndarray:
        """``N`` (n, n_dof): ``q`` at ``xi`` from the element DOFs (support frames included)."""
        return self._interpolation(xi) @ self._T

    def _interpolation(self, xi: float) -> np.ndarray:
        n = self.n_fields
        N = np.zeros((n, self._n_dof))
        c = self._columns
        N[np.arange(n), c[:, 0]] = 0.5 * (1.0 - xi)
        N[np.arange(n), c[:, 1]] = 0.5 * (1.0 + xi)
        return N

    def strain_operator(self, xi: float = 0.0) -> np.ndarray:
        """``G`` (2n, n_dof): ``[q'; q]`` at ``xi``."""
        n = self.n_fields
        G = np.zeros((2 * n, self._n_dof))
        c = self._columns
        G[np.arange(n), c[:, 0]] = -1.0 / self.L
        G[np.arange(n), c[:, 1]] = 1.0 / self.L
        G[n:] = self._interpolation(xi)
        return G @ self._T

    def D_matrix(self) -> np.ndarray:
        return self._D_q

    # ------------------------------------------------------------------ #
    def element_stiffness_matrix(self):
        from onedfem.pre_processing.element_library.gauss_point_data import ElementObject, StiffnessGaussPointData

        self._assert_logging_ready()
        G = self.strain_operator(0.0)
        detJ = self.jacobian_determinant
        Ke = G.T @ self._D_q @ G * (2.0 * detJ)
        Ke = 0.5 * (Ke + Ke.T)
        N = self.interpolation(0.0)
        gauss = [StiffnessGaussPointData(xi=0.0, weight=2.0, B_matrix=G.copy(), D_matrix=self._D_q.copy(),
                                         jacobian=float(detJ), shape_functions=N.copy(),
                                         shape_derivatives=G[:self.n_fields].copy())]
        if self.logger_operator:
            self.logger_operator.log_text("stiffness", f"\n=== Element {self.element_id} {self.element_type_name} K_e {Ke.shape} ===")
            self.logger_operator.log_matrix("stiffness", Ke, {"name": "Element Stiffness Matrix"})
            self.logger_operator.flush("stiffness")
        return ElementObject(element_id=self.element_id, element_type=self.element_type_name, K_e=Ke,
                             gauss_data=gauss, integration_scheme="Gauss-Legendre, one point")

    def element_mass_matrix(self):
        from onedfem.pre_processing.element_library.gauss_point_data import MassObject

        self._assert_logging_ready()
        M_e = np.zeros((self._n_dof, self._n_dof))
        for xi_g, w_g in zip(*np.polynomial.legendre.leggauss(2)):
            N = self.interpolation(float(xi_g))
            M_e += N.T @ self._M_q @ N * (w_g * self.jacobian_determinant)
        return MassObject(element_id=self.element_id, element_type=self.element_type_name, M_e=0.5 * (M_e + M_e.T))

    def linear_geometric_stiffness_matrix(self, U_e: np.ndarray) -> np.ndarray:
        """Geometric stiffness ``K_sigma`` (n_dof, n_dof) about the element state ``U_e``.

        ``K_sigma = G^T S G * L`` at the centre, ``S = sum_i E_i T[i]`` for the strains
        ``E = G U_e`` and the provider's ``mode_basis.geometric_tensor`` ``T`` (2n, 2n, 2n),
        on the energy ``1/2 int [q'; q]^T S [q'; q] dx`` (R23 section 6).
        """
        U_e = np.asarray(U_e, dtype=np.float64).ravel()
        if U_e.size != self._n_dof:
            raise ValueError(f"expected {self._n_dof} element DOFs, got {U_e.size}")
        if getattr(self.mode_basis, "geometric_tensor", None) is None:
            raise ValueError(f"Element {self.element_id}: the mode basis has no geometric tensor (contract 3.19; "
                             "SectionAnalysis.from_solid(mode_basis_geometric_tensor=True))")
        G = self.strain_operator(0.0)
        S = self.mode_basis.prestress_stiffness(state=G @ U_e - self._E_0_voigt)
        K = G.T @ S @ G * (2.0 * self.jacobian_determinant)
        return 0.5 * (K + K.T)

    def _precurvature_equivalent_load(self) -> np.ndarray:
        """``int G^T (D e_T - r) dx`` by the stiffness' one-point rule: the free expansion as nodal
        loads, ``r`` the residual stresses' part (``_free_amplitudes``)."""
        if not np.any(self._E_0_voigt):
            return np.zeros(self._n_dof)
        f = self._D_q @ self._E_0_voigt
        f[:self.n_fields] -= self._f_residual
        return self.strain_operator(0.0).T @ f * (2.0 * self.jacobian_determinant)

    def _wall_load_vector(self) -> np.ndarray:
        """Loads on the section's mesh: ``int N^T Phi^T f dx`` and the end loads (R25)."""
        F = np.zeros(self._n_dof)
        if self._section_line is not None:
            F += self.interpolation(0.0).T @ self._section_line * (2.0 * self.jacobian_determinant)
        for end, f in self._section_ends.items():
            F += self.interpolation(2.0 * end - 1.0).T @ f
        return F
