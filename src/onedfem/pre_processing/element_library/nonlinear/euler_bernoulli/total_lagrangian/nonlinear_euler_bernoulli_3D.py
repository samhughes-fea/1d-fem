# pre_processing/element_library/nonlinear/euler_bernoulli/total_lagrangian/nonlinear_euler_bernoulli_3D.py
"""
2-node 3D Euler-Bernoulli beam, Total Lagrangian (TL) geometric nonlinearity.

Linear operators, loads, mass and warping come from
``LinearEulerBernoulliBeamElement3D``. This module adds Green–Lagrange Gauss
assembly for ``F_int`` and ``K_T``.

**See Also:** ``docs/r/R8_total_lagrangian.md``.
"""

from typing import Any, List, Tuple

import numpy as np

from onedfem.pre_processing.element_library.linear import LinearEulerBernoulliBeamElement3D
from onedfem.pre_processing.element_library.nonlinear.euler_bernoulli.total_lagrangian.utilities import (
    GeometricStiffnessOperator,
    GreenLagrangeStrainOperator,
    StressResultantOperator,
)
from onedfem.pre_processing.element_library.nonlinear.own_states import states_from_strains

_NL_W_DOF = 14


class NonlinearEulerBernoulliBeamElement3D(LinearEulerBernoulliBeamElement3D):
    """TL EB: Green–Lagrange strain, ``S = D @ E``, material and geometric tangents from Gauss sums."""

    supports_thermal_load = False

    #: The tangent and internal force are not rotated by ``framed_element``: refuse rotated or
    #: curved meshes rather than inherit the linear parent's frame support.
    supports_element_frame = False
    #: the theory holds to about 0.1 rad: jobs warn beyond it (``BendingMeshCheck``)
    moderate_rotation = True
    bending_interpolation = "hermite"

    element_type_name = "Euler-Bernoulli-3D-Nonlinear"

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.green_lagrange_strain_operator = GreenLagrangeStrainOperator(element_length=self.L)
        self.stress_resultant_operator = StressResultantOperator()
        self.geometric_stiffness_operator = GeometricStiffnessOperator(element_length=self.L)
        self._K_0: np.ndarray | None = None

    def _get_K_0(self) -> np.ndarray:
        """Linear material stiffness (cached); 12-DOF path only."""
        if self._n_dof != 12:
            raise NotImplementedError("_get_K_0 is defined for the 12-DOF EB path only.")
        if self._K_0 is None:
            self._K_0 = np.asarray(super().element_stiffness_matrix().K_e, dtype=np.float64)
        return self._K_0

    def _membrane(self, U12: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        """Mean axial strain over the element, its gradient (12,) and its second derivative (12, 12).

        The mean, because a linear ``u`` cannot follow the square of a Hermite slope from point to
        point: pointwise, a bent element carries an axial force that is not there (membrane locking).
        The square is a quartic, so three points give its mean exactly whatever the element's order.
        """
        gl = self.green_lagrange_strain_operator
        strain, grad, hess = 0.0, np.zeros(12), np.zeros((12, 12))
        for xi_g, w_g in zip(*np.polynomial.legendre.leggauss(3)):
            _N, dN_dξ, d2N_dξ2 = self.shape_function_operator.natural_coordinate_form(np.array([xi_g]))
            dN_dx, d2N_dx2 = dN_dξ[0] * (2.0 / self.L), d2N_dξ2[0] * (4.0 / self.L ** 2)
            strain += 0.5 * w_g * float(gl.strain_linear_part(dN_dx, d2N_dx2, U12)[0]
                                        + gl.strain_nonlinear_part(dN_dx, d2N_dx2, U12)[0])
            grad += 0.5 * w_g * (gl.linearized_strain_displacement(dN_dx, d2N_dx2)[0]
                                 + gl.nonlinear_strain_displacement_gradient(dN_dx, d2N_dx2, U12)[0])
            rows = np.vstack([gl.linearized_strain_displacement(dN_dx, d2N_dx2)[0], gl.slope_rows(dN_dx)])
            hess += 0.5 * w_g * rows.T @ rows
        return strain, grad, hess

    def _gauss_states(self, U_e: np.ndarray):
        """At each Gauss point: strain, its gradient, ``D``, and the integration weight; and the
        second derivative of the axial strain, the only nonlinear one. 12 or 14 DOFs (warping)."""
        n = 12 if self._n_dof == 12 else _NL_W_DOF
        U_e = np.asarray(U_e, dtype=np.float64).reshape(n)
        gl = self.green_lagrange_strain_operator
        strain, grad, hess = self._membrane(U_e[:12])
        states = []
        for xi_g, w_g in zip(*self.integration_points):
            _N, dN_dξ, d2N_dξ2 = self.shape_function_operator.natural_coordinate_form(np.array([xi_g]))
            if n == 12:
                D = self.material_stiffness_operator.assembly_form()
                E_0 = self._E_0_voigt
                B = gl.linearized_strain_displacement(dN_dξ[0] * (2.0 / self.L), d2N_dξ2[0] * (4.0 / self.L ** 2))
            else:
                assert self.warping_material_stiffness_operator is not None
                assert self.warping_strain_displacement_operator is not None
                D = self.warping_material_stiffness_operator.assembly_form()
                E_0 = np.append(self._E_0_voigt, 0.0)
                B = self.warping_strain_displacement_operator.physical_coordinate_form(dN_dξ, d2N_dξ2)[0].copy()
            E = B @ U_e                      # everything but the axial strain is linear
            E[0] = strain
            B[0] = 0.0
            B[0, :12] = grad
            states.append((E, D @ (E - E_0), B, D, w_g * self.jacobian_determinant))
        return states, hess

    def tangent_stiffness_matrix(self, U_e: np.ndarray) -> np.ndarray:
        """``K_T = sum_g (B.T @ D @ B + N d2E/dU2) w_g detJ``: the exact derivative of ``internal_force_vector``."""
        states, hess = self._gauss_states(U_e)
        K_T = np.zeros((states[0][2].shape[1],) * 2, dtype=np.float64)
        for _E, S, B, D, wt in states:
            K_T += B.T @ D @ B * wt
            K_T[:12, :12] += S[0] * wt * hess
        return K_T

    def internal_force_vector(self, U_e: np.ndarray) -> np.ndarray:
        """``F_int = sum_g B.T @ S w_g detJ`` with ``S = D @ (E - E_0)``."""
        states, _hess = self._gauss_states(U_e)
        F_int = np.zeros(states[0][2].shape[1], dtype=np.float64)
        for _E, S, B, _D, wt in states:
            F_int += B.T @ S * wt
        return F_int

    def strain_at_gauss_points(self, U_e: np.ndarray) -> List[np.ndarray]:
        """The strain ``internal_force_vector`` uses at each Gauss station (first 6 components)."""
        return [E[:6].copy() for E, _S, _B, _D, _wt in self._gauss_states(U_e)[0]]

    def gauss_point_states(self, U_e: np.ndarray, gauss_data: List[Any]) -> List[Tuple[np.ndarray, np.ndarray, float]]:
        """``(strain, section forces, energy per length)`` at the cached Gauss points for the state ``U_e``:
        the linear strains, with the element's mean Green–Lagrange axial strain (``_membrane``), as its
        internal force has them (PP-007)."""
        n = 12 if self._n_dof == 12 else _NL_W_DOF
        U = np.asarray(U_e, dtype=np.float64).reshape(n)
        axial = self._membrane(U[:12])[0]
        strains = []
        for gp in gauss_data:
            E = gp.B_matrix @ U
            E[0] = axial
            strains.append(E)
        return states_from_strains(self, gauss_data, strains)
