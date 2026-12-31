# Native GESDB Gauss assembly for F_int and K_T (engineering stretch + linear TS rows).

from __future__ import annotations

import numpy as np

from onedfem.pre_processing.element_library.nonlinear.large_rotations.geometrically_exact_shear_deformable_beam.utilities.gesdb_kinematics import (
    native_engineering_strain_and_B_eng_timoshenko_12,
)


def _rules(elem):
    """``(xi, w, D_part)``: the transverse shear on the reduced shear rule, the rest on the full one, as the
    other Timoshenko elements (EL-007: the full rule locks)."""
    D = elem.material_stiffness_operator.assembly_form()
    return elem._material_rules(D)


def native_internal_force(elem, U_e: np.ndarray) -> np.ndarray:
    """``B_engᵀ S`` Gauss sum on the 12-DOF native kernel."""
    detJ = elem.jacobian_determinant
    F_int = np.zeros(12, dtype=np.float64)
    U_u = np.asarray(U_e, dtype=np.float64).ravel()
    for xi_r, w_r, D_part in _rules(elem):
        for xi_g, w_g in zip(xi_r, w_r):
            E, B_eng = native_engineering_strain_and_B_eng_timoshenko_12(elem, U_u, xi_g)
            S = D_part @ (E - elem._E_0_voigt)
            F_int += (B_eng.T @ S) * w_g * detJ
    return F_int


def native_tangent_stiffness(elem, U_e: np.ndarray) -> np.ndarray:
    """The exact derivative of ``native_internal_force`` (EL-007): ``B_engᵀ D B_eng`` plus the axial force
    times the derivative of the chord-stretch row. The other rows are linear in ``U``."""
    U_u = np.asarray(U_e, dtype=np.float64).ravel()[:12]
    detJ = elem.jacobian_determinant
    K = np.zeros((12, 12), dtype=np.float64)
    N = 0.0
    for xi_r, w_r, D_part in _rules(elem):
        for xi_g, w_g in zip(xi_r, w_r):
            E, B_eng = native_engineering_strain_and_B_eng_timoshenko_12(elem, U_u, xi_g)
            K += B_eng.T @ D_part @ B_eng * w_g * detJ
            N += float((D_part @ (E - elem._E_0_voigt))[0]) * w_g * detJ
    d = elem.node_coords[1] + U_u[6:9] - elem.node_coords[0] - U_u[0:3]
    Ld = float(np.linalg.norm(d))
    if Ld > 1e-16:
        t = d / Ld
        G = (np.eye(3) - np.outer(t, t)) / (Ld * float(elem.L))
        for a, sa in ((0, -1.0), (6, 1.0)):
            for b, sb in ((0, -1.0), (6, 1.0)):
                K[a:a + 3, b:b + 3] += N * sa * sb * G
    return K
