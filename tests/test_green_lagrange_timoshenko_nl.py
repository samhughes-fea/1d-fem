"""Tests for Timoshenko Green–Lagrange nonlinear strain operator (TL)."""

import sys
from pathlib import Path

import numpy as np
import pytest

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))


@pytest.fixture
def L() -> float:
    return 1.0


def test_axial_strain_takes_the_whole_slope_of_each_interpolation(L: float) -> None:
    """Linear shapes take the slope from the displacements, Hermite ones from the nodal rotations too (EL-016)."""
    from onedfem.pre_processing.element_library.nonlinear.euler_bernoulli.total_lagrangian.utilities.green_lagrange_strain import (
        GreenLagrangeStrainOperator as EBOperator,
    )
    from onedfem.pre_processing.element_library.nonlinear.timoshenko.total_lagrangian.utilities.green_lagrange_strain import (
        GreenLagrangeStrainOperator as TimoOperator,
    )

    rng = np.random.default_rng(42)
    dN_dx = rng.standard_normal((12, 6))
    d2N_dx2 = rng.standard_normal((12, 6))
    u_e = rng.standard_normal(12)

    eb = EBOperator(element_length=L, include_shear=False)
    timo = TimoOperator(element_length=L, include_shear=False)

    e_eb = eb.strain_nonlinear_part(dN_dx, d2N_dx2, u_e)
    e_timo = timo.strain_nonlinear_part(dN_dx, d2N_dx2, u_e, N=None)

    slope = {c: sum(dN_dx[i, i % 6] * u_e[i] for i in dofs) for c, dofs in
             {"u": (0, 6), "v": (1, 7), "w": (2, 8), "v_rot": (5, 11), "w_rot": (4, 10)}.items()}
    timo_axial = 0.5 * (slope["u"] ** 2 + slope["v"] ** 2 + slope["w"] ** 2)
    eb_axial = 0.5 * (slope["u"] ** 2 + (slope["v"] + slope["v_rot"]) ** 2 + (slope["w"] + slope["w_rot"]) ** 2)
    np.testing.assert_allclose(e_timo[0], timo_axial, rtol=1e-14)
    np.testing.assert_allclose(e_eb[0], eb_axial, rtol=1e-14)
    np.testing.assert_array_equal(e_eb[1:], 0.0)


def test_shear_nl_algebra_and_B_nl_fd(L: float) -> None:
    """Centroid shear NL matches closed form; B_nl columns ~ finite difference of E_nl."""
    from onedfem.pre_processing.element_library.nonlinear.timoshenko.total_lagrangian.utilities.green_lagrange_strain import (
        GreenLagrangeStrainOperator,
    )

    op = GreenLagrangeStrainOperator(element_length=L, include_shear=True)
    dN_dx = np.zeros((12, 6), dtype=np.float64)
    dN_dx[0, 0] = 2.0
    dN_dx[6, 0] = 0.5
    dN_dx[1, 1] = -1.0
    dN_dx[7, 1] = 1.0
    dN_dx[2, 2] = 0.25
    dN_dx[8, 2] = 0.75

    d2N_dx2 = np.zeros((12, 6), dtype=np.float64)
    N = np.zeros((12, 6), dtype=np.float64)
    N[3, 3] = 1.0
    N[9, 3] = 0.0
    N[4, 4] = 0.5
    N[10, 4] = 0.5
    N[5, 5] = 1.0
    N[11, 5] = 0.0

    u_e = np.zeros(12, dtype=np.float64)
    u_e[0] = 1.0
    u_e[3] = 0.1
    u_e[4] = 0.2
    u_e[5] = 0.3
    u_e[10] = 0.2

    du_dx = dN_dx[0, 0] * u_e[0] + dN_dx[6, 0] * u_e[6]
    dv_dx = dN_dx[1, 1] * u_e[1] + dN_dx[7, 1] * u_e[7]
    dw_dx = dN_dx[2, 2] * u_e[2] + dN_dx[8, 2] * u_e[8]
    theta_x = N[3, 3] * u_e[3] + N[9, 3] * u_e[9]
    theta_y = N[4, 4] * u_e[4] + N[10, 4] * u_e[10]
    theta_z = N[5, 5] * u_e[5] + N[11, 5] * u_e[11]

    expected_xy = -theta_z * du_dx + theta_x * dw_dx
    expected_xz = -theta_y * du_dx - theta_x * dv_dx   # theta_y is minus the nodal rotation (EL-006)

    e_nl = op.strain_nonlinear_part(dN_dx, d2N_dx2, u_e, N)
    assert e_nl[3] == pytest.approx(expected_xy)
    assert e_nl[4] == pytest.approx(expected_xz)

    B_nl = op.nonlinear_strain_displacement_gradient(dN_dx, d2N_dx2, u_e, N)
    h = 1e-8
    for j in range(12):
        up = u_e.copy()
        up[j] += h
        e_p = op.strain_nonlinear_part(dN_dx, d2N_dx2, up, N)
        col_fd = (e_p - e_nl) / h
        np.testing.assert_allclose(B_nl[:, j], col_fd, rtol=5e-5, atol=5e-5)


def test_include_shear_false_skips_shear_nl_even_with_N(L: float) -> None:
    from onedfem.pre_processing.element_library.nonlinear.timoshenko.total_lagrangian.utilities.green_lagrange_strain import (
        GreenLagrangeStrainOperator,
    )

    op = GreenLagrangeStrainOperator(element_length=L, include_shear=False)
    dN_dx = np.random.default_rng(0).standard_normal((12, 6))
    d2N_dx2 = np.random.default_rng(1).standard_normal((12, 6))
    u_e = np.random.default_rng(2).standard_normal(12)
    N = np.ones((12, 6)) * 0.1

    e_nl = op.strain_nonlinear_part(dN_dx, d2N_dx2, u_e, N)
    assert e_nl[3] == 0.0
    assert e_nl[4] == 0.0
