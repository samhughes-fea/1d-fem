"""The total Lagrangian Timoshenko beam's shear strains against F^T F of its displacement field (EL-006)."""

from __future__ import annotations

import numpy as np
import pytest

from onedfem.pre_processing.element_library.nonlinear.timoshenko import NonlinearTimoshenkoBeamElement3D


@pytest.fixture
def element(tmp_path):
    for sub in ("element_stiffness_matrices", "element_force_vectors"):
        (tmp_path / sub).mkdir()
    orders = {"axial": 3, "bending_y": 3, "bending_z": 3, "shear_y": 2, "shear_z": 2, "torsion": 3, "load": 2}
    return NonlinearTimoshenkoBeamElement3D(
        element_id=0,
        element_dictionary={"ids": np.array([0]), "connectivity": np.array([[0, 1]]),
                            "types": np.array(["NonlinearTimoshenkoBeamElement3D"]),
                            "integration_orders": {k: np.array([v]) for k, v in orders.items()}},
        grid_dictionary={"ids": np.array([0, 1]), "coordinates": np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])},
        material_dictionary={"E": np.array([1e7]), "G": np.array([5e6]), "nu": np.array([0.0]), "rho": np.array([1.0])},
        section_dictionary={"A": np.array([0.01]), "I_x": np.array([2e-5]), "I_y": np.array([1e-5]), "I_z": np.array([1e-5]),
                            "J_t": np.array([1.4e-5]), "kappa": np.array([5 / 6]), "alpha": np.array([0.0])},
        point_load_array=np.empty((0, 9)), distributed_load_array=np.empty((0, 9)), job_results_dir=str(tmp_path))


def _green_lagrange_shears(U: np.ndarray, x: float) -> np.ndarray:
    """``2 E_xy, 2 E_xz`` on the axis of the field ``u(x) + theta(x) x r``, linear in ``x``, L = 1."""
    du, theta = U[6:9] - U[:3], (1 - x) * U[3:6] + x * U[9:12]
    out = []
    for r in np.eye(3)[1:]:                       # the columns of F: e_x + u', r + theta x r
        d = np.cross(theta, r)
        out.append(du @ r + d @ (np.eye(3)[0] + du))
    return np.array(out)


def test_shear_strains_are_those_of_the_displacement_field(element):
    """Every nonlinear term of both shears, for any nodal displacements (equations; to round-off)."""
    rng = np.random.default_rng(6)
    for _ in range(5):
        U = 0.2 * rng.standard_normal(12)
        for xi in (-0.6, 0.0, 0.6):
            E = np.asarray(element._gp_tl_kinematics(U, xi)[4]).ravel()
            np.testing.assert_allclose(E[3:5], _green_lagrange_shears(U, 0.5 * (1 + xi)), rtol=1e-12, atol=1e-14)


def test_a_square_section_bends_alike_in_both_planes(element):
    """Turned a quarter turn about its axis, the element's forces turn with it (numerics; to
    round-off). The old sign gave the x-z plane another shear than the x-y plane."""
    Q = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]])          # y -> z, z -> -y
    T = np.kron(np.eye(4), Q)
    U = 0.2 * np.random.default_rng(7).standard_normal(12)
    f = np.asarray(element.internal_force_vector(U)).ravel()
    np.testing.assert_allclose(np.asarray(element.internal_force_vector(T @ U)).ravel(), T @ f,
                               rtol=1e-9, atol=1e-9 * np.abs(f).max())
