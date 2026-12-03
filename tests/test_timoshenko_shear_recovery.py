"""Shear strain recovered at the Gauss points is the one the reduced shear rule integrates.

The two-node Timoshenko and Benscoter elements integrate their shear rows on the reduced rule,
so the stiffness sees the centre value of the linear shear strain. The cached ``B`` that the
strain, stress and section-force recovery uses carries the same projection; with the raw ``B``
a tip-loaded cantilever showed shear forces of -18 800 and +17 800 N at the outer Gauss points
for a true -500 N.
"""

import numpy as np
from onedfem.pre_processing.element_library.element_factory import ElementFactory
from onedfem.pre_processing.element_library.linear.beam.fosdt.timoshenko.linear_timoshenko_3D import (
    reduced_rows_projection,
)


def _element(type_name, tmp_path):
    for sub in ("element_stiffness_matrices", "element_force_vectors", "logs"):
        (tmp_path / sub).mkdir(exist_ok=True)
    grid = {"ids": np.array([0, 1]), "coordinates": np.array([[0.0, 0.0, 0.0], [0.25, 0.0, 0.0]])}
    orders = {key: np.array([3]) for key in ("axial", "bending_y", "bending_z", "torsion")}
    orders.update(shear_y=np.array([0]), shear_z=np.array([0]), load=np.array([2]))
    element = {"ids": np.array([0]), "connectivity": np.array([[0, 1]]), "types": np.array([type_name]),
               "integration_orders": orders}
    material = {"E": np.array([2.1e11]), "G": np.array([8.1e10]), "nu": np.array([0.3]), "rho": np.array([7850.0])}
    section = {"A": np.array([1e-3]), "I_x": np.array([2e-6]), "I_y": np.array([1e-6]),
               "I_z": np.array([1e-6]), "J_t": np.array([1e-7]), "kappa": np.array([5 / 6]),
               "alpha": np.array([0.0]), "y_sc": np.array([0.0]), "z_sc": np.array([0.0]),
               "Gamma": np.array([1e-9])}
    klass = ElementFactory.element_class(type_name)
    return klass(element_id=0, element_dictionary=element, grid_dictionary=grid,
                 material_dictionary=material, section_dictionary=section,
                 point_load_array=np.empty((0, 9)), distributed_load_array=np.empty((0, 9)),
                 job_results_dir=str(tmp_path))


def test_projection_of_a_linear_row():
    B_at = lambda x: np.array([[1.0 + 2.0 * x, 3.0], [x * x, -x]])   # noqa: E731
    np.testing.assert_allclose(reduced_rows_projection(B_at, 0.7, [0], 1, 3), [[1.0, 3.0], [0.49, -0.7]])
    np.testing.assert_allclose(reduced_rows_projection(B_at, 0.7, [0], 2, 3), B_at(0.7))
    # a quadratic row onto degree 1 keeps its linear part and its mean
    np.testing.assert_allclose(reduced_rows_projection(B_at, 0.7, [1], 2, 3)[1, 0], 1.0 / 3.0)


def test_cached_shear_rows_are_the_centre_value(tmp_path):
    elem = _element("LinearTimoshenkoBeamElement3D", tmp_path)
    obj = elem.element_stiffness_matrix()
    Bs = [np.asarray(gp.B_matrix) for gp in obj.gauss_data]
    assert len(Bs) >= 2
    for B in Bs[1:]:
        np.testing.assert_allclose(B[[3, 4]], Bs[0][[3, 4]], atol=1e-12)


def test_timoshenko_stiffness_is_the_energy_of_the_cached_strains(tmp_path):
    """For an uncoupled section, K = sum w B_c^T D B_c detJ over the cached points."""
    elem = _element("LinearTimoshenkoBeamElement3D", tmp_path)
    obj = elem.element_stiffness_matrix()
    K = sum(gp.weight * gp.jacobian * np.asarray(gp.B_matrix).T @ np.asarray(gp.D_matrix) @ np.asarray(gp.B_matrix)
            for gp in obj.gauss_data)
    np.testing.assert_allclose(K, obj.K_e, rtol=1e-10, atol=1e-6 * np.abs(obj.K_e).max())
