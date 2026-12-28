"""``precurvature.txt`` is geometry: only element types with ``supports_element_frame`` take it.

Decision 0001 (docs/decisions/0001-precurvature-on-frame-types-only.md): a nonzero row on
any other type is refused when the element is built; an all-zero row is accepted.
"""

import numpy as np
import pytest

from onedfem.pre_processing.element_library.element_factory import ElementFactory

NON_FRAME = sorted(set(ElementFactory.ELEMENT_CLASS_MAP) - set(ElementFactory.types_with("supports_element_frame")))
# Types built from the plain A/I section used here (a mode-basis beam needs a provider section, a
# section-field beam a section span).
NON_FRAME_PLAIN = [t for t in NON_FRAME if not any(ElementFactory.capability(t, c, False)
                                                   for c in ("needs_mode_basis", "needs_section_span"))]


def _dicts(type_name, k):
    grid = {"ids": np.array([0, 1]), "coordinates": np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])}
    orders = {key: np.array([3]) for key in ("axial", "bending_y", "bending_z", "shear_y", "shear_z", "torsion")}
    orders["load"] = np.array([2])
    element = {
        "ids": np.array([0]),
        "connectivity": np.array([[0, 1]]),
        "types": np.array([type_name]),
        "integration_orders": orders,
        "precurvature_per_element": np.array([k], dtype=np.float64),
    }
    material = {"E": np.array([2.1e11]), "G": np.array([8.1e10]), "nu": np.array([0.3]), "rho": np.array([7850.0])}
    section = {"A": np.array([1e-3]), "I_x": np.array([2e-8]), "I_y": np.array([1e-8]),
               "I_z": np.array([1e-8]), "J_t": np.array([1e-9])}
    return grid, element, material, section


def _build(type_name, k, tmp_path):
    grid, element, material, section = _dicts(type_name, k)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "logs"):
        (tmp_path / sub).mkdir(exist_ok=True)
    klass = ElementFactory.element_class(type_name)
    return klass(element_id=0, element_dictionary=element, grid_dictionary=grid,
                 material_dictionary=material, section_dictionary=section,
                 point_load_array=np.empty((0, 9)), distributed_load_array=np.empty((0, 9)),
                 job_results_dir=str(tmp_path))


def test_the_split_is_the_expected_one():
    assert "LinearBarElement3D" in NON_FRAME and "NonlinearTimoshenkoBeamElement3D" in NON_FRAME
    assert "LinearTimoshenkoBeamElement3D" not in NON_FRAME
    assert "CorotationalTimoshenkoBeamElement3D" not in NON_FRAME


@pytest.mark.parametrize("type_name", NON_FRAME)
@pytest.mark.parametrize("k", [(0.05, 0.0, 0.0), (0.0, 0.1, 0.0), (0.0, 0.0, -0.1)])
def test_nonzero_precurvature_is_refused_on_non_frame_types(type_name, k, tmp_path):
    with pytest.raises(ValueError, match="supports_element_frame"):
        _build(type_name, k, tmp_path)


@pytest.mark.parametrize("type_name", NON_FRAME_PLAIN)
def test_zero_precurvature_is_accepted_on_non_frame_types(type_name, tmp_path):
    element = _build(type_name, (0.0, 0.0, 0.0), tmp_path)
    assert not np.any(element._E_0_voigt)


def test_frame_type_takes_a_curvature(tmp_path):
    element = _build("LinearTimoshenkoBeamElement3D", (0.0, 0.1, 0.0), tmp_path)
    assert element._frame_arc is not None
