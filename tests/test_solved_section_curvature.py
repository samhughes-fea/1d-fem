"""2D sections solved again on a curved, twisted element (precurvature.txt ``[winkler]`` 2).

``element_solved_section`` asks the provider for the section on the curved beam
(``SolidSectionAnalysis(initial_curvature=)``, contract 3.3). For slow rates it agrees with the
station modifiers it replaces (``element_pretwist`` and the Winkler correction), which checks
the map of the rates from the element axes to B; for fast ones it differs where the modifiers
truncate.
"""

import numpy as np
import pytest

from onedfem.pre_processing.element_library.section_curvature import with_curvature
from onedfem.pre_processing.parsing.precurvature_parser import parse_precurvature
from onedfem.sections import element_pretwist, element_solved_section, section_import, to_element_section

SectionMesh = section_import("solid.mesh", "SectionMesh")
SolidMaterial = section_import("solid.material", "SolidMaterial")
SolidSectionAnalysis = section_import("solid.section_analysis", "SolidSectionAnalysis")
SectionAnalysis = section_import("section_analysis", "SectionAnalysis")


def _material():
    return SolidMaterial.isotropic(70e9, 0.3, 2700.0)


@pytest.fixture(scope="module")
def section():
    # an off-centre rectangle, so every coupling of the curvature shows
    mesh = SectionMesh.rectangle(0.06, 0.02, 12, 4, _material(), centre=(0.01, -0.004))
    solid = SolidSectionAnalysis(mesh)
    return solid, to_element_section(SectionAnalysis.from_solid(solid, 3))


def _first_order_gap(solid, base, rates):
    """How far the solved section's change from the straight one is from the modifiers', relative
    to the modifiers' change (classical stiffness)."""
    k, ky, kz = rates
    solved = element_solved_section(solid, k, ky, kz, section_id=3)
    modified = with_curvature(element_pretwist(base, k), ky, kz)
    assert solved.frame == base.frame and solved.source == "solid" and solved.section_id == 3
    K0 = base.classical_stiffness
    d, dm = solved.classical_stiffness - K0, modified.classical_stiffness - K0
    return np.abs(d - dm).max() / np.abs(dm).max()


@pytest.mark.parametrize("rates", [(0.0, 1e-3, 0.0), (0.0, 0.0, -1e-3), (0.0, 1e-3, 1e-3)])
def test_slow_curvature_agrees_with_winkler_to_first_order(section, rates):
    # a sign error in the map of the rates to B would make the gap about 2; the 1-2 % left is
    # the in-plane stress of the curved section, which Winkler leaves out
    assert _first_order_gap(*section, rates) < 0.03


def test_slow_pretwist_of_a_thin_strip_agrees_with_the_modifier():
    mesh = SectionMesh.rectangle(0.1, 0.001, 80, 1, _material())
    solid = SolidSectionAnalysis(mesh)
    base = to_element_section(SectionAnalysis.from_solid(solid, 3))
    # Rosen's coupling holds for a thin strip; a thick section's warping lowers it, which only
    # the solved section has
    assert _first_order_gap(solid, base, (1e-3, 0.0, 0.0)) < 0.01


def test_sections_are_shared_and_tagged(section):
    solid, _ = section
    a = element_solved_section(solid, 0.1, 0.0, 0.0, section_id=3)
    assert element_solved_section(solid, 0.1, 0.0, 0.0, section_id=3) is a
    assert a.initial_curvature == pytest.approx((0.0, 0.0, -0.1))


def test_precurvature_winkler_column_takes_2(tmp_path):
    p = tmp_path / "precurvature.txt"
    p.write_text("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0] [winkler]\n1 0.1 0 0 2\n2 0 0.2 0 0\n3 0 0 0.1\n")
    k, mode = parse_precurvature(str(p), np.array([1, 2, 3]), with_winkler=True)
    assert mode.tolist() == [2, 0, 1]
    p.write_text("[Precurvature]\n1 0.1 0 0 3\n")
    with pytest.raises(ValueError, match="0, 1 or 2"):
        parse_precurvature(str(p), np.array([1]), with_winkler=True)


# ------------------------------------------------------------------ jobs
def _tip(tmp_path, name, mode, two_d=True, layup=False):
    import csv
    import logging
    import os
    import sys

    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "_shared"))
    import thin_walled_jobs as common
    from onedfem.workflow_orchestrator.run_job import process_job

    mat = common.Material(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1550.0)
    b, h = 0.2, 0.1
    sec = common.SectionSpec({1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)},
                             [(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 1), (4, 4, 1, 2)], {1: mat},
                             {1: [(1, a, 0.5e-3) for a in (45.0, -45.0, 0.0, 0.0, 0.0, 0.0, -45.0, 45.0)],
                              2: [(1, a, 0.5e-3) for a in (45.0, -45.0, -45.0, 45.0)]})
    n_el = 2
    spec = common.CantileverSpec(2.0, n_el, "LinearTimoshenkoBeamElement3D", sec, [0.0, 3e3, 20e3, 5e3, 0.0, 0.0])
    job = str(tmp_path / "jobs" / name)
    common.write_job(job, spec)
    common.write_supports(job, spec)
    if two_d:
        with open(os.path.join(job, "section_geometry.txt"), "a", encoding="utf-8") as f:
            f.write("\n[Section_Mesh_2D]\n[section_id] [elements_along] [rows_per_ply]\n1 4 1\n")
    with open(os.path.join(job, "precurvature.txt"), "w", encoding="utf-8") as f:
        f.write("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0] [winkler]\n")
        f.writelines(f"{e} 0.3 0.0 0.25 {mode}\n" for e in range(n_el))
    if layup:
        from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

        from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file

        with open(os.path.join(job, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
            f.write(format_layup_sensitivity_file([LayupParameter(1, 2, "angle")], [Response("compliance")]))
    res = common.results_dir(str(tmp_path / "results" / name))
    if layup:
        logging.disable(logging.CRITICAL)
        try:
            process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
        finally:
            logging.disable(logging.NOTSET)
        with open(os.path.join(res, "logs", "traceback.log"), encoding="utf-8") as f:
            return f.read()
    logging.disable(logging.WARNING)
    try:
        process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.disable(logging.NOTSET)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(n_el + 1, -1)[-1, :6]


def test_a_curved_job_solves_its_2d_section_again_with_winkler_2(tmp_path):
    modifiers, solved = _tip(tmp_path, "m1", 1), _tip(tmp_path, "m2", 2)
    # the box's 4 mm walls are thin for its curvature (k b^2 / t = 2.5): free to bow, the solved
    # section is much softer in bending than the Winkler section (the curved-flange effect,
    # ASM R12), so the tip deflects further
    assert abs(solved[2]) > 1.2 * abs(modifiers[2])


def test_winkler_2_leaves_a_thin_walled_section_on_the_modifiers(tmp_path):
    np.testing.assert_array_equal(_tip(tmp_path, "t1", 1, two_d=False), _tip(tmp_path, "t2", 2, two_d=False))


def test_layup_sensitivities_refuse_winkler_2(tmp_path):
    assert "[winkler] 2" in _tip(tmp_path, "l2", 2, layup=True)
