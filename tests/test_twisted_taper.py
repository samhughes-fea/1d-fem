"""Bug SC-005: a 2D section solved again on a twisted beam (``[winkler] 2``) already turns with the
twist, so a ``[Section_Taper_2D]`` taper made from cuts in fixed axes must lose its rigid turning
before it is added (D10 SC-005). Equations checks on a made-up isotropic steel box 0.4 x 0.2 m."""

from __future__ import annotations

import copy
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "examples", "_shared"))

import thin_walled_jobs as common  # noqa: E402

from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, solid_section_taper  # noqa: E402
from anisotropic_section_model.thin_walled.taper import SectionTaper  # noqa: E402
from onedfem.sections import element_solved_section, to_element_section  # noqa: E402

STEEL = common.Material(210e9, 210e9, 80.77e9, 0.3, 80.77e9, 80.77e9, 7850.0)
RATE = 0.2     # pretwist rate, rad/m


def _box(scale=1.0):
    b, h = 0.2 * scale, 0.1 * scale
    spec = common.SectionSpec({1: (-b, -h), 2: (b, -h), 3: (b, h), 4: (-b, h)},
                              [(1, 1, 2, 1), (2, 2, 3, 1), (3, 3, 4, 1), (4, 4, 1, 1)], {1: STEEL},
                              {1: [(1, 0.0, 2.5e-3)] * 4})
    an = common.build_analysis(spec)
    return SectionMesh.from_thin_walled(an.section, an.laminates, elements_along=8, junctions="tie")


def _turned(mesh, angle):
    c, s = np.cos(angle), np.sin(angle)
    out = copy.deepcopy(mesh)
    out.nodes = np.asarray(mesh.nodes, dtype=np.float64) @ np.array([[c, s], [-s, c]])
    return out


def _K(section):
    return np.asarray(section.stiffness)


def test_cuts_of_a_twisted_prism_add_no_taper_to_the_twisted_solve():
    """Cuts of a prismatic box 1 mm apart in fixed axes differ only by the turn ``RATE * d``. The
    section solved on the twisted beam already has that turn, so the taper adds nothing: the same
    stiffness to 1e-12 of its largest entry. Before the fix it added shear-bending couplings of 3.6
    and 10 % of sqrt(EI GA) and 0.13 and 1.0 % to the shear stiffnesses."""
    mesh, d = _box(), 1e-3
    solid = SolidSectionAnalysis(mesh)
    taper = solid_section_taper(_turned(mesh, -0.5 * RATE * d), _turned(mesh, 0.5 * RATE * d), d)
    plain = _K(element_solved_section(solid, RATE, 0.0, 0.0, section_id=1))
    tapered = _K(element_solved_section(solid, RATE, 0.0, 0.0, taper=taper, section_id=2))
    np.testing.assert_allclose(tapered, plain, rtol=0.0, atol=1e-12 * np.abs(plain).max())


def test_a_tapering_twisted_box_keeps_only_its_taper():
    """Cuts 1 m apart that grow by 1 % and turn by ``RATE``: the result is the twisted solve with the
    taper of the same cuts not turned, to 1e-12 of the largest entry."""
    solid = SolidSectionAnalysis(_box())
    small, large = _box(0.995), _box(1.005)
    fixed_axes = solid_section_taper(_turned(small, -0.5 * RATE), _turned(large, 0.5 * RATE), 1.0)
    turning = solid_section_taper(small, large, 1.0)
    got = _K(element_solved_section(solid, RATE, 0.0, 0.0, taper=fixed_axes, section_id=3))
    want = _K(to_element_section(SectionAnalysis.from_solid(
        SolidSectionAnalysis(solid.mesh, initial_curvature=(0.0, 0.0, -RATE)), 4).with_taper(turning)))
    np.testing.assert_allclose(got, want, rtol=0.0, atol=1e-12 * np.abs(want).max())


def test_a_taper_without_meshes_is_refused_on_a_twisted_beam():
    solid = SolidSectionAnalysis(_box())
    bare = SectionTaper(np.full((3, 2), 1e5), np.zeros((2, 2)))
    with pytest.raises(ValueError, match="SC-005"):
        element_solved_section(solid, RATE, 0.0, 0.0, taper=bare, section_id=5)
    element_solved_section(solid, 0.0, 0.01, 0.0, taper=bare, section_id=6)      # no twist: kept as given
