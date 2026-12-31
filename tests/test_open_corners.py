"""Bug SC-004: the pinned section model's 2D mesher leaves a corner almost open where two walls with
the same ply thicknesses meet with their laminates at different offsets. 1d-fem refuses such a
``[Section_Mesh_2D]`` section (D10 SC-004)."""

from __future__ import annotations

import os
import sys
import warnings

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "examples", "_shared"))

import thin_walled_jobs as common  # noqa: E402

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import WallLaminate  # noqa: E402
from onedfem.pre_processing.open_corners import open_corners  # noqa: E402
from onedfem.pre_processing.section_job import solid_analyses_from_geometry  # noqa: E402

CFJ = common.Material(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1550.0)
QUASI = (45.0, -45.0, -45.0, 45.0)


def _box(side_walls=QUASI, offset=0.3e-3):
    """A 0.3 x 0.2 m box of 1 mm plies: laminate 1 on top and bottom, 2 on the side walls, offset."""
    return common.SectionSpec({1: (0.0, 0.0), 2: (0.3, 0.0), 3: (0.3, 0.2), 4: (0.0, 0.2)},
                              [(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 1), (4, 4, 1, 2)], {1: CFJ},
                              {1: [(1, a, 1e-3) for a in QUASI], 2: [(1, a, 1e-3) for a in side_walls]},
                              n_sub=4, offsets={2: offset} if offset else {})


def _laminates(spec):
    an = common.build_analysis(spec)
    lams = dict(an.laminates)
    for lid, e in spec.offsets.items():
        lams[lid] = WallLaminate(lams[lid].laminate.plies, offset=e)
    return an, lams


@pytest.mark.parametrize("offset", [0.3e-3, 1e-3, 2e-3], ids=["part of a ply", "one ply", "two plies"])
def test_corners_of_walls_at_different_offsets_are_found(offset):
    """Whole-ply differences too: their torsional stiffness looks right (GJ within 1 %), but the
    section model's own report has their twist under pressure several times wrong."""
    an, lams = _laminates(_box(offset=offset))
    assert open_corners(an.section, lams) == [(1, 4, 1), (2, 1, 2), (3, 2, 3), (4, 3, 4)]


@pytest.mark.parametrize("spec", [_box(offset=0.0), _box(side_walls=(45.0, -45.0, 45.0))],
                         ids=["no offset", "other ply thicknesses"])
def test_equal_offsets_or_other_ply_thicknesses_pass(spec):
    an, lams = _laminates(spec)
    assert open_corners(an.section, lams) == []


def test_a_section_mesh_2d_job_with_an_open_corner_is_refused(tmp_path):
    spec = common.CantileverSpec(1.0, 2, "LinearTimoshenkoBeamElement3D", _box(), [0, 0, 0, 100.0, 0, 0])
    job = str(tmp_path / "job")
    common.write_job(job, spec)
    geometry = os.path.join(job, "section_geometry.txt")
    with open(geometry, "a", encoding="utf-8") as f:
        f.write("\n[Section_Mesh_2D]\n[section_id] [elements_along] [rows_per_ply]\n1 4 1\n")
    with pytest.raises(ValueError, match=r"section 1: at point 1 \(walls 4 and 1\).*SC-004"):
        solid_analyses_from_geometry(os.path.join(job, "laminate.txt"), geometry)


def test_the_section_model_meshes_the_open_corner_without_a_word():
    """The fault itself: the box's walls make one closed cell, but its 2D mesh falls apart into
    the four walls, with no warning. Its GJ is then not a number at all but round-off: 0.035 of the
    thin-walled section's on one processor, 0.208 on another (SC-012), so the test counts the
    mesh's parts instead. When a section model that refuses (its PR 623) or fixes these corners is
    pinned, this fails: remove the error, its tests and D10 SC-004's open status then."""
    an, lams = _laminates(_box())
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        mesh = SectionMesh.from_thin_walled(an.section, lams, elements_along=8)
        SolidSectionAnalysis(mesh)
    assert mesh.n_parts() == 4


def test_the_box_without_offsets_meshes_in_one_part():
    """The count above means something: the same box with no offset is one part."""
    an, lams = _laminates(_box(offset=0.0))
    assert SectionMesh.from_thin_walled(an.section, lams, elements_along=8).n_parts() == 1
