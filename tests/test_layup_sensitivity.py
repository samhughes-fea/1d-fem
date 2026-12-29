"""Sensitivities to ply angles and thicknesses: section derivatives and job adjoints."""

from __future__ import annotations

import csv
import dataclasses
import logging
import os
import shutil
import sys
import tempfile

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "examples", "_shared"))

import thin_walled_jobs as common  # noqa: E402

from onedfem.pre_processing.parsing.layup_sensitivity_parser import (  # noqa: E402
    Response,
    format_layup_sensitivity_file,
    parse_layup_sensitivity_file,
)
from onedfem.sections import from_provider  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import (  # noqa: E402
    LayupParameter,
    section_derivative,
)
from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis  # noqa: E402
from _lcm_plies import ply_material, ply  # noqa: E402

CF = ply_material(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1550.0)
GF = ply_material(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
B, H = 0.6, 0.3
BOX = MidlineGeometry({1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
                        [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 2)])
LAYUP = {1: [(CF, 45, 5e-4), (CF, -45, 5e-4), (CF, 0, 5e-4), (CF, 20, 5e-4), (GF, 0, 8e-4), (CF, -45, 5e-4),
             (CF, 45, 5e-4)],
         2: [(GF, 45, 5e-4), (GF, -30, 5e-4), (GF, -45, 7e-4), (GF, 45, 5e-4)]}
_WORK = tempfile.mkdtemp()


def teardown_module(module):
    shutil.rmtree(_WORK, ignore_errors=True)


def _box(change=None, hoop="free"):
    lams = {}
    for lid, plies in LAYUP.items():
        pl = [list(p) for p in plies]
        if change is not None and change[0].laminate_id == lid:
            pl[change[0].ply][1 if change[0].kind == "angle" else 2] += change[1]
        lams[lid] = WallLaminate([ply(*p) for p in pl])
    return ThinWalledSectionAnalysis(BOX, lams, hoop=hoop)


PARAMS = [(LayupParameter(1, 3, "angle"), 1e-3), (LayupParameter(2, 1, "angle"), 1e-3),
          (LayupParameter(1, 4, "thickness"), 1e-8), (LayupParameter(2, 2, "thickness"), 1e-8)]


@pytest.mark.parametrize("hoop", ["deformable", "free", "restrained"])
@pytest.mark.parametrize("prm, h", PARAMS, ids=[p.label for p, _ in PARAMS])
def test_section_stiffness_derivative_matches_central_differences(prm, h, hoop):
    d = from_provider(section_derivative(_box(hoop=hoop), prm))      # the solver's beam axes
    fd = (_box((prm, h), hoop).stiffness - _box((prm, -h), hoop).stiffness) / (2 * h)
    assert np.abs(d.stiffness - fd).max() <= 1e-6 * np.abs(fd).max()


@pytest.mark.parametrize("prm", [LayupParameter(1, 4, "thickness"), LayupParameter(2, 0, "thickness"),
                                 LayupParameter(1, 3, "angle")], ids=lambda p: p.label)
def test_section_mass_derivative_matches_central_differences(prm):
    h = 1e-7
    d = section_derivative(_box(), prm)
    fd = (SectionAnalysis.from_thin_walled(_box((prm, h))).mass_matrix()
          - SectionAnalysis.from_thin_walled(_box((prm, -h))).mass_matrix()) / (2 * h)
    np.testing.assert_allclose(d.mass_matrix, fd, atol=1e-6 * np.abs(fd).max() + 1e-12)


def test_angle_change_leaves_mass_unchanged():
    d = section_derivative(_box(), LayupParameter(1, 3, "angle"))
    np.testing.assert_array_equal(d.mass_matrix, 0.0)


# A cap stacked on a skin, as blade_beam_job writes it: the wall on the skin mid-surface and the
# stack's offset half the cap thickness inward. The box's walls run clockwise, so e_n points out.
CAPPED_BOX = MidlineGeometry({1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
                             [MidlineWall(1, 1, 4, 2), MidlineWall(2, 4, 3, 1), MidlineWall(3, 3, 2, 2),
                              MidlineWall(4, 2, 1, 1)])
CAPPED_SKIN = [(GF, 45, 5e-4), (GF, -45, 5e-4), (GF, 0, 1e-3)]
CAPPED_LAYUP = {1: [(CF, 0, 1e-3)] * 6 + [(CF, 10, 1e-3)] * 2 + CAPPED_SKIN,
                2: [(GF, 45, 1e-3), (GF, -45, 1e-3), (GF, -45, 1e-3), (GF, 45, 1e-3)]}


def _capped_box(change=None, keep_mould_line=False):
    """The capped box; ``keep_mould_line`` moves laminate 1's offset with its thickness, as a
    blade re-built with the changed ply does (its outer face stays on the outer mould line)."""
    t_skin = sum(p[2] for p in CAPPED_SKIN)
    lams = {}
    for lid, plies in CAPPED_LAYUP.items():
        pl = [list(p) for p in plies]
        t0 = sum(p[2] for p in pl)
        if change is not None and change[0].laminate_id == lid:
            pl[change[0].ply][2] += change[1]
        t = sum(p[2] for p in pl) if keep_mould_line else t0
        lams[lid] = WallLaminate([ply(*p) for p in pl], offset=-0.5 * (t - t_skin) if lid == 1 else 0.0)
    return ThinWalledSectionAnalysis(CAPPED_BOX, lams)


@pytest.mark.parametrize("prm", [LayupParameter(1, 0, "thickness"), LayupParameter(1, 9, "thickness"),
                                 LayupParameter(2, 1, "thickness")], ids=lambda p: p.label)
def test_thickness_derivative_holds_the_laminate_offset(prm):
    """R21 "What a thickness holds": by default a ply thickness grows the stack about its mid-plane,
    with the wall line and ``[Laminate_Offset]`` held. On a capped skin that is 6 % (cap ply) to
    20 times (a skin ply) off a blade's flapwise EI that keeps its outer mould line; webs agree.
    ``fixed_surface="top"`` is the derivative at the outer mould line."""
    h = 1e-7
    d = from_provider(section_derivative(_capped_box(), prm)).stiffness
    held = (_capped_box((prm, h)).stiffness - _capped_box((prm, -h)).stiffness) / (2 * h)
    assert np.abs(d - held).max() <= 1e-6 * np.abs(held).max()
    oml = (_capped_box((prm, h), True).stiffness - _capped_box((prm, -h), True).stiffness) / (2 * h)
    gap = abs(d[1, 1] - oml[1, 1]) / abs(oml[1, 1])          # flapwise EI (kappa_y)
    if prm.laminate_id == 2:                                  # a web stays centred
        assert gap <= 1e-6
    else:
        assert gap >= 0.05
        top = from_provider(section_derivative(_capped_box(), dataclasses.replace(prm, fixed_surface="top"))).stiffness
        assert np.abs(top - oml).max() <= 1e-6 * np.abs(oml).max()


def _capped_job(name, change=None, two_d=False, element="LinearTimoshenkoBeamElement3D", held=True):
    """A cantilever job on the capped box, its cap's outer face held by ``laminate.txt``."""
    from onedfem.pre_processing import format_laminate_file

    an = _capped_box(change, keep_mould_line=True)
    pts = {k: tuple(p) for k, p in CAPPED_BOX.points.items()}
    sec = common.SectionSpec(pts, [(w.wall_id, w.start, w.end, w.laminate_id) for w in CAPPED_BOX.walls], {1: CFJ},
                             {1: [(1, 0.0, 1e-3)], 2: [(1, 0.0, 1e-3)]})
    spec = common.CantileverSpec(4.0, 2, element, sec, [0.0, 3e3, 20e3, 5e3, 0.0, 0.0])
    job = os.path.join(_WORK, "jobs", name)
    common.write_job(job, spec)
    common.write_supports(job, spec)
    with open(os.path.join(job, "laminate.txt"), "w", encoding="utf-8") as f:
        f.write(format_laminate_file(an.laminates, {1: "top", 2: "mid-plane"} if held else None))
    if two_d:
        with open(os.path.join(job, "section_geometry.txt"), "a", encoding="utf-8") as f:
            f.write("\n[Section_Mesh_2D]\n[section_id] [elements_along] [rows_per_ply]\n1 4 1\n")
    with open(os.path.join(job, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
        f.write(format_layup_sensitivity_file(HELD_PARAMS, [Response("displacement", 2, "UZ"), Response("compliance")]))
    return job


HELD_PARAMS = [LayupParameter(1, 0, "thickness"), LayupParameter(1, 9, "thickness"), LayupParameter(2, 1, "thickness")]


def _sensitivity_rows(job, name):
    from onedfem.workflow_orchestrator.run_job import process_job

    res = common.results_dir(os.path.join(_WORK, "results", name))
    logging.disable(logging.WARNING)
    try:
        process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.disable(logging.NOTSET)
    with open(os.path.join(res, "secondary_results", "sensitivity", "layup_sensitivity.csv"), newline="",
              encoding="utf-8") as f:
        return {(int(r["laminate_id"]), int(r["ply"]) - 1, r["response"]): r for r in csv.DictReader(f)}


@pytest.mark.slow
@pytest.mark.parametrize("two_d", [False, True], ids=["thin-walled", "meshed-from-walls"])
def test_job_thickness_holds_the_surface_laminate_txt_names(two_d):
    """``[Laminate_Fixed_Surface]`` top: a job's thickness derivatives are those of jobs written
    again with the thicker ply and the offset moved by minus half of it."""
    base = _sensitivity_rows(_capped_job("held", two_d=two_d), "held")
    assert {r["parameter"] for r in base.values()} == {"L1.p1.thickness@top", "L1.p10.thickness@top", "L2.p2.thickness"}
    h = 1e-7
    for prm in HELD_PARAMS:
        rp, rm = (_sensitivity_rows(_capped_job("held_fd", (prm, s * h), two_d), "held_fd") for s in (1, -1))
        for (lid, ply_, resp), row in base.items():
            if (lid, ply_) == (prm.laminate_id, prm.ply):
                fd = (float(rp[lid, ply_, resp]["response_value"]) - float(rm[lid, ply_, resp]["response_value"])) / (2 * h)
                assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (prm.label, resp)


def test_a_mesh_that_does_not_keep_the_named_surface_is_refused():
    """A ``section_mesh_2d.txt`` mesh does not say what its node velocities hold, so ``top`` is
    refused on it instead of answered with another derivative."""
    from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
    from onedfem.post_processing.sensitivity.layup_sensitivity import _section_derivative

    tw = _capped_box()
    mesh = SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=2)
    mesh.fixed_surfaces = None
    prm = LayupParameter(1, 0, "thickness", fixed_surface="top")
    with pytest.raises(ValueError, match="does not say which surface"):
        _section_derivative(SolidSectionAnalysis(mesh), prm, benscoter=False, geometric=False)


def test_a_parameter_file_refuses_a_fixed_surface():
    with pytest.raises(ValueError, match="Laminate_Fixed_Surface"):
        format_layup_sensitivity_file([LayupParameter(1, 0, "thickness", fixed_surface="top")], [Response("compliance")])


def test_parser_round_trip(tmp_path):
    params = [LayupParameter(1, 4, "angle"), LayupParameter(3, 0, "thickness")]
    responses = [Response("displacement", 12, "UZ"), Response("compliance"), Response("frequency", mode=2)]
    p = tmp_path / "layup_sensitivity.txt"
    p.write_text(format_layup_sensitivity_file(params, responses))
    assert parse_layup_sensitivity_file(str(p)) == (params, responses)
    assert [r.label for r in responses] == ["UZ@12", "compliance", "f2"]
    assert params[0].label == "L1.p5.angle"
    assert parse_layup_sensitivity_file(str(tmp_path / "absent.txt")) == ([], [])


def test_parser_rejects_bad_rows(tmp_path):
    p = tmp_path / "layup_sensitivity.txt"
    p.write_text("[Layup_Parameter]\n1 0 angle\n")
    with pytest.raises(ValueError, match="count from 1"):
        parse_layup_sensitivity_file(str(p))
    with pytest.raises(ValueError):
        Response("frequency")
    with pytest.raises(ValueError):
        Response("displacement", node_id=3)


# ------------------------------------------------------------------ jobs

CFJ = common.Material(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1550.0)
N_EL = 4
CAP = [45.0, -45.0, 0.0, 0.0, 10.0, 0.0, -45.0, 45.0]
WEB = [45.0, -45.0, -45.0, 45.0]
JOB_PARAMS = [LayupParameter(1, 4, "angle"), LayupParameter(1, 2, "thickness")]
STATIC = [Response("displacement", N_EL, "UZ"), Response("displacement", N_EL, "RX"), Response("compliance")]
EIGEN = [Response("frequency", mode=1), Response("frequency", mode=3)]
BUCKLING = [Response("buckling", mode=1), Response("buckling", mode=2)]
RESPONSES = {"static": STATIC, "eigen": EIGEN, "buckling": BUCKLING}
#: tip load of the buckling jobs: compression with shear, torque and bending, so every
#: second-order term of the prestress is present
BUCKLING_TIP = [-2e5, 4e3, 6e3, 3e3, 2e3, -1e3]


def _spec(change=None, mitred=False):
    """The box; ``mitred`` gives every wall the cap laminate, so its 2D mesh has mitred corners."""
    cap, t = list(CAP), [0.5e-3] * len(CAP)
    if change is not None:
        (cap if change[0].kind == "angle" else t)[change[0].ply] += change[1]
    web = 1 if mitred else 2
    return common.SectionSpec({1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
                              [(1, 1, 2, 1), (2, 2, 3, web), (3, 3, 4, 1), (4, 4, 1, web)], {1: CFJ},
                              {1: [(1, a, tt) for a, tt in zip(cap, t)], 2: [(1, a, 0.5e-3) for a in WEB]})


def _taper_file(sec) -> str:
    """``section_taper.txt`` for every element: the box's depth growing by 10 % per metre and
    its width shrinking by 5 % per metre, cut either side of the section."""
    from onedfem.pre_processing.parsing.section_taper_parser import format_section_taper_file
    from anisotropic_section_model.thin_walled.taper import section_taper

    an = common.build_analysis(sec)
    d = 0.01

    def cut(s):
        return MidlineGeometry(_cut_points(sec, s), [MidlineWall(*w) for w in sec.walls])

    t = section_taper(cut(-d), cut(d), an.laminates, 2 * d)
    return format_section_taper_file({e: t for e in range(N_EL)})


#: the 2D tapered box: the cuts either side of each element's section, and their spacing
TAPER_CUT = 0.01


def _cut_points(sec, s):
    """The box's points ``s`` along the beam: depth growing by 10 % per metre, width shrinking by 5 %."""
    return {k: (y * (1 - 0.05 * s), z * (1 + 0.10 * s)) for k, (y, z) in sec.points.items()}


def _write_tapered_2d(job, sec, elements_along=4):
    """Section 1 (the elements' own) and the cuts 2 and 3 either side of it, all meshed in 2D
    from their walls, and ``[Section_Taper_2D]`` giving every element the taper of 2 and 3."""
    from onedfem.pre_processing.parsing.section_taper_parser import format_section_taper_file

    cuts = {1: sec.points, 2: _cut_points(sec, -TAPER_CUT), 3: _cut_points(sec, TAPER_CUT)}
    with open(os.path.join(job, "section_geometry.txt"), "w", encoding="utf-8") as f:
        f.write("[Section_Point]\n[section_id] [point_id] [y] [z]\n")
        f.writelines(f"{sid} {k} {y!r} {z!r}\n" for sid, pts in cuts.items() for k, (y, z) in pts.items())
        f.write("[Section_Wall]\n[section_id] [wall_id] [point_start] [point_end] [laminate_id]\n")
        f.writelines(f"{sid} {w} {a} {b} {lid}\n" for sid in cuts for w, a, b, lid in sec.walls)
        f.write("[Section_Mesh_2D]\n[section_id] [elements_along] [rows_per_ply]\n")
        f.writelines(f"{sid} {elements_along} 1\n" for sid in cuts)
    with open(os.path.join(job, "section_taper.txt"), "w", encoding="utf-8") as f:
        f.write(format_section_taper_file({}, {e: (2, 3, 2 * TAPER_CUT) for e in range(N_EL)}))


def _run(name, sec, kind, element="LinearTimoshenkoBeamElement3D", precurvature=None, taper=False, two_d=False,
         modes=0, shear_modes=0, params=None):
    from onedfem.workflow_orchestrator.run_job import process_job

    tip = BUCKLING_TIP if kind == "buckling" else [0.0, 3e3, 20e3, 5e3, 0.0, 0.0]
    spec = common.CantileverSpec(4.0, N_EL, element, sec, tip, warping=int("Benscoter" in element or "GBT" in element),
                                 modes=modes, shear_modes=shear_modes)
    job = os.path.join(_WORK, "jobs", name)
    common.write_job(job, spec)
    common.write_supports(job, spec)
    if two_d == "geometry":
        # meshed in 2D from the walls by the job itself: ply tags and node velocities
        with open(os.path.join(job, "section_geometry.txt"), "a", encoding="utf-8") as f:
            f.write("\n[Section_Mesh_2D]\n[section_id] [elements_along] [rows_per_ply]\n1 4 1\n")
    elif two_d:
        from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
        from anisotropic_section_model.solid.mesh import SectionMesh

        tw = common.build_analysis(sec)
        # laminate.txt stays: it gives the thickness values reported beside the derivatives
        os.remove(os.path.join(job, "section_geometry.txt"))
        write_section_mesh_2d(os.path.join(job, "section_mesh_2d.txt"),
                              {1: SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=4)})
    if taper == "2d":
        _write_tapered_2d(job, sec)
    elif taper:
        with open(os.path.join(job, "section_taper.txt"), "w", encoding="utf-8") as f:
            f.write(_taper_file(sec))
    if precurvature is not None:
        with open(os.path.join(job, "precurvature.txt"), "w", encoding="utf-8") as f:
            f.write("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n")
            f.writelines(f"{e} {precurvature[0]} {precurvature[1]} {precurvature[2]}\n" for e in range(N_EL))
    if kind == "eigen":
        with open(os.path.join(job, "simulation_settings.txt"), "w", encoding="utf-8") as f:
            f.write("[Simulation]\n[Type]\neigen\n\n[Solver]\ntype = direct\n\n[Eigen]\nnum_modes = 4\n")
    if kind == "buckling":
        with open(os.path.join(job, "simulation_settings.txt"), "w", encoding="utf-8") as f:
            f.write("[Simulation]\n[Type]\nbuckling\n\n[Solver]\ntype = direct\n\n[Buckling]\nenabled = true\n"
                    "num_modes = 4\nbuckling_prestress = linear_static\nbuckling_load_factor = 1.0\n")
    with open(os.path.join(job, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
        # section_mesh_2d.txt carries the mesh's node velocities (contract 2.1): thicknesses too
        f.write(format_layup_sensitivity_file(list(JOB_PARAMS if params is None else params), RESPONSES[kind]))
    res = common.results_dir(os.path.join(_WORK, "results", name))
    logging.disable(logging.WARNING)
    try:
        process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.disable(logging.NOTSET)
    with open(os.path.join(res, "secondary_results", "sensitivity", "layup_sensitivity.csv"), newline="",
              encoding="utf-8") as f:
        return {(r["parameter"], r["response"]): r for r in csv.DictReader(f)}


@pytest.mark.parametrize("prm, h", PARAMS, ids=[p.label for p, _ in PARAMS])
def test_benscoter_derivative_matches_central_differences(prm, h):
    """The 8 x 8 Benscoter stiffness and the warping inertia, every hoop option."""
    for hoop in ("deformable", "free", "restrained"):
        d = from_provider(section_derivative(_box(hoop=hoop), prm, benscoter=True))
        p, m = _box((prm, h), hoop), _box((prm, -h), hoop)
        fd = (p.benscoter_stiffness - m.benscoter_stiffness) / (2 * h)
        assert np.abs(d.benscoter_stiffness - fd).max() <= 1e-6 * np.abs(fd).max()
        assert d.warping_inertia == pytest.approx((p.warping_inertia - m.warping_inertia) / (2 * h), rel=1e-6)
        np.testing.assert_allclose(d.benscoter_stiffness[:6, :6], d.stiffness)


@pytest.mark.slow
@pytest.mark.parametrize("element", ["LinearTimoshenkoBeamElement3D", "LinearBenscoterBeamElement3D"])
@pytest.mark.parametrize("kind", ["static", "eigen"])
def test_job_sensitivities_match_central_differences_of_re_solved_jobs(kind, element):
    tag = f"{kind}_{element[6:10]}"
    base = _run(tag, _spec(), kind, element)
    assert len(base) == len(JOB_PARAMS) * len(RESPONSES[kind])
    for prm in JOB_PARAMS:
        h = 1e-3 if prm.kind == "angle" else 1e-8
        rp = _run(f"{tag}_p", _spec((prm, h)), kind, element)
        rm = _run(f"{tag}_m", _spec((prm, -h)), kind, element)
        for (label, resp), row in base.items():
            if label != prm.label:
                continue
            fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
            assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (label, resp)
            if prm.kind == "thickness":
                rel = 0.5e-3 / float(row["response_value"]) * float(row["derivative"])
                assert float(row["relative_derivative"]) == pytest.approx(rel, rel=1e-12)


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["static", "eigen"])
def test_pretwisted_curved_job_sensitivities_match_central_differences(kind):
    """A pretwisted, prebent cantilever: curved elements condensed from straight sub-elements,
    with the helical-fibre coupling of the twist rate."""
    curv = (0.15, 0.0, 0.05)
    tag = f"curved_{kind}"
    base = _run(tag, _spec(), kind, precurvature=curv)
    for prm in JOB_PARAMS:
        h = 1e-3 if prm.kind == "angle" else 1e-8
        rp = _run(f"{tag}_p", _spec((prm, h)), kind, precurvature=curv)
        rm = _run(f"{tag}_m", _spec((prm, -h)), kind, precurvature=curv)
        for (label, resp), row in base.items():
            if label != prm.label:
                continue
            fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
            assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (label, resp)


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["static", "eigen"])
def test_tapered_pretwisted_job_sensitivities_match_central_differences(kind):
    """Tapered (Resal coupling split by laminate) and pretwisted: the blade case."""
    curv = (0.15, 0.0, 0.0)
    tag = f"tapered_{kind}"
    base = _run(tag, _spec(), kind, precurvature=curv, taper=True)
    for prm in JOB_PARAMS:
        h = 1e-3 if prm.kind == "angle" else 1e-8
        rp = _run(f"{tag}_p", _spec((prm, h)), kind, precurvature=curv, taper=True)
        rm = _run(f"{tag}_m", _spec((prm, -h)), kind, precurvature=curv, taper=True)
        for (label, resp), row in base.items():
            if label != prm.label:
                continue
            fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
            assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (label, resp)


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["static", "eigen", "buckling"])
def test_tapered_2d_job_sensitivities_match_central_differences(kind):
    """A tapered box meshed in 2D: the taper coupling of the two cuts either side of each
    element (``[Section_Taper_2D]``) differentiated through both meshes, ply angles and
    thicknesses. The box is mitred, so a thickness change moves its meshes without re-placing
    ties, and the re-solved jobs agree to about 1e-7."""
    tag = f"tapered_2d_{kind}"
    base = _run(tag, _spec(mitred=True), kind, taper="2d")
    assert len(base) == len(JOB_PARAMS) * len(RESPONSES[kind])
    for prm in JOB_PARAMS:
        h = 1e-3 if prm.kind == "angle" else 1e-8
        rp = _run(f"{tag}_p", _spec((prm, h), mitred=True), kind, taper="2d")
        rm = _run(f"{tag}_m", _spec((prm, -h), mitred=True), kind, taper="2d")
        for (label, resp), row in base.items():
            if label != prm.label:
                continue
            fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
            assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (label, resp)


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["static", "eigen", "buckling"])
def test_2d_section_with_a_split_taper_job_sensitivities_match_central_differences(kind):
    """The box meshed in 2D from its walls ([Section_Mesh_2D]) with the thin-walled taper split
    by laminate ([Section_Taper] + [Section_Taper_Laminate], as blade jobs write for 2D
    sections): the taper's derivative is ``dA_l`` of each laminate times its share (section
    contract 3.1), and the re-solved jobs re-compute both the mesh and the split taper."""
    tag = f"split_2d_{kind}"
    base = _run(tag, _spec(mitred=True), kind, taper=True, two_d="geometry")
    assert len(base) == len(JOB_PARAMS) * len(RESPONSES[kind])
    for prm in JOB_PARAMS:
        h = 1e-2 if prm.kind == "angle" else 1e-8
        rp = _run(f"{tag}_p", _spec((prm, h), mitred=True), kind, taper=True, two_d="geometry")
        rm = _run(f"{tag}_m", _spec((prm, -h), mitred=True), kind, taper=True, two_d="geometry")
        for (label, resp), row in base.items():
            if label != prm.label:
                continue
            fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
            assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (label, resp)


def test_taper_split_by_laminate_sums_to_the_coupling(tmp_path):
    from onedfem.pre_processing.parsing.section_taper_parser import parse_section_taper_file
    from anisotropic_section_model.thin_walled.wall_stiffness import beam_wall_stiffness

    sec = _spec()
    p = tmp_path / "section_taper.txt"
    p.write_text(_taper_file(sec))
    t = parse_section_taper_file(str(p))[0]
    lams = common.build_analysis(sec).laminates
    total = sum(beam_wall_stiffness(lams[lid]).matrix[0, 0] * row for lid, row in t.parts.items())
    np.testing.assert_allclose(total, t.as_row(), rtol=1e-12, atol=1e-9 * np.abs(t.as_row()).max())


@pytest.mark.slow
def test_buckling_load_sensitivities_match_central_differences_of_re_solved_jobs():
    """Load factors of a cantilever under compression, shear, torque and bending."""
    base = _run("buckling", _spec(), "buckling")
    assert len(base) == len(JOB_PARAMS) * len(BUCKLING)
    for prm in JOB_PARAMS:
        h = 1e-3 if prm.kind == "angle" else 1e-8
        rp = _run("buckling_p", _spec((prm, h)), "buckling")
        rm = _run("buckling_m", _spec((prm, -h)), "buckling")
        for (label, resp), row in base.items():
            if label != prm.label:
                continue
            fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
            assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (label, resp)


# ------------------------------------------------------------------ 2D sections

def _solid_box(change=None):
    from anisotropic_section_model.solid.mesh import SectionMesh
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    tw = _box(change)
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=4))


@pytest.mark.parametrize("prm", [LayupParameter(1, 3, "angle"), LayupParameter(2, 1, "angle")], ids=lambda p: p.label)
def test_2d_section_derivatives_match_central_differences(prm):
    """The 6 x 6 and 8 x 8 stiffness, warping inertia, second-order terms and axial weights."""
    from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative

    h = 1e-2
    d = from_provider(solid_section_derivative(_solid_box(), prm, benscoter=True, geometric=True))
    p, m = _solid_box((prm, h)), _solid_box((prm, -h))

    def close(a, b):
        assert np.abs(a - b).max() <= 1e-5 * np.abs(b).max()

    close(d.stiffness, (p.stiffness - m.stiffness) / (2 * h))
    close(d.benscoter_stiffness, (p.benscoter_stiffness - m.benscoter_stiffness) / (2 * h))
    close(d.geometric_terms, (p.geometric_terms - m.geometric_terms) / (2 * h))
    close(d.axial_weights, (p.axial_points[:, 2] - m.axial_points[:, 2]) / (2 * h))
    assert d.warping_inertia == pytest.approx((p.warping_inertia - m.warping_inertia) / (2 * h), rel=1e-6)
    np.testing.assert_array_equal(d.mass_matrix, 0.0)


def test_2d_section_ply_tags_and_limits(tmp_path):
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
    from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative
    from anisotropic_section_model.solid.mesh import parse_section_mesh_2d
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    an = _solid_box()
    path = str(tmp_path / "section_mesh_2d.txt")
    write_section_mesh_2d(path, {1: an.mesh})
    back = parse_section_mesh_2d(path, {})[1]
    assert back.plies == an.mesh.plies
    # two walls, four elements along each, and the elements that fill the walls' ends at the corners
    # (the provider's mesh ends a wall on the face of the wall it meets): the same for every ply
    counts = [sum(t == (1, k) for t in back.plies) for k in range(7)]
    assert counts[3] >= 2 * 4 and len(set(counts)) == 1
    # anisotropic-section-model 0.5 differentiates a ply thickness on 2D sections too (the mesh moves)
    dt = solid_section_derivative(an, LayupParameter(1, 3, "thickness"))
    assert np.all(np.isfinite(dt.stiffness)) and np.abs(dt.stiffness).max() > 0.0
    back.plies = None
    with pytest.raises(ValueError, match="ply tags"):
        solid_section_derivative(SolidSectionAnalysis(back), LayupParameter(1, 3, "angle"))
    d = solid_section_derivative(an, LayupParameter(7, 0, "angle"))
    np.testing.assert_array_equal(d.stiffness, 0.0)


@pytest.mark.slow
@pytest.mark.parametrize("kind, element", [("static", "LinearTimoshenkoBeamElement3D"),
                                           ("eigen", "LinearBenscoterBeamElement3D"),
                                           ("buckling", "LinearTimoshenkoBeamElement3D")])
def test_2d_section_job_sensitivities_match_central_differences(kind, element):
    """Jobs on the box meshed in 2D (section_mesh_2d.txt with ply tags and node velocities): ply angles."""
    prm = JOB_PARAMS[0]
    tag = f"2d_{kind}"
    base = _run(tag, _spec(), kind, element, two_d=True)
    h = 1e-2
    rp = _run(f"{tag}_p", _spec((prm, h)), kind, element, two_d=True)
    rm = _run(f"{tag}_m", _spec((prm, -h)), kind, element, two_d=True)
    n = 0
    for (label, resp), row in base.items():
        if label != prm.label:
            continue
        fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
        assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (label, resp)
        n += 1
    assert n == len(RESPONSES[kind])


@pytest.mark.slow
@pytest.mark.parametrize("kind, element", [("static", "LinearTimoshenkoBeamElement3D"),
                                           ("eigen", "LinearBenscoterBeamElement3D"),
                                           ("buckling", "LinearTimoshenkoBeamElement3D")])
@pytest.mark.slow
def test_2d_section_from_walls_job_sensitivities_match_central_differences(kind, element):
    """Jobs on the box meshed in 2D from its walls ([Section_Mesh_2D]): ply angles and ply
    thicknesses, each re-solved job meshing its own perturbed layup.

    The box has one laminate, so its corners are mitred and the re-meshed section is the
    moved one. At butt-jointed corners (caps and webs of different laminates) re-meshing
    re-places the ties, and re-solved jobs differ from the derivative of the moved mesh by
    about 0.15 % on this box; the provider checks those against moved meshes."""
    tag = f"2dw_{kind}"
    base = _run(tag, _spec(mitred=True), kind, element, two_d="geometry")
    n = 0
    for prm in JOB_PARAMS:
        h = 1e-2 if prm.kind == "angle" else 1e-8
        rp = _run(f"{tag}_p", _spec((prm, h), mitred=True), kind, element, two_d="geometry")
        rm = _run(f"{tag}_m", _spec((prm, -h), mitred=True), kind, element, two_d="geometry")
        for (label, resp), row in base.items():
            if label != prm.label:
                continue
            fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
            assert float(row["derivative"]) == pytest.approx(fd, rel=2e-5), (label, resp)
            if prm.kind == "thickness":
                assert float(row["value"]) == 0.5e-3
                rel = 0.5e-3 / float(row["response_value"]) * float(row["derivative"])
                assert float(row["relative_derivative"]) == pytest.approx(rel, rel=1e-12)
            n += 1
    assert n == len(JOB_PARAMS) * len(RESPONSES[kind])


def test_2d_section_file_keeps_thickness_sensitivities():
    """A mesh written to section_mesh_2d.txt with its node velocities (contract 2.1) gives the
    same angle and thickness derivatives as the job meshing it itself ([Section_Mesh_2D])."""
    from_file = _run("2df_static", _spec(mitred=True), "static", two_d=True)
    from_walls = _run("2dw_static_ref", _spec(mitred=True), "static", two_d="geometry")
    assert any(label.endswith(".thickness") for label, _ in from_file)
    assert set(from_file) == set(from_walls)
    for key, row in from_walls.items():
        assert float(from_file[key]["derivative"]) == pytest.approx(float(row["derivative"]), rel=1e-9), key


def test_2d_thickness_from_walls_is_close_to_thin_walled():
    """The 2D thickness derivative of the tip deflection is near the thin-walled one: both
    hold the wall mid-lines, and the 2D section resolves the corners and the through-thickness."""
    prm = JOB_PARAMS[1]
    rows_tw = _run("tw_close", _spec(), "static")
    rows_2d = _run("2dw_close", _spec(), "static", two_d="geometry")
    key = (prm.label, f"UZ@{N_EL}")
    a, b = float(rows_tw[key]["relative_derivative"]), float(rows_2d[key]["relative_derivative"])
    assert a < 0.0 and b < 0.0
    assert b == pytest.approx(a, rel=0.1)


def test_2d_thickness_needs_node_velocities():
    """A section_mesh_2d.txt section has ply tags but no node velocities: thicknesses are refused."""
    from onedfem.post_processing.sensitivity.layup_sensitivity import _check_thickness_velocities
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    an = _solid_box()
    an.mesh.section_id = 1
    _check_thickness_velocities([an], LayupParameter(1, 3, "thickness"))
    bare = SolidSectionAnalysis(dataclasses.replace(an.mesh, velocities=None, tie_points=None))
    _check_thickness_velocities([bare], LayupParameter(1, 3, "angle"))
    _check_thickness_velocities([bare], LayupParameter(9, 0, "thickness"))       # a ply it does not use
    with pytest.raises(NotImplementedError, match=r"\[Section_Mesh_2D\]"):
        _check_thickness_velocities([bare], LayupParameter(1, 3, "thickness"))
    # the two meshes of a 2D taper need them too
    from anisotropic_section_model.solid.taper import solid_section_taper

    moved = dataclasses.replace(an.mesh, nodes=1.01 * an.mesh.nodes)
    _check_thickness_velocities([an], LayupParameter(1, 3, "thickness"), [solid_section_taper(an.mesh, moved, 0.1)])
    with pytest.raises(NotImplementedError, match="Section_Taper_2D"):
        _check_thickness_velocities([an], LayupParameter(1, 3, "thickness"),
                                    [solid_section_taper(bare.mesh, moved, 0.1)])


def test_section_mesh_2d_block(tmp_path):
    from onedfem.pre_processing.parsing.section_geometry_parser import (
        format_section_geometry,
        parse_section_geometry_file,
        parse_section_mesh_2d_block,
    )
    from onedfem.pre_processing.section_job import section_analyses_from_files, solid_analyses_from_geometry

    sec = _spec()
    job = tmp_path / "job"
    common.write_job(str(job), common.CantileverSpec(4.0, N_EL, "LinearTimoshenkoBeamElement3D", sec,
                                                     [0.0] * 6))
    geo = job / "section_geometry.txt"
    sections = parse_section_geometry_file(str(geo))
    geo.write_text(format_section_geometry(sections, mesh_2d={1: (3, 2)}))
    assert parse_section_mesh_2d_block(str(geo)) == {1: (3, 2)}
    assert section_analyses_from_files(str(job / "laminate.txt"), str(geo)) == {}
    an = solid_analyses_from_geometry(str(job / "laminate.txt"), str(geo))[1]
    assert an.mesh.section_id == 1 and an.mesh.velocities is not None
    assert len(an.mesh.elements) > 0
    geo.write_text(format_section_geometry(sections, mesh_2d={7: (3, 1)}))
    with pytest.raises(ValueError, match="does not define"):
        solid_analyses_from_geometry(str(job / "laminate.txt"), str(geo))
    geo.write_text(format_section_geometry(sections) + "\n[Section_Mesh_2D]\n[section_id] [elements_along] "
                   "[rows_per_ply]\n1 0 1\n")
    with pytest.raises(ValueError, match=">= 1"):
        parse_section_mesh_2d_block(str(geo))


# ------------------------------------------------------------------ GBT

@pytest.mark.slow
@pytest.mark.parametrize("kind, shear", [("static", 2), ("eigen", 0), ("eigen", 2), ("buckling", 0)])
def test_gbt_job_sensitivities_match_central_differences(kind, shear):
    """GBT cantilevers with two distortional modes (and two shear-lag modes): the mode
    derivatives are in, so a distortional frequency matches too (holding the modes fixed it is
    18 % off for a ply thickness)."""
    el = "LinearGBTBeamElement3D"
    tag = f"gbt_{kind}_{shear}"
    base = _run(tag, _spec(), kind, el, modes=2, shear_modes=shear)
    for prm in JOB_PARAMS:
        h = 1e-3 if prm.kind == "angle" else 1e-8
        rp = _run(f"{tag}_p", _spec((prm, h)), kind, el, modes=2, shear_modes=shear)
        rm = _run(f"{tag}_m", _spec((prm, -h)), kind, el, modes=2, shear_modes=shear)
        for (label, resp), row in base.items():
            if label != prm.label:
                continue
            fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
            assert float(row["derivative"]) == pytest.approx(fd, rel=3e-5), (label, resp)


def _channel(cap, web=(0.0, 90.0, 90.0, 0.0), change=None):
    """The box without its top wall, ``change`` = ``(LayupParameter, step)`` on laminate 1 or 2."""
    cap, web = list(cap), list(web)
    if change is not None:
        (cap if change[0].laminate_id == 1 else web)[change[0].ply] += change[1]
    return common.SectionSpec({1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
                              [(1, 1, 2, 1), (2, 2, 3, 2), (4, 4, 1, 2)], {1: CFJ},
                              {1: [(1, a, 0.5e-3) for a in cap], 2: [(1, a, 0.5e-3) for a in web]})


CROSS_PLY = (0.0, 90.0, 0.0, 0.0, 90.0, 0.0, 90.0, 0.0)


@pytest.mark.skipif(__import__("onedfem.post_processing.sensitivity.missing_warping", fromlist=["x"]).section_model_counts(),
                    reason="SC-002: the section model counts the missing warping fields itself")
def test_gbt_angle_of_a_ply_that_breaks_a_symmetry_warns():
    """SC-002: the 0 degree cap ply of a cross-ply channel gains the section a warping field when it
    turns, so its GBT angle derivative warns; the 10 degree ply of a coupled cap and a thickness
    do not."""
    import warnings

    from anisotropic_section_model.thin_walled import CrossSectionModes
    from onedfem.post_processing.sensitivity.missing_warping import warn_missing_warping
    from onedfem.pre_processing.section_job import _restrained

    tw = _restrained(common.build_analysis(_channel(CROSS_PLY)))
    with pytest.warns(UserWarning, match=r"^L1\.p3\.angle: .*SC-002"):
        warn_missing_warping([(tw, CrossSectionModes(tw))], [LayupParameter(1, 2, "angle"),
                                                              LayupParameter(1, 2, "thickness")])
    coupled = _restrained(common.build_analysis(_channel(CAP, WEB)))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warn_missing_warping([(coupled, CrossSectionModes(coupled))], [LayupParameter(1, 4, "angle"),
                                                                        LayupParameter(1, 2, "angle")])


@pytest.mark.xfail(strict=True, raises=AssertionError,
                   reason="SC-002: the section model leaves a warping field out of the GBT angle derivative")
def test_gbt_angle_derivative_of_a_cross_ply_cap_matches_central_differences():
    """SC-002, numerics: the tip deflection and twist of a GBT cantilever on the cross-ply channel,
    by the 0 degree cap ply's angle, against a central difference over -+0.1 degree. Tolerance
    1e-4 relative: the difference's truncation there is below 1e-5 on coupled caps, and the fault
    is 2 % here. A difference over -+1e-3 degree would not do: it falls on the derivative's wrong
    value at exactly 0 degrees. It passes once a fixed section model is pinned, which fails the
    run until the mark, the warning and the entry are cleared."""
    import warnings

    el, prm, h = "LinearGBTBeamElement3D", LayupParameter(1, 2, "angle"), 0.1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        base = _run("sc002", _channel(CROSS_PLY), "static", el, modes=2,
                    params=[prm])
    rp = _run("sc002_p", _channel(CROSS_PLY, change=(prm, h)), "static", el, modes=2, params=[prm])
    rm = _run("sc002_m", _channel(CROSS_PLY, change=(prm, -h)), "static", el, modes=2, params=[prm])
    for (label, resp), row in base.items():
        fd = (float(rp[label, resp]["response_value"]) - float(rm[label, resp]["response_value"])) / (2 * h)
        assert float(row["derivative"]) == pytest.approx(fd, rel=1e-4), (label, resp)


def test_unsupported_elements_are_refused():
    from onedfem.post_processing.sensitivity.layup_sensitivity import element_derivatives

    class LinearEulerBernoulliBeamElement3D:
        element_id = 0

    class LinearTimoshenkoBeamElement3D:
        element_id = 1
        layup_sensitivity = "section"  # the capability flag, as on the registered class

        class _assigned_section_analysis:
            tapered = True

    with pytest.raises(NotImplementedError, match="LinearTimoshenkoBeamElement3D"):
        element_derivatives(LinearEulerBernoulliBeamElement3D(), None)
    with pytest.raises(NotImplementedError, match="tapered"):
        element_derivatives(LinearTimoshenkoBeamElement3D(), None)


def test_tapered_2d_sections_need_their_taper_from_two_meshes():
    """A 2D section's taper given as numbers (``[Section_Taper]``) has no known derivative: on
    the tapered box meshed in 2D, leaving it out put the tip-deflection angle derivative 2.6 %
    off. The coupling of two meshes (``[Section_Taper_2D]``) is differentiated through them."""
    from onedfem.post_processing.sensitivity.layup_sensitivity import _check_element

    class LinearTimoshenkoBeamElement3D:
        element_id = 3
        layup_sensitivity = "section"

        class _assigned_section_analysis:
            tapered, source, taper_parts = True, "solid", {1: None}

    class Numbers:
        source = None

    class FromMeshes:
        source = ("start", "end", 0.02)

    class Unsplit:
        tapered, source, taper_parts = True, "solid", None

    unsplit = LinearTimoshenkoBeamElement3D()
    unsplit._assigned_section_analysis = Unsplit
    for taper in (None, Numbers()):
        with pytest.raises(NotImplementedError, match="Section_Taper_2D"):
            _check_element(unsplit, taper)
        _check_element(LinearTimoshenkoBeamElement3D(), taper)     # split by laminate (contract 3.1)
    _check_element(LinearTimoshenkoBeamElement3D(), FromMeshes())


def test_split_taper_of_a_2d_section_must_use_its_mesh_laminates():
    """A blade cut's taper is split by wall stack, not by the mesh's ply laminates: refused."""
    from types import SimpleNamespace

    from onedfem.post_processing.sensitivity.layup_sensitivity import _check_split_taper_2d

    el = SimpleNamespace(element_id=4, _assigned_section_analysis=SimpleNamespace(
        tapered=True, source="solid", taper_parts={1: None, 2: None}))
    an = SimpleNamespace(mesh=SimpleNamespace(plies=[(1, 0), (2, 1), None]))
    lams = {1: object(), 2: object()}
    _check_split_taper_2d(el, an, None, lams)
    with pytest.raises(NotImplementedError, match="need laminate.txt"):
        _check_split_taper_2d(el, an, None, None)
    el._assigned_section_analysis.taper_parts = {1: None, 5: None}
    with pytest.raises(NotImplementedError, match="split by laminates"):
        _check_split_taper_2d(el, an, None, {**lams, 5: object()})
