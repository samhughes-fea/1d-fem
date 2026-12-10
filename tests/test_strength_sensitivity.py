"""Layup sensitivities of a KS aggregate of the ply exposures along the beam (``strength`` responses).

Checked against whole jobs rerun with the ply changed, on a cantilever (statically
determinate: the section forces do not move with the layup) and on a propped cantilever
(indeterminate: they do, through the adjoint term).
"""

from __future__ import annotations

import csv
import logging
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

pytest.importorskip("anisotropic_section_model.section_strength")

from examples._shared import thin_walled_jobs as common  # noqa: E402
from onedfem.pre_processing.parsing.layup_sensitivity_parser import (  # noqa: E402
    Response,
    format_layup_sensitivity_file,
    parse_layup_sensitivity_file,
)
from onedfem.pre_processing.parsing.ply_strength_parser import format_ply_strength_file  # noqa: E402
from anisotropic_section_model.ply_failure import material_strength  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter  # noqa: E402

CFRP = common.Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
STRENGTH = material_strength(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
B, H, L, N_EL = 0.6, 0.3, 6.0, 4
TIP = [2e3, 3e3, 20e3, 500.0, 200.0, -300.0]
PARAMS = [LayupParameter(1, 2, "angle"), LayupParameter(1, 2, "thickness"), LayupParameter(2, 1, "angle")]
RESPONSES = [Response("strength", None, "tsai_wu", rho=20.0), Response("strength", None, "exposure", rho=50.0),
             Response("strength", 1, "max_stress", rho=30.0), Response("strength", None, "exposure_all", rho=50.0)]


def _section(param=None, h=0.0):
    cap = [(1, a, 0.5e-3) for a in (45, -45, 0, 0, 0, 0, -45, 45)]
    web = [(1, a, 0.5e-3) for a in (45, -30, -45, 60)]
    lams = {1: cap, 2: web}
    if param is not None:
        plies = list(lams[param.laminate_id])
        m, a, t = plies[param.ply]
        plies[param.ply] = (m, a + h, t) if param.kind == "angle" else (m, a, t + h)
        lams[param.laminate_id] = plies
    return common.SectionSpec(points={1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
                              walls=[(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 1), (4, 4, 1, 2)],
                              materials={1: CFRP}, laminates=lams)


def _taper_file(param=None, h=0.0) -> str:
    """``section_taper.txt``: the box's depth growing by 40 % per metre and its width shrinking
    by 20 % per metre (a strong taper, so the coupling shows), cut either side of the section, split by laminate."""
    from onedfem.pre_processing.parsing.section_taper_parser import format_section_taper_file
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall
    from anisotropic_section_model.thin_walled.taper import section_taper

    sec = _section(param, h)
    an = common.build_analysis(sec)

    def cut(s):
        pts = {k: (y * (1 - 0.20 * s), z * (1 + 0.40 * s)) for k, (y, z) in sec.points.items()}
        return MidlineGeometry(pts, [MidlineWall(*w) for w in sec.walls])

    t = section_taper(cut(-0.01), cut(0.01), an.laminates, 0.02)
    return format_section_taper_file({e: t for e in range(N_EL)})


def _run(tmp_path, name, propped, param=None, h=0.0, taper=False):
    from onedfem.workflow_orchestrator.run_job import process_job

    spec = common.CantileverSpec(L, N_EL, "LinearTimoshenkoBeamElement3D", _section(param, h), TIP)
    job = os.path.join(str(tmp_path), "jobs", name)
    common.write_job(job, spec)
    common.write_supports(job, spec)
    if propped:   # a prop at the tip against the transverse displacements: statically indeterminate
        with open(os.path.join(job, "prescribed_displacement.txt"), "a", encoding="utf-8") as f:
            f.write(f"90 {N_EL} UY 0.0 displacement\n91 {N_EL} UZ 0.0 displacement\n")
    with open(os.path.join(job, "ply_strength.txt"), "w", encoding="utf-8") as f:
        f.write(format_ply_strength_file({1: STRENGTH}))
    if taper:
        with open(os.path.join(job, "section_taper.txt"), "w", encoding="utf-8") as f:
            f.write(_taper_file(param, h))
    with open(os.path.join(job, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
        f.write(format_layup_sensitivity_file(PARAMS, RESPONSES))
    res = common.results_dir(os.path.join(str(tmp_path), "results", name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "secondary_results", "sensitivity", "layup_sensitivity.csv"), newline="",
              encoding="utf-8") as f:
        return {(r["parameter"], r["response"]): r for r in csv.DictReader(f)}


def test_strength_rows_round_trip(tmp_path):
    p = tmp_path / "layup_sensitivity.txt"
    p.write_text(format_layup_sensitivity_file(PARAMS, RESPONSES), encoding="utf-8")
    assert parse_layup_sensitivity_file(str(p)) == (PARAMS, RESPONSES)
    with pytest.raises(ValueError, match="aggregates one of"):
        Response("strength", None, "fibre", rho=10.0)
    with pytest.raises(ValueError, match="positive KS"):
        Response("strength", None, "tsai_wu", rho=0.0)


@pytest.mark.slow
@pytest.mark.parametrize("propped", [False, True], ids=["cantilever", "propped"])
def test_strength_sensitivities_match_rebuilt_jobs(tmp_path, propped):
    base = _run(tmp_path, "base", propped)
    steps = {"angle": 1e-2, "thickness": 1e-7}
    for p in PARAMS:
        h = steps[p.kind]
        plus = _run(tmp_path, "plus", propped, p, h)
        minus = _run(tmp_path, "minus", propped, p, -h)
        for r in RESPONSES:
            key = (p.label, r.label)
            J = float(base[key]["response_value"])
            fd = (float(plus[key]["response_value"]) - float(minus[key]["response_value"])) / (2.0 * h)
            d = float(base[key]["derivative"])
            assert J > 0.0
            assert d == pytest.approx(fd, rel=2e-4, abs=1e-6 * J / (1.0 if p.kind == "angle" else 1e-3)), key


@pytest.mark.slow
def test_strength_sensitivities_of_a_tapered_beam_match_rebuilt_jobs(tmp_path):
    """Tapered elements (Resal coupling split by laminate) on the propped cantilever: the
    ply check recovers forces as ``D psi`` with the section's own stiffness, and the taper
    moves the displacements, which the adjoint carries."""
    base = _run(tmp_path, "base", True, taper=True)
    steps = {"angle": 1e-2, "thickness": 1e-7}
    for p in PARAMS:
        h = steps[p.kind]
        plus = _run(tmp_path, "plus", True, p, h, taper=True)
        minus = _run(tmp_path, "minus", True, p, -h, taper=True)
        for r in RESPONSES:
            key = (p.label, r.label)
            J = float(base[key]["response_value"])
            fd = (float(plus[key]["response_value"]) - float(minus[key]["response_value"])) / (2.0 * h)
            d = float(base[key]["derivative"])
            assert d == pytest.approx(fd, rel=2e-4, abs=1e-6 * J / (1.0 if p.kind == "angle" else 1e-3)), key


@pytest.mark.slow
def test_the_adjoint_term_carries_the_force_redistribution(tmp_path, monkeypatch):
    """With the adjoint load dropped, the propped beam's derivative is visibly wrong: the forces
    of an indeterminate beam move with the layup."""
    from onedfem.post_processing.sensitivity import strength_sensitivity as ss

    key = (PARAMS[0].label, RESPONSES[0].label)
    good = float(_run(tmp_path, "good", True)[key]["derivative"])
    original = ss.strength_adjoint

    def no_force_term(*a, **k):
        out = original(*a, **k)
        out.load[:] = 0.0
        return out

    monkeypatch.setattr(ss, "strength_adjoint", no_force_term)
    bad = float(_run(tmp_path, "bad", True)[key]["derivative"])
    assert abs(bad - good) > 1e-2 * abs(good)
