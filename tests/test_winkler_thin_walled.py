"""Thin-walled sections solved again with their pretwist (``precurvature.txt`` ``[winkler] 3``, #430).

``[winkler] 3`` does what ``[winkler] 2`` does for 2D sections, and also solves a thin-walled
section again on the element's curved, twisted beam, through the section model's
``ThinWalledSectionAnalysis(initial_curvature=)``, in place of ``with_pretwist`` and the
Winkler modifiers. It is opt-in: ``[winkler] 1`` stays the default and ``[winkler] 2`` keeps
thin-walled sections on the modifiers, so no default or stored result moves.

Why: ``with_pretwist`` couples extension and twist by ``k E I_p``, where an isotropic section
needs ``k E (I_p - J_t)`` (bug SC-007). On the closed 2:1 box below that is 2.46 times too much,
and the ratio changes with the section, so no one factor can stand in for the solve.

The checks:

- equations: the solved box couples extension and twist by ``k E (I_p - J_t)`` (Saint-Venant
  torsion of a pretwisted bar; V23), to 0.5 %. The thin-walled section is a thin-wall
  approximation: on these 4 mm walls it is 0.16 % above the closed form at 0.01 rad/m. A thin
  strip, where ``J_t`` vanishes, keeps Rosen's ``k E I_p``, as ``with_pretwist`` has it, to 1 %;
- equations: a pretwisted cantilever of the box, pulled at its tip, untwists by
  ``-c N L / (EA GJ - c^2)``, to 1 % at 0.02 rad/m. The solve's second-order terms grow with
  ``k b^2 / t`` (a larger coupling, a smaller GJ): they move the twist by 1.3 % at 0.05 rad/m on
  these walls and about a sixth of that at 0.02. With ``[winkler] 1`` it is a strict expected
  failure naming SC-007;
- three traps of giving the twist: the section solved with the rate never also gets
  ``with_pretwist`` (twist given twice); a taper in ``section_taper.txt`` is refused, because a
  taper of cuts in fixed axes already carries the twisted member's turning, which the solve
  adds again (as SC-005 on 2D sections); and the section of an element is flat, so the rate is
  given once, by the solve, whatever the element's ``[twist]`` angle.
"""

from __future__ import annotations

import csv
import logging
import os
import sys

import numpy as np
import pytest

from onedfem.sections import element_pretwist, element_solved_thin_walled, section_import, to_element_section

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "_shared"))
import thin_walled_jobs as common  # noqa: E402

SectionAnalysis = section_import("section_analysis", "SectionAnalysis")
ThinWalledSectionAnalysis = section_import("thin_walled", "ThinWalledSectionAnalysis")

E, NU, RHO = 70e9, 0.3, 2700.0
G = E / (2.0 * (1.0 + NU))
MATERIAL = common.Material(E, E, G, NU, G, G, RHO)
B, H, T = 0.2, 0.1, 0.004
LENGTH, N_EL, TENSION, RATE = 2.0, 4, 1e5, 0.02

SC007 = pytest.mark.xfail(strict=True, reason="SC-007 (section model SA-005): with_pretwist couples extension and "
                                              "twist by k E I_p; it should be k E (I_p - J_t)")


def _box():
    return common.SectionSpec({1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
                              [(1, 1, 2, 1), (2, 2, 3, 1), (3, 3, 4, 1), (4, 4, 1, 1)], {1: MATERIAL},
                              {1: [(1, 0.0, T)]})


def _strip():
    return common.SectionSpec({1: (-0.05, 0.0), 2: (0.05, 0.0)}, [(1, 1, 2, 1)], {1: MATERIAL}, {1: [(1, 0.0, 1e-3)]})


def _straight(spec):
    """``(thin-walled analysis, EA, GJ, E (I_p - J_t))`` of the straight section."""
    thin = common.build_analysis(spec)
    EA, EI_1, EI_2, GJ = np.diag(np.asarray(to_element_section(SectionAnalysis.from_thin_walled(thin))
                                            .classical_stiffness))
    return thin, EA, GJ, EI_1 + EI_2 - E / G * GJ


def _coupling(sa):
    return float(np.asarray(sa.classical_stiffness)[0, 3])


# ------------------------------------------------------------------ the section
def test_the_solved_box_has_the_closed_form_coupling():
    thin, _, _, EIr = _straight(_box())
    k = 0.01
    assert _coupling(element_solved_thin_walled(thin, k, 0.0, 0.0)) == pytest.approx(k * EIr, rel=5e-3)


@SC007
def test_with_pretwist_gives_the_box_the_closed_form_coupling():
    thin, _, _, EIr = _straight(_box())
    k = 0.01
    base = to_element_section(SectionAnalysis.from_thin_walled(thin))
    assert _coupling(element_pretwist(base, k)) == pytest.approx(k * EIr, rel=5e-3)


def test_a_thin_strip_keeps_rosens_coupling():
    thin, _, _, _ = _straight(_strip())
    k = 0.01
    base = to_element_section(SectionAnalysis.from_thin_walled(thin))
    assert _coupling(element_solved_thin_walled(thin, k, 0.0, 0.0)) == pytest.approx(
        _coupling(element_pretwist(base, k)), rel=1e-2)


def test_the_rate_is_given_once_in_the_providers_frame():
    """The solved section is the provider's section with ``initial_curvature = (-k_z, k_y, -rate)``
    in B: the rate once, not twice and not with the sign turned."""
    thin, _, _, _ = _straight(_box())
    k, ky, kz = 0.03, 0.01, -0.02
    ours = element_solved_thin_walled(thin, k, ky, kz)
    theirs = ThinWalledSectionAnalysis(thin.section, thin.laminates, hoop=thin.hoop, n_sub=thin.n_sub,
                                       initial_curvature=(-kz, ky, -k))
    np.testing.assert_allclose(np.asarray(ours.stiffness),
                               np.asarray(to_element_section(SectionAnalysis.from_thin_walled(theirs)).stiffness),
                               rtol=0.0, atol=1e-9 * np.abs(np.asarray(ours.stiffness)).max())
    assert element_solved_thin_walled(thin, k, ky, kz) is ours


def test_a_restrained_section_is_refused():
    thin = common.build_analysis(_box())
    held = ThinWalledSectionAnalysis(thin.section, thin.laminates, hoop="restrained", n_sub=thin.n_sub)
    with pytest.raises(ValueError, match="restrained"):
        element_solved_thin_walled(held, 0.01, 0.0, 0.0)


def test_a_taper_of_cuts_in_fixed_axes_already_carries_the_turning():
    """Why ``[winkler] 3`` refuses a taper: on a prismatic twisted box, cut 1 mm apart in fixed
    axes, the taper adds shear-bending couplings, which the solved section also has in the same
    places. Together they would count the turning twice."""
    section_taper = section_import("thin_walled.taper", "section_taper")
    MidlineGeometry = section_import("thin_walled", "MidlineGeometry")
    thin = common.build_analysis(_box())
    k, d = 0.2, 1e-3

    def turned(a):
        c, s = np.cos(a), np.sin(a)
        return MidlineGeometry({p: (c * y - s * z, s * y + c * z) for p, (y, z) in thin.section.points.items()},
                               list(thin.section.walls))

    base = SectionAnalysis.from_thin_walled(thin)
    straight = np.asarray(to_element_section(base).stiffness)
    taper = section_taper(turned(-k * d / 2), turned(k * d / 2), thin.laminates, d)
    added_by_taper = np.asarray(to_element_section(base.with_taper(taper)).stiffness) - straight
    added_by_solve = np.asarray(element_solved_thin_walled(thin, k, 0.0, 0.0).stiffness) - straight
    scale = np.abs(straight).max()
    both = (np.abs(added_by_taper) > 1e-9 * scale) & (np.abs(added_by_solve) > 1e-9 * scale)
    off_diagonal = both & ~np.eye(6, dtype=bool)
    assert off_diagonal.any()


# ------------------------------------------------------------------ jobs
def _run(tmp_path, name, spec, winkler, rate=RATE, tip_load=(TENSION, 0, 0, 0, 0, 0), extra=None,
         element="LinearTimoshenkoBeamElement3D"):
    from onedfem.workflow_orchestrator.run_job import process_job

    cantilever = common.CantileverSpec(LENGTH, N_EL, element, spec, list(tip_load))
    job = str(tmp_path / "jobs" / name)
    common.write_job(job, cantilever)
    common.write_supports(job, cantilever)
    with open(os.path.join(job, "precurvature.txt"), "w", encoding="utf-8") as f:
        f.write("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0] [winkler]\n")
        f.writelines(f"{e} {rate:.9g} 0.0 0.0 {winkler}\n" for e in range(N_EL))
    for file, text in (extra or {}).items():
        with open(os.path.join(job, file), "w", encoding="utf-8") as f:
            f.write(text)
    res = common.results_dir(str(tmp_path / "results" / name))
    logging.disable(logging.WARNING)
    try:
        process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.disable(logging.NOTSET)
    traceback = os.path.join(res, "logs", "traceback.log")
    if os.path.exists(traceback):
        with open(traceback, encoding="utf-8") as f:
            raise RuntimeError(f.read())
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(N_EL + 1, -1)[-1, :6]


def _untwist():
    _, EA, GJ, EIr = _straight(_box())
    c = RATE * EIr
    return -c * TENSION * LENGTH / (EA * GJ - c * c)


@pytest.mark.parametrize("winkler", [pytest.param(1, marks=SC007, id="winkler1"), pytest.param(3, id="winkler3")])
def test_a_pretwisted_box_untwists_under_tension_as_the_closed_form_says(tmp_path, winkler):
    assert _run(tmp_path, f"t{winkler}", _box(), winkler)[3] == pytest.approx(_untwist(), rel=1e-2)


def test_winkler_2_still_leaves_a_thin_walled_section_on_the_modifiers(tmp_path):
    np.testing.assert_array_equal(_run(tmp_path, "m1", _box(), 1), _run(tmp_path, "m2", _box(), 2))


def test_the_solved_section_never_also_gets_with_pretwist(tmp_path, monkeypatch):
    import onedfem.pre_processing.element_library.element_1D_base as base

    def refuse(*_):
        raise AssertionError("with_pretwist on a section solved with its rate")

    monkeypatch.setattr(base, "element_pretwist", refuse)
    tip = _run(tmp_path, "once", _box(), 3)
    assert tip[3] == pytest.approx(_untwist(), rel=1e-2)


def test_the_elements_twist_angle_does_not_give_the_rate_again(tmp_path):
    """The section of an element is flat: it holds the angle, the rate is the solve's. Turning
    every element by 30 degrees ([twist] in element.txt) turns the section, not its rate, so a
    tip tension untwists it alike."""
    plain = _run(tmp_path, "flat", _box(), 3)
    cantilever = common.CantileverSpec(LENGTH, N_EL, "LinearTimoshenkoBeamElement3D", _box(), [TENSION, 0, 0, 0, 0, 0])
    job = tmp_path / "turned_job"
    common.write_job(str(job), cantilever)
    rows = (job / "element.txt").read_text().splitlines()
    turned = {"element.txt": "\n".join([rows[0], rows[1] + " [twist]"] + [r + " 30" for r in rows[2:] if r.strip()])
              + "\n"}
    tip = _run(tmp_path, "turned", _box(), 3, extra=turned)
    assert tip[3] == pytest.approx(plain[3], rel=1e-6)
    assert tip[0] == pytest.approx(plain[0], rel=1e-6)


def test_a_taper_is_refused(tmp_path):
    taper = ("[Section_Taper]\n[element_id] [C_eps_y] [C_eps_z] [C_ky_y] [C_ky_z] [C_kz_y] [C_kz_z] [Q_yy] [Q_yz] "
             "[Q_zz]\n0 0 0 0 0 0 0 0 0 0\n")
    with pytest.raises(RuntimeError, match=r"\[winkler\] 3 with a taper"):
        _run(tmp_path, "taper", _box(), 3, extra={"section_taper.txt": taper})


def test_layup_sensitivities_refuse_winkler_3(tmp_path):
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

    from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file

    text = format_layup_sensitivity_file([LayupParameter(1, 1, "angle")], [Response("compliance")])
    with pytest.raises(RuntimeError, match=r"\[winkler\] 3"):
        _run(tmp_path, "layup", _box(), 3, extra={"layup_sensitivity.txt": text})


def test_a_corotational_element_with_a_pretwist_alone_takes_winkler_3(tmp_path):
    """It builds no chain of sub-elements, so it reads ``[winkler]`` itself (EL-014): the box
    untwists as the closed form says, as the linear element does."""
    tip = _run(tmp_path, "corotational", _box(), 3, element="CorotationalTimoshenkoBeamElement3D")
    assert tip[3] == pytest.approx(_untwist(), rel=1e-2)


@pytest.mark.parametrize("etype, words", [("LinearBenscoterBeamElement3D", "Benscoter"),
                                          ("CorotationalBenscoterBeamElement3D", "Benscoter")])
def test_elements_that_cannot_take_winkler_3_refuse_it(tmp_path, etype, words):
    """A section solved on the curved beam has no Benscoter data, so a Benscoter element refuses
    it rather than keep its straight warping stiffness, linear or corotational."""
    from onedfem.workflow_orchestrator.run_job import process_job

    cantilever = common.CantileverSpec(LENGTH, N_EL, etype, _box(), [TENSION, 0, 0, 0, 0, 0],
                                       warping=1 if "Benscoter" in etype else 0)
    job = str(tmp_path / "jobs" / etype)
    common.write_job(job, cantilever)
    common.write_supports(job, cantilever)
    with open(os.path.join(job, "precurvature.txt"), "w", encoding="utf-8") as f:
        f.write("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0] [winkler]\n")
        f.writelines(f"{e} {RATE:.9g} 0.0 0.0 3\n" for e in range(N_EL))
    res = common.results_dir(str(tmp_path / "results" / etype))
    logging.disable(logging.WARNING)
    try:
        process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.disable(logging.NOTSET)
    with open(os.path.join(res, "logs", "traceback.log"), encoding="utf-8") as f:
        assert words in f.read()
