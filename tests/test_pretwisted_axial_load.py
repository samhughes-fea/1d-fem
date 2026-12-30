"""Tension and centrifugal load on pretwisted thick sections: the untwist against a closed form.

A straight isotropic beam with a pretwist rate ``k`` couples extension and twist. For a section
whose warping is free, the coupling is ``c = k E (I_p - J_t)`` to first order in ``k``
(Saint-Venant torsion of a pretwisted bar; the section model's SA-005, its issue 628). It is
``k E I_p`` only for a thin strip, where ``J_t`` vanishes. The beam then turns, with no torque, by

    theta_x' = -c N / (EA GJ - c^2)

so the tip twist is ``-c N L / (EA GJ - c^2)`` under a tip tension ``N``, and
``-c w L^3 / (3 (EA GJ - c^2))`` under the centrifugal tension of a beam spun about its root,
``N(x) = w (L^2 - x^2) / 2`` with ``w = rho A Omega^2``.

Two sections that are not thin, both meshed in 2D from walls (``[Section_Mesh_2D]``): a solid 2:1
rectangle and a closed 2:1 box with 10 mm walls. The checks are of three kinds:

- equations: the 2D section solved on the twisted beam (``element_solved_section``) has the
  closed-form coupling, with ``I_p`` and ``J_t`` from the straight section on the same mesh;
- equations: a cantilever job with ``[winkler] 2`` (the section solved with its twist) untwists
  as the closed form says, under a tip tension and under centrifugal tension;
- the same with ``[winkler] 1``, the default, which adds the coupling as the section model's
  ``with_pretwist``. That gives ``k E I_p`` (bug SC-007), 2.2 times too much on the rectangle
  and 2.6 times on the box, so those checks are strict expected failures until a fixed section
  model is pinned.

The centrifugal tension is applied as its load, ``w x`` along the beam. A ``[Rotation]`` job
refuses an element with a pretwist rate (issue #392), so the rotating frame cannot be used here.

Tolerances, with why: the section check asks for 0.05 % at k = 0.01 rad/m, where the second-order
terms of the solved section are 5e-5 of the coupling on the box (they reach 2 % at 0.2 rad/m).
The beam checks take k = 0.05 rad/m and ask for 0.5 %: the second-order terms of the solved
section (a larger coupling, a smaller GJ) then move the box's twist by 0.24 % and the
rectangle's by 1e-5, and the beam's own discretisation adds nothing measurable (four elements
reproduce the bar's centrifugal stretch to 1e-9). [V23](../docs/v/V23_pretwisted_axial_load.md)
has the results. A wrong coupling is off by a factor of 2 or
more, so these tolerances leave it no room.
"""

from __future__ import annotations

import csv
import logging
import os
import sys

import numpy as np
import pytest

from onedfem.pre_processing.section_job import solid_analyses_from_geometry
from onedfem.sections import element_pretwist, element_solved_section, section_import, to_element_section

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "_shared"))
import thin_walled_jobs as common  # noqa: E402

SectionAnalysis = section_import("section_analysis", "SectionAnalysis")

E, NU, RHO = 70e9, 0.3, 2700.0
G = E / (2.0 * (1.0 + NU))
MATERIAL = common.Material(E, E, G, NU, G, G, RHO)
LENGTH, N_EL = 2.0, 4
TENSION = 1e5          # N at the tip
OMEGA = 100.0          # rad/s about an axis through the root, normal to the beam
RATE = 0.05            # rad/m, the beam checks' pretwist

SC007 = pytest.mark.xfail(strict=True, reason="SC-007 (section model SA-005): with_pretwist couples extension and "
                                              "twist by k E I_p; it should be k E (I_p - J_t)")


def _rectangle():
    # one wall 0.1 m long and 0.05 m thick: meshed in 2D it is a solid 2:1 rectangle
    return common.SectionSpec({1: (-0.05, 0.0), 2: (0.05, 0.0)}, [(1, 1, 2, 1)], {1: MATERIAL}, {1: [(1, 0.0, 0.05)]})


def _box():
    b, h, t = 0.2, 0.1, 0.01
    return common.SectionSpec({1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)},
                              [(1, 1, 2, 1), (2, 2, 3, 1), (3, 3, 4, 1), (4, 4, 1, 1)], {1: MATERIAL},
                              {1: [(1, 0.0, t)]})


SECTIONS = {"rectangle": _rectangle, "box": _box}


def _write(job, section, rate, winkler, tip_load, line_load=0.0, element="LinearTimoshenkoBeamElement3D"):
    spec = common.CantileverSpec(LENGTH, N_EL, element, section, tip_load)
    common.write_job(job, spec)
    common.write_supports(job, spec)
    with open(os.path.join(job, "section_geometry.txt"), "a", encoding="utf-8") as f:
        f.write("\n[Section_Mesh_2D]\n[section_id] [elements_along] [rows_per_ply]\n1 12 6\n")
    with open(os.path.join(job, "precurvature.txt"), "w", encoding="utf-8") as f:
        f.write("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0] [winkler]\n")
        f.writelines(f"{e} {rate:.9g} 0.0 0.0 {winkler}\n" for e in range(N_EL))
    if line_load:
        # the centrifugal tension of the spinning beam, rho A Omega^2 x, linear between the stations
        with open(os.path.join(job, "distributed_load.txt"), "w", encoding="utf-8") as f:
            f.write("[Distributed load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n")
            f.writelines(f"{x:.9g} 0 0 {line_load * x:.9g} 0 0 0 0 0\n" for x in np.linspace(0.0, LENGTH, 9))
    return spec


def _tip(tmp_path, name, section, rate, winkler, tip_load, line_load=0.0, element="LinearTimoshenkoBeamElement3D"):
    from onedfem.workflow_orchestrator.run_job import process_job

    job = str(tmp_path / "jobs" / name)
    _write(job, section, rate, winkler, tip_load, line_load, element)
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


@pytest.fixture(scope="module")
def straight(tmp_path_factory):
    """``{name: (solid section, EA, GJ, E (I_p - J_t))}`` of the straight sections, meshed as the jobs mesh them."""
    out = {}
    for name, make in SECTIONS.items():
        job = str(tmp_path_factory.mktemp(name) / "job")
        _write(job, make(), 0.0, 1, [0.0] * 6)
        solid = solid_analyses_from_geometry(os.path.join(job, "laminate.txt"),
                                             os.path.join(job, "section_geometry.txt"))[1]
        EA, EI_1, EI_2, GJ = np.diag(np.asarray(solid.classical_stiffness))
        out[name] = (solid, EA, GJ, EI_1 + EI_2 - E / G * GJ)
    return out


def _untwist(straight, name, axial_force_times_length):
    """The closed-form tip twist, ``-c (int N dx) / (EA GJ - c^2)``, at the beam checks' rate."""
    _, EA, GJ, EIr = straight[name]
    c = RATE * EIr
    return -c * axial_force_times_length / (EA * GJ - c * c)


def _area(name):
    return 0.1 * 0.05 if name == "rectangle" else 2.0 * (0.2 + 0.1) * 0.01


# ------------------------------------------------------------------ the section
@pytest.mark.parametrize("name", list(SECTIONS))
def test_the_section_solved_with_its_twist_has_the_closed_form_coupling(straight, name):
    """Equations check: the 2D section solved on the twisted beam couples extension and twist by
    k E (I_p - J_t), to 0.05 % at k = 0.01 rad/m."""
    solid, _, _, EIr = straight[name]
    k = 0.01
    solved = np.asarray(element_solved_section(solid, k, 0.0, 0.0, section_id=1).classical_stiffness)
    assert solved[0, 3] == pytest.approx(k * EIr, rel=5e-4)


@pytest.mark.parametrize("name", [pytest.param(n, marks=SC007) for n in SECTIONS])
def test_with_pretwist_has_the_closed_form_coupling(straight, name):
    """Equations check of ``with_pretwist`` (``[winkler] 1``), as above."""
    solid, _, _, EIr = straight[name]
    k = 0.01
    base = to_element_section(SectionAnalysis.from_solid(solid, 1))
    modified = np.asarray(element_pretwist(base, k).classical_stiffness)
    assert modified[0, 3] == pytest.approx(k * EIr, rel=5e-4)


# ------------------------------------------------------------------ the beam
WINKLER = [pytest.param(1, marks=SC007, id="winkler1"), pytest.param(2, id="winkler2")]


@pytest.mark.slow
@pytest.mark.parametrize("winkler", WINKLER)
@pytest.mark.parametrize("name", list(SECTIONS))
def test_a_pretwisted_cantilever_untwists_under_tension_as_the_closed_form_says(tmp_path, straight, name, winkler):
    """Equations check: tip twist of a cantilever pulled at its tip, to 0.5 %."""
    tip = _tip(tmp_path, f"{name}_tension_{winkler}", SECTIONS[name](), RATE, winkler, [TENSION, 0, 0, 0, 0, 0])
    assert tip[0] == pytest.approx(TENSION * LENGTH / straight[name][1], rel=1e-3)
    assert tip[3] == pytest.approx(_untwist(straight, name, TENSION * LENGTH), rel=5e-3)


@pytest.mark.slow
@pytest.mark.parametrize("winkler", WINKLER)
@pytest.mark.parametrize("name", list(SECTIONS))
def test_a_pretwisted_beam_untwists_under_centrifugal_tension_as_the_closed_form_says(tmp_path, straight, name,
                                                                                        winkler):
    """Equations check: tip twist of a beam spun about its root, under its centrifugal tension
    w x (w = rho A Omega^2), to 0.5 %; the tip stretch is w L^3 / (3 EA)."""
    w = RHO * _area(name) * OMEGA ** 2
    tip = _tip(tmp_path, f"{name}_spin_{winkler}", SECTIONS[name](), RATE, winkler, [0.0] * 6, line_load=w)
    assert tip[0] == pytest.approx(w * LENGTH ** 3 / (3.0 * straight[name][1]), rel=1e-3)
    assert tip[3] == pytest.approx(_untwist(straight, name, w * LENGTH ** 3 / 3.0), rel=5e-3)


@pytest.mark.slow
def test_a_corotational_element_with_a_pretwist_alone_takes_winkler_2(tmp_path, straight):
    """A straight pretwisted corotational element builds no chain of sub-elements, so it reads
    ``[winkler]`` itself (EL-014): pulled at its tip, the rectangle untwists as the closed form
    says, to 0.5 %, as the linear element does."""
    tip = _tip(tmp_path, "corotational", SECTIONS["rectangle"](), RATE, 2, [TENSION, 0, 0, 0, 0, 0],
               element="CorotationalTimoshenkoBeamElement3D")
    assert tip[3] == pytest.approx(_untwist(straight, "rectangle", TENSION * LENGTH), rel=5e-3)
