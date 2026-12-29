"""Short box cantilevers with section modes against the ``C3D20`` solid.

The references (``validation/short_cantilever_modes/reference_*.json``) are CalculiX
``C3D20`` models of the thin aluminium box of ``test_gbt_2d_sections.py``, extruded from
the same 2D section mesh; the harness and the findings are in that directory's README.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
CASES_DIR = os.path.join(HERE, "..", "validation", "short_cantilever_modes")
if CASES_DIR not in sys.path:
    sys.path.insert(0, CASES_DIR)

pytest.importorskip("anisotropic_section_model")


def _ref(name):
    with open(os.path.join(CASES_DIR, f"reference_{name}.json"), encoding="utf-8") as f:
        return json.load(f)


def test_solid_references_carry_the_case_loads():
    """The tip traction and the web load add up to the loads of each case."""
    import cases as C

    for name, case in C.CASES.items():
        applied = np.array(_ref(name)["applied_resultants"])
        N, My, Mz, Vy, Vz, T = case.tip
        want = np.array([N, Vy, Vz, T, My, Mz], dtype=float)
        if case.web_load:
            P = case.web_load * C.DEPTH * case.length
            want[2] += P
            want[3] += P * C.WIDTH / 2
        np.testing.assert_allclose(applied, want, rtol=2e-2, atol=1e-6 * np.abs(want).max())


def test_solid_torque_twists_as_saint_venant():
    """The circulation twist of the clamped box under a tip torque is ``T L / GJ`` within 0.2 %:
    its root does not stiffen it, because the box distorts instead of warping."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    import cases as C

    ref = _ref("torque")
    GJ = SolidSectionAnalysis(C.box_mesh()).stiffness[5, 5]
    assert ref["layers"][-1]["theta"] == pytest.approx(1000.0 * 0.6 / GJ, rel=2e-3)
    assert abs(ref["layers"][-1]["psi"]) < 0.1 * 1000.0 / GJ


@pytest.mark.slow
def test_gbt_with_distortion_follows_the_solid_in_torsion(tmp_path):
    """Thin-walled GBT with four distortional modes: tip twist within 1 % and tip
    distortion within 0.5 % of the solid; the warping-only beam misses the distortion."""
    import beams as B
    import cases as C

    case = C.CASES["torque"]
    mesh = C.box_mesh()
    pts = C.midline_points(mesh, C.box_section())
    om = C.torsional_warping(mesh, pts)
    fun = C.Functionals(pts, om)
    tip = _ref("torque")["layers"][-1]
    gbt = next(m for m in B.MODELS if m.key == "gbt_m4")
    r = B.run_model(case, gbt, str(tmp_path), fun, pts, om)
    assert r["nodes"]["theta"][-1] == pytest.approx(tip["theta"], rel=1e-2)
    assert r["nodes"]["chi"][-1] == pytest.approx(tip["chi"], rel=5e-3)
    m0 = next(m for m in B.MODELS if m.key == "gbt_m0")
    r0 = B.run_model(case, m0, str(tmp_path), fun, pts, om)
    assert abs(r0["nodes"]["chi"][-1]) < 1e-12
    assert r0["nodes"]["psi"][-1] > 10 * tip["psi"]


def test_warping_amplitude_does_not_depend_on_the_sign_of_a_mode(tmp_path, monkeypatch):
    """After the job the section's torsion warping mode comes back with the other sign, as round-off
    can do on a symmetric section (EX-008): the harness still reads the amplitude in the job's
    basis. The old harness read it with the wrong sign, 95 times too large at L/4."""
    from functools import cached_property

    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

    import beams as B
    import cases as C

    prop = CrossSectionModes.__dict__["_warping_basis"].func
    solve, sign = getattr(prop, "_original", prop), [1.0]

    def other_sign(self):
        Om, n_sv, mu = solve(self)
        return Om * np.where(np.arange(Om.shape[1]) == 0, sign[0], 1.0), n_sv, mu

    prop = cached_property(other_sign)
    prop.__set_name__(CrossSectionModes, "_warping_basis")
    monkeypatch.setattr(CrossSectionModes, "_warping_basis", prop)
    monkeypatch.setattr(B, "_THIN_MEMO", [])

    case = C.CASES["torque_cfrp"]
    mesh = C.box_mesh(case.section)
    pts = C.midline_points(mesh, C.box_section(case.section))
    om = C.torsional_warping(mesh, pts)
    gbt = next(m for m in B.MODELS if m.key == "gbt_m8_s8")
    U, _ = B.write_and_run(case, gbt, str(tmp_path))
    assert [key[0] for key, _, _ in B._THIN_MEMO].count("_warping_basis") == 1   # the job's is the harness's
    sign[0] = -1.0
    span = B.span_quantities(C.Functionals(pts, om), B.SectionMap(gbt, pts, om, case.section), U,
                             np.linspace(0.0, case.length, U.shape[0]))
    i = int(np.nanargmin(np.abs(np.array(span["x"]) - case.length / 4)))
    layers = _ref("torque_cfrp")["layers"]
    solid = min(layers, key=lambda lay: abs(lay["x"] - case.length / 4))["psi"]
    assert span["psi"][i] == pytest.approx(solid, rel=0.1)


def test_prism_runs_hand_calculix_one_thread(monkeypatch, tmp_path):
    """Multithreaded SPOOLES is not repeatable (EX-004): every prism run pins ccx to one thread."""
    sys.path.insert(0, os.path.join(HERE, "..", "validation", "iea15mw_sections"))
    import cases as C
    import prism

    seen = {}

    class _Stop(Exception):
        pass

    def fake_run(cmd, cwd=None, check=None, env=None, **kw):
        seen.update(env or {})
        raise _Stop

    monkeypatch.setenv("OMP_NUM_THREADS", "8")
    monkeypatch.setattr(prism.subprocess, "run", fake_run)
    with pytest.raises(_Stop):
        prism.section_stiffness(C.box_mesh(), 0.6, 4, str(tmp_path))
    assert seen.get("OMP_NUM_THREADS") == "1"
    assert seen.get("CCX_NPROC_EQUATION_SOLVER") == "1"


def test_solid_variants_behave():
    """A rigid tip plate stiffens the short box in torsion; spin raises the local frequencies."""
    free, rigid = _ref("torque")["layers"][-1], _ref("torque_rigid_tip")["layers"][-1]
    assert 0.9 < rigid["theta"] / free["theta"] < 1.0
    assert abs(rigid["chi"]) < 1e-6 * abs(free["chi"]) + 1e-12
    rot = _ref("frequencies_rotating")
    f = np.array(rot["frequencies_hz"])
    assert rot["omegas"][0] == 0.0
    assert np.allclose(f[0], _ref("frequencies")["frequencies_hz"], rtol=1e-6)
    assert np.all(np.diff(f[:, :6], axis=0) > 0.0)
    for name in ("torque_cfrp", "flap_shear_cfrp", "flap_shear_nu0"):
        applied = np.array(_ref(name)["applied_resultants"])
        assert abs(applied).max() > 0.0


def test_open_and_tapered_solids_behave():
    """The channel twists far less with a rigid tip than with the Saint-Venant traction; the
    tapered box twists well beyond Bredt's integral, because taper loads it in distortion."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    import cases as C
    import taper as TP

    sv, rigid = _ref("torque_channel")["layers"][-1], _ref("torque_channel_rigid_tip")["layers"][-1]
    assert rigid["theta_fit"] < 0.2 * sv["theta_fit"]

    case = C.CASES["torque_tapered"]
    GJ0 = SolidSectionAnalysis(C.box_mesh()).stiffness[5, 5]
    x = np.linspace(0.0, case.length, 2001)
    h = TP.depth(case, x)
    scale = (h / C.DEPTH) ** 2 * (C.WIDTH + C.DEPTH) / (C.WIDTH + h)
    f = case.tip[5] / (GJ0 * scale)
    bredt = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))
    tip = _ref("torque_tapered")["layers"][-1]
    assert tip["theta"] > 2.5 * bredt
    assert abs(tip["chi"]) > 10.0 * abs(_ref("torque")["layers"][-1]["chi"])


@pytest.mark.slow
def test_gbt_sections_that_change_shape_follow_the_tapered_solid(tmp_path):
    """Tip torque on the box that halves its depth: with ``[Section_Taper_GBT]`` rows the taper
    loads the distortional modes, and tip twist and distortion follow the solid (#219). The
    prismatic modes with the Resal coupling give a third of the twist."""
    import dataclasses

    import beams as B
    import cases as C
    import taper as TP

    case = dataclasses.replace(C.CASES["torque_tapered"], n_along=16, stations=())
    tip = _ref("torque_tapered")["layers"][-1]
    shape = dataclasses.replace(B.TAPERED_MODELS[0], modes=4, n_sub=2)
    r = TP.run_model(case, shape, str(tmp_path))
    assert r["nodes"]["theta"][-1] == pytest.approx(tip["theta"], rel=0.1)
    assert r["nodes"]["chi"][-1] == pytest.approx(tip["chi"], rel=0.1)
    old = TP.run_model(case, dataclasses.replace(shape, shape=False), str(tmp_path))
    assert old["nodes"]["theta"][-1] < 0.4 * tip["theta"]
