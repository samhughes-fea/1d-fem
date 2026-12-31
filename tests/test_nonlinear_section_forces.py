"""The section forces a nonlinear job reports (bug PP-007).

A slender cantilever (side/length 0.01, 8 elements) under a dead tip force ``P`` that turns its tip by about
0.01 rad. By equilibrium of the deformed beam (equations): the axial force nowhere exceeds ``P sin(0.01)``, the
shear force is ``P`` to about ``1e-4``, the bending moment is ``P`` times the lever arm to the tip, and the
energy of the Gauss points is the work of the load.
"""

from __future__ import annotations

import logging

import numpy as np
import pytest

import test_nonlinear_beams_shared as shared

ALPHA, N_EL = 0.02, 8


def _run(monkeypatch, root, element: str, linear: bool = False, steps: int = 2) -> dict:
    """Stresses ``[N, Vy, Vz, T, My, Mz]`` (columns as written), energy densities, Gauss points and tip
    displacement of the job, with the load ``P``."""
    from onedfem.workflow_orchestrator.run_job import process_job

    monkeypatch.setattr(shared, "SIDE", 0.01)
    monkeypatch.setattr(shared, "N_EL", N_EL)
    load = ALPHA * shared.E * shared._inertia("square")
    job, res = root / "job", root / "results"
    shared._write(job, element, "square", 0.0, load, steps)
    if linear:
        (job / "simulation_settings.txt").write_text("[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\n",
                                                     encoding="utf-8")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    gauss = res / "secondary_results" / "gaussian"
    assert len(list(gauss.rglob("stress_elem*.csv"))) == N_EL
    head = (gauss / "stress" / "stress_elem_000000.csv").read_text(encoding="utf-8").splitlines()[0].split(",")
    stress = np.vstack([np.loadtxt(gauss / "stress" / f"stress_elem_{e:06d}.csv", delimiter=",", skiprows=1, ndmin=2)
                        for e in range(N_EL)])
    energy = np.concatenate([np.loadtxt(gauss / "energy_density" / f"energy_density_elem_{e:06d}.csv", delimiter=",",
                                        skiprows=1, ndmin=1) for e in range(N_EL)])
    points = np.loadtxt(gauss / "gauss_points.csv", delimiter=",", skiprows=1, ndmin=2)
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
    return {"P": load, "head": head, "stress": stress, "energy": energy, "points": points, "U": U}


def _largest_axial_force(monkeypatch, root, element: str, linear: bool = False) -> float:
    """Over the load."""
    r = _run(monkeypatch, root, element, linear)
    return float(np.abs(r["stress"][:, r["head"].index("N")]).max()) / r["P"]


@pytest.fixture
def warned():
    messages: list[str] = []
    handler = logging.Handler(logging.WARNING)
    handler.emit = lambda record: messages.append(record.getMessage())  # type: ignore[method-assign]
    log = logging.getLogger("onedfem.processing.static.results.postprocess_secondary_tertiary")
    log.addHandler(handler)
    yield messages
    log.removeHandler(handler)


@pytest.mark.parametrize("element", ["LinearEulerBernoulliBeamElement3D", "CorotationalEulerBernoulliBeamElement3D"])
def test_a_linear_job_is_right_and_quiet(tmp_path, monkeypatch, warned, element):
    assert _largest_axial_force(monkeypatch, tmp_path, element, linear=True) < 1e-9
    assert warned == []


@pytest.mark.parametrize("element", ["CorotationalEulerBernoulliBeamElement3D", "CorotationalTimoshenkoBeamElement3D"])
def test_the_axial_force_of_a_corotational_job_is_that_of_equilibrium(tmp_path, monkeypatch, warned, element):
    """The largest is at the tip, ``P sin(0.01)``. Tolerance 0.002 ``P``: the section turns by up to 0.0025 rad
    inside an element, and the element gives its mean."""
    assert _largest_axial_force(monkeypatch, tmp_path, element) == pytest.approx(np.sin(ALPHA / 2), abs=2e-3)
    assert warned == []


TL_EB, TL_TS = "NonlinearEulerBernoulliBeamElement3D", "NonlinearTimoshenkoBeamElement3D"
TL_RD, TL_LV, GESDB = "NonlinearReddyBeamElement3D", "NonlinearLevinsonBeamElement3D", "GeometricallyExactShearDeformableBeam3D"
UL_EB, UL_TS = "UpdatedLagrangianEulerBernoulliBeamElement3D", "UpdatedLagrangianTimoshenkoBeamElement3D"
UL_RD, UL_LV = "UpdatedLagrangianReddyBeamElement3D", "UpdatedLagrangianLevinsonBeamElement3D"
GEBT = "GEBTUnshearableBeamElement3D"
OTHERS = [TL_EB, TL_TS, TL_RD, TL_LV, GESDB, UL_EB, UL_TS, UL_RD, UL_LV, GEBT]
#: shear-deformable beams whose shear force comes from their strain
SHEAR = {TL_TS, GESDB, UL_TS, UL_RD, UL_LV}


@pytest.mark.parametrize("element", OTHERS)
def test_the_section_forces_of_the_other_nonlinear_beams_are_those_of_equilibrium(tmp_path, monkeypatch, warned,
                                                                                    element):
    """Before the fix the axial force was about -300 ``P`` (-150 ``P`` updated Lagrangian).

    - Axial force: nowhere above ``P sin(0.01)``, with ``1e-4 P`` for the section's turn inside an element.
      Total Lagrangian Euler-Bernoulli gives about zero (its axial force is along the beam's old axis, von
      Karman); updated Lagrangian beams lag by the last step's turn, ``P sin(0.01) / steps`` (R8).
    - Moment: each element's mean against ``P`` times the lever arm at its centre, ``1e-3 P L``: the lever
      arm shortens by the axial displacement of the points, ``1e-4 L``, which is left out.
    - Shear force, where it comes from the strain: ``P`` to ``1e-3`` (measured ``1e-4``).
    - Energy: the work of the load ``P w / 2`` to ``1e-3`` (measured ``7e-5``): the path is nearly straight.
    """
    r = _run(monkeypatch, tmp_path, element)
    S, P, head = r["stress"], r["P"], r["head"]
    assert np.abs(S[:, head.index("N")]).max() <= P * (np.sin(ALPHA / 2) + 1e-4)
    dpn = r["U"].size // (N_EL + 1)
    tip = r["U"][N_EL * dpn:(N_EL + 1) * dpn]
    centres = (np.arange(N_EL) + 0.5) / N_EL
    ux = np.interp(centres, np.linspace(0.0, 1.0, N_EL + 1), r["U"][0::dpn][:N_EL + 1])
    moment = np.abs(S[:, head.index("My")]).reshape(N_EL, -1).mean(axis=1)
    np.testing.assert_allclose(moment, P * (1.0 + tip[0] - centres - ux), atol=1e-3 * P)
    if element in SHEAR:
        np.testing.assert_allclose(np.abs(S[:, head.index("Vz")]), P, rtol=1e-3)
    w = r["points"][:, 3]
    energy = float(np.sum(r["energy"] * w)) * 0.5 / N_EL
    assert energy == pytest.approx(0.5 * P * tip[2], rel=1e-3)
    if element in (TL_RD, TL_LV):
        assert len(warned) == 1 and "shear forces" in warned[0]
    else:
        assert warned == []


def test_an_updated_lagrangian_beam_off_its_reference_warns(tmp_path, monkeypatch, warned):
    """A state other than the reference (as a transient job's earlier snapshot): the element cannot take the
    turn out, so it gets ``B U`` and the job says so."""
    from onedfem.simulation_runner.static.nonlinear_static_newton import NonlinearStaticNewtonSteps

    monkeypatch.setattr(NonlinearStaticNewtonSteps, "_update_ul_reference_configurations", lambda self, U: None)
    _run(monkeypatch, tmp_path, UL_EB, steps=1)
    assert len(warned) == 1 and "PP-007" in warned[0] and "could not give their own strain" in warned[0]
