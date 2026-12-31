"""The section forces a nonlinear job reports (bug PP-007).

A slender cantilever under a dead tip force ``P`` that turns its tip by about 0.01 rad. By equilibrium
(equations) the axial force nowhere exceeds ``P sin(0.01)``.
"""

from __future__ import annotations

import logging

import numpy as np
import pytest

import test_nonlinear_beams_shared as shared

ALPHA, N_EL = 0.02, 8


def _largest_axial_force(monkeypatch, root, element: str, linear: bool = False) -> float:
    """Over the load."""
    from onedfem.workflow_orchestrator.run_job import process_job

    monkeypatch.setattr(shared, "SIDE", 0.01)
    monkeypatch.setattr(shared, "N_EL", N_EL)
    load = ALPHA * shared.E * shared._inertia("square")
    job, res = root / "job", root / "results"
    shared._write(job, element, "square", 0.0, load, 2)
    if linear:
        (job / "simulation_settings.txt").write_text("[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\n",
                                                     encoding="utf-8")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    files = list(res.rglob("stress_elem*.csv"))
    assert len(files) == N_EL
    column = files[0].read_text(encoding="utf-8").splitlines()[0].split(",").index("N")
    return max(float(np.abs(np.loadtxt(f, delimiter=",", skiprows=1, ndmin=2, usecols=column)).max())
               for f in files) / load


@pytest.fixture
def warned():
    messages: list[str] = []
    handler = logging.Handler(logging.WARNING)
    handler.emit = lambda record: messages.append(record.getMessage())  # type: ignore[method-assign]
    log = logging.getLogger("onedfem.processing.static.results.postprocess_secondary_tertiary")
    log.addHandler(handler)
    yield messages
    log.removeHandler(handler)


def test_a_nonlinear_job_warns_of_its_section_forces(tmp_path, monkeypatch, warned):
    _largest_axial_force(monkeypatch, tmp_path, "NonlinearTimoshenkoBeamElement3D")
    assert len(warned) == 1 and "PP-007" in warned[0]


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


@pytest.mark.xfail(strict=True, reason="PP-007: the reported strain is the linear one of the total displacements")
def test_the_axial_force_of_the_other_nonlinear_beams_is_that_of_equilibrium(tmp_path, monkeypatch):
    """Tolerance: the load itself, 100 times the true force."""
    assert _largest_axial_force(monkeypatch, tmp_path, "NonlinearTimoshenkoBeamElement3D") < 1.0
