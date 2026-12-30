"""The large-deflection beams against the elastica of a cantilever with a dead tip force (V24).

Kind of check: equations. A clamped, unshearable, inextensible beam with a tip force ``P``
that keeps its direction bends as ``theta'' = -alpha cos(theta)`` with ``alpha = P L^2 / EI``,
``theta(0) = 0`` and ``theta'(L) = 0`` (Bisshopp and Drucker 1945; Mattiasson 1981 tabulates
it). It is solved here by shooting, and the result is checked against the published values.

The beam is a solid square with side/length 0.01, so shear and stretch change the tip by less
than 1e-4 of it. Each element is checked in the range it is built for, with a tolerance from
how far its mesh or load steps leave it (docs/v/V24_elastica_cantilever.md). An element that
fails for a logged bug is a strict expected failure that names it.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_nonlinear_beams_shared as shared  # noqa: E402

SIDE = 0.01


def elastica(alpha: float):
    """``(tip rotation, u/L, v/L)`` of the elastica at ``alpha = P L^2 / EI``."""
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq

    def shoot(k0):
        rhs = lambda s, y: [y[1], -alpha * np.cos(y[0]), np.cos(y[0]), np.sin(y[0])]  # noqa: E731
        return solve_ivp(rhs, (0.0, 1.0), [0.0, k0, 0.0, 0.0], rtol=1e-12, atol=1e-14).y[:, -1]

    theta, _, x, y = shoot(brentq(lambda k: shoot(k)[1], 1e-9, alpha + 1e-9))
    return theta, 1.0 - x, y


#: Mattiasson (1981), Table 1: alpha to (tip rotation, u/L, v/L)
PUBLISHED = {1.0: (0.46135, 0.05643, 0.30172), 2.0: (0.78175, 0.16064, 0.49346), 3.0: (0.98602, 0.25442, 0.60325),
             5.0: (1.21537, 0.38763, 0.71379), 10.0: (1.43029, 0.55500, 0.81061)}


def _tip(monkeypatch, root: Path, element: str, alpha: float, elements: int, steps: int):
    """Tip ``(u, v, rotation)`` over the elastica's, minus one, and the result's status."""
    from onedfem.workflow_orchestrator.run_job import process_job

    monkeypatch.setattr(shared, "SIDE", SIDE)
    monkeypatch.setattr(shared, "N_EL", elements)
    EI = shared.E * shared._inertia("square")
    job, res = root / "job", root / "results"
    shared._write(job, element, "square", 0.0, alpha * EI / shared.L ** 2, steps)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
    tip = U.reshape(elements + 1, -1)[-1]
    with open(next(res.rglob("primary_summary.csv")), newline="") as f:
        status = next(csv.DictReader(f)).get("result_status")
    theta, u, v = elastica(alpha)
    return -tip[0] / (u * shared.L) - 1, tip[2] / (v * shared.L) - 1, abs(tip[4]) / theta - 1, status


def test_the_shooting_gives_the_published_elastica():
    for alpha, ref in PUBLISHED.items():
        np.testing.assert_allclose(elastica(alpha), ref, atol=1e-5)


@pytest.mark.parametrize("element", ["CorotationalTimoshenkoBeamElement3D", "CorotationalEulerBernoulliBeamElement3D"])
@pytest.mark.parametrize("alpha", [1.0, 3.0, 10.0])
def test_corotational_beams_follow_the_elastica(tmp_path, monkeypatch, element, alpha):
    """32 elements, 20 load steps: within 0.25 % (u 0.5 %). 64 elements are within 0.01 %."""
    du, dv, dr, status = _tip(monkeypatch, tmp_path, element, alpha, 32, 20)
    assert status == "converged"
    assert abs(dv) < 2.5e-3 and abs(dr) < 2.5e-3 and abs(du) < 5e-3, (du, dv, dr)


@pytest.mark.parametrize("alpha", [1.0, 3.0, 10.0])
def test_unshearable_gebt_follows_the_elastica(tmp_path, monkeypatch, alpha):
    """16 elements, 20 load steps: within 0.1 %."""
    du, dv, dr, status = _tip(monkeypatch, tmp_path, "GEBTUnshearableBeamElement3D", alpha, 16, 20)
    assert status == "converged"
    assert max(abs(du), abs(dv), abs(dr)) < 1e-3, (du, dv, dr)


@pytest.mark.parametrize("element", ["UpdatedLagrangianTimoshenkoBeamElement3D",
                                     "UpdatedLagrangianEulerBernoulliBeamElement3D"])
def test_updated_lagrangian_beams_follow_the_elastica_in_small_steps(tmp_path, monkeypatch, element):
    """``alpha = 1`` (0.46 rad) in 40 steps: deflection and rotation within 0.5 %. The tip's
    pull-in is off by the step's rotation squared too, but 2 % (R9), so it is not checked."""
    du, dv, dr, status = _tip(monkeypatch, tmp_path, element, 1.0, 16, 40)
    assert status == "converged"
    assert abs(dv) < 5e-3 and abs(dr) < 5e-3, (dv, dr)


@pytest.mark.parametrize("element", ["NonlinearTimoshenkoBeamElement3D", "GeometricallyExactShearDeformableBeam3D"])
def test_total_lagrangian_timoshenko_follows_the_elastica_at_moderate_rotation(tmp_path, monkeypatch, element):
    """``alpha = 0.1`` (0.05 rad): deflection and rotation within 0.5 %. These are
    moderate-rotation elements and stiffer than the elastica above that (R9)."""
    du, dv, dr, status = _tip(monkeypatch, tmp_path, element, 0.1, 16, 4)
    assert status == "converged"
    assert abs(dv) < 5e-3 and abs(dr) < 5e-3, (dv, dr)


def test_total_lagrangian_euler_bernoulli_follows_the_elastica_at_small_rotation(tmp_path, monkeypatch):
    """``alpha = 0.1`` (0.05 rad): within 0.5 %."""
    du, dv, dr, status = _tip(monkeypatch, tmp_path, "NonlinearEulerBernoulliBeamElement3D", 0.1, 16, 4)
    assert status == "converged"
    assert abs(dv) < 5e-3 and abs(dr) < 5e-3, (dv, dr)


@pytest.mark.xfail(strict=True, reason="EL-015: the total Lagrangian Euler-Bernoulli beam is 6 % too soft at 0.24 rad")
def test_total_lagrangian_euler_bernoulli_follows_the_elastica_at_moderate_rotation(tmp_path, monkeypatch):
    """``alpha = 0.5`` (0.24 rad): within 1 %, where the Timoshenko twin is 4.7 % stiff."""
    du, dv, dr, status = _tip(monkeypatch, tmp_path, "NonlinearEulerBernoulliBeamElement3D", 0.5, 16, 10)
    assert status == "converged"
    assert abs(dv) < 1e-2 and abs(dr) < 1e-2, (dv, dr)


@pytest.mark.xfail(strict=True, reason="EL-015: the total Lagrangian Euler-Bernoulli tangent is not its force's derivative")
def test_total_lagrangian_euler_bernoulli_tangent_is_the_derivative_of_its_force(tmp_path):
    """At a tip rotation of 0.3 rad, against central differences of ``internal_force_vector``."""
    from test_nonlinear_eb_internal_force_consistency import _cantilever_dicts

    from onedfem.pre_processing.element_library.nonlinear.euler_bernoulli.total_lagrangian.nonlinear_euler_bernoulli_3D import (  # noqa: E501
        NonlinearEulerBernoulliBeamElement3D,
    )

    L, th = 0.0625, 0.3
    grid, elements, material, section = _cantilever_dicts(L=L)
    root = tmp_path
    for sub in ("element_stiffness_matrices", "element_force_vectors", "logs"):
        (root / sub).mkdir()
    el = NonlinearEulerBernoulliBeamElement3D(
        element_id=0, element_dictionary=elements, grid_dictionary=grid, material_dictionary=material,
        section_dictionary=section, point_load_array=np.empty((0, 9)), distributed_load_array=np.empty((0, 9)),
        job_results_dir=str(root))
    U = np.zeros(12)
    U[[5, 6, 7, 11]] = 0.5 * th, -0.3 * th * th * L, 0.6 * th * L, th
    h = 1e-7
    fd = np.column_stack([(el.internal_force_vector(U + h * e) - el.internal_force_vector(U - h * e)) / (2 * h)
                          for e in np.eye(12)])
    K = el.tangent_stiffness_matrix(U)
    assert np.linalg.norm(K - fd) < 1e-8 * np.linalg.norm(fd)
