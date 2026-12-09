"""Geometrically nonlinear transient dynamics (HHT-alpha with Newton per step).

References:

- A linear system with ``alpha = 0`` reproduces the linear Newmark integrator, and its
  trapezoidal energy balance is exact.
- A Duffing oscillator ``u'' + u + eps u^3 = 0`` against an ODE solution: the error falls
  four times when the time step halves (second order), with and without HHT damping.
- HHT ``alpha < 0`` dissipates a high-frequency mode and leaves a low one almost untouched.
- A stiff beam pinned at its root and released from horizontal under its own weight swings
  like the rigid compound pendulum ``phi'' = (3 g / 2 L) cos phi``.
- A suddenly applied tip load ``P L^2 / EI = 1`` with damping rings down to the elastica
  (Bisshopp and Drucker 1945); a tip follower load rings down to the nonlinear static
  solution with the same follower load.
"""

from __future__ import annotations

import csv
import importlib.util
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix, diags

from onedfem.processing.transient.time_integration import newmark_integrate
from onedfem.processing.transient.nonlinear_time_integration import (
    hht_parameters,
    integrate_nonlinear_transient,
)

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def _no_cpu_sampling_pause(monkeypatch):
    """The runtime monitor waits 0.2 s for a CPU sample at every stage; the jobs here don't need it."""
    from onedfem.processing.static.diagnostics.runtime_monitor_telemetry import RuntimeMonitorTelemetry

    monkeypatch.setattr(RuntimeMonitorTelemetry, "CPU_INTERVAL", None)


def _example():
    spec = importlib.util.spec_from_file_location("nonlinear_dynamics_run",
                                                  REPO / "examples" / "dynamics" / "10_nonlinear_dynamics" / "run.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# --------------------------------------------------------------------- #
# Integrator
# --------------------------------------------------------------------- #
def _chain(n=4, k=1000.0, m=1.0):
    """Spring-mass chain fixed at DOF 0."""
    K = np.zeros((n, n))
    for i in range(n - 1):
        K[i:i + 2, i:i + 2] += k * np.array([[1.0, -1.0], [-1.0, 1.0]])
    return csr_matrix(K), diags(np.full(n, m)).tocsr()


def test_hht_parameters():
    assert hht_parameters(0.0) == (0.0, 0.25, 0.5)
    a, b, g = hht_parameters(-0.1)
    assert (b, g) == pytest.approx((0.3025, 0.6))
    with pytest.raises(ValueError):
        hht_parameters(-0.5)


def test_linear_system_matches_newmark_and_conserves_energy():
    K, M = _chain()
    t = np.linspace(0.0, 0.5, 201)
    F = np.zeros(4)
    F[-1] = 50.0
    u0 = np.array([0.0, 0.01, -0.02, 0.03])
    v0 = np.array([0.0, 0.5, 0.0, -0.2])
    r = integrate_nonlinear_transient(M=M, C=None, internal_state=lambda u: (K @ u, K), external_force=lambda _t: F,
                                      t_grid=t, fixed_dofs=np.array([0]), u0=u0, v0=v0)
    assert r.converged
    # the linear integrator with the support eliminated
    free = slice(1, None)
    U, V, _ = newmark_integrate(K[free][:, free], M[free][:, free], None, u0[free], v0[free], t,
                                lambda _t: F[free])
    np.testing.assert_allclose(r.U[:, free], U, atol=1e-11 * np.abs(U).max())
    np.testing.assert_allclose(r.V[:, free], V, atol=1e-9 * np.abs(V).max())
    assert np.all(r.U[:, 0] == 0.0)
    # trapezoidal: kinetic + strain - external work is constant to round-off
    assert np.abs(r.energy[:, 4]).max() < 1e-10 * r.energy[:, 3].max()
    # a linear step takes one Newton correction and one check
    assert np.all(r.newton_iterations <= 2)


def test_damped_oscillator_second_order_and_damping_work():
    """``u'' + 2 u' + 100 u = 0`` from ``u = 1``: second order, and the damping work closes the balance."""
    K, M, C = (csr_matrix([[v]]) for v in (100.0, 1.0, 2.0))
    errs = []
    for dt in (0.01, 0.005):
        t = np.arange(0.0, 2.0 + 0.5 * dt, dt)
        ref = solve_ivp(lambda _, q: [q[1], -100 * q[0] - 2 * q[1]], (0.0, t[-1]), [1.0, 0.0], t_eval=t,
                        rtol=1e-12, atol=1e-13).y[0]
        r = integrate_nonlinear_transient(M=M, C=C, internal_state=lambda u: (K @ u, K),
                                          external_force=lambda _t: np.zeros(1), t_grid=t,
                                          fixed_dofs=np.zeros(0, dtype=int), u0=np.ones(1))
        errs.append(np.abs(r.U[:, 0] - ref).max())
        assert np.abs(r.energy[:, 4]).max() < 1e-10 * 50.0
        # the strain energy (50 J at the start) has gone into the damper
        assert r.energy[-1, 2] == pytest.approx(-(r.energy[-1, 0] + r.energy[-1, 1]), rel=1e-9)
        assert r.energy[-1, 2] > 0.95 * 50.0
    assert errs[0] < 5e-3
    assert errs[0] / errs[1] == pytest.approx(4.0, rel=0.05)


def _duffing(eps, dt, alpha, T=6.0):
    t = np.arange(0.0, T + 0.5 * dt, dt)
    M = csr_matrix(np.eye(1))
    r = integrate_nonlinear_transient(
        M=M, C=None, internal_state=lambda u: (u + eps * u ** 3, csr_matrix(1.0 + 3 * eps * u ** 2)),
        external_force=lambda _t: np.zeros(1), t_grid=t, fixed_dofs=np.zeros(0, dtype=int),
        u0=np.array([1.0]), v0=np.zeros(1), alpha=alpha, relative_tolerance=1e-12, tolerance=1e-14,
        tolerance_delta_u=1e-14)
    ref = solve_ivp(lambda _, q: [q[1], -q[0] - eps * q[0] ** 3], (0.0, t[-1]), [1.0, 0.0], t_eval=t,
                    rtol=1e-12, atol=1e-13).y[0]
    return float(np.abs(r.U[:, 0] - ref).max()), r


@pytest.mark.parametrize("alpha", [0.0, -0.1])
def test_duffing_oscillator_second_order(alpha):
    e1, r = _duffing(1.0, 0.02, alpha)
    e2, _ = _duffing(1.0, 0.01, alpha)
    assert r.converged and r.newton_iterations.max() <= 6
    assert e1 < 0.02
    assert e1 / e2 == pytest.approx(4.0, rel=0.15)
    if alpha == 0.0:
        # nonlinear spring, trapezoidal: the energy balance holds to second order
        assert np.abs(r.energy[:, 4]).max() < 1e-3 * r.energy[:, 0].max()


def test_hht_damps_the_high_mode_only():
    w = np.array([1.0, 200.0])
    K = csr_matrix(np.diag(w ** 2))
    M = csr_matrix(np.eye(2))
    t = np.arange(0.0, 2 * np.pi + 1e-9, 0.05)

    def amplitude(alpha):
        r = integrate_nonlinear_transient(M=M, C=None, internal_state=lambda u: (K @ u, K),
                                          external_force=lambda _t: np.zeros(2), t_grid=t,
                                          fixed_dofs=np.zeros(0, dtype=int), u0=np.ones(2), alpha=alpha)
        e = 0.5 * (r.V ** 2 + (w * r.U) ** 2) / (0.5 * w ** 2)
        return np.sqrt(e[-1])

    np.testing.assert_allclose(amplitude(0.0), 1.0, rtol=1e-10)
    a = amplitude(-0.1)
    assert a[1] < 1e-3          # the stiff mode is gone
    assert a[0] > 0.999         # the slow one keeps its amplitude


# --------------------------------------------------------------------- #
# Jobs: corotational beams through process_job
# --------------------------------------------------------------------- #
def test_swinging_beam_follows_the_rigid_pendulum(tmp_path):
    ex = _example()
    over = dict(n_el=8, dt=0.01, end=0.7)
    r = ex.run_job(ex.swing_job(str(tmp_path / "jobs" / "swing"), True, **over), str(tmp_path))
    n = over["n_el"]
    dpn = r["U"].shape[1] // (n + 1)
    tip = r["U"][:, n * dpn:n * dpn + 3]
    phi = np.unwrap(np.arctan2(-tip[:, 2], ex.SW["L"] + tip[:, 0]))
    ref = ex.rigid_pendulum(r["t"], ex.SW["L"])
    assert r["t"].size == 71
    assert ref.max() > 2.5                       # through the bottom and up the other side
    assert np.abs(phi - ref).max() < 0.01
    # the pinned root stays put and the weight's work turns into kinetic energy
    np.testing.assert_allclose(r["U"][:, :3], 0.0, atol=1e-14)
    assert np.abs(r["energy"][:, 5]).max() < 1e-3 * r["energy"][:, 1].max()


def test_linear_transient_refuses_follower_loads(tmp_path):
    ex = _example()
    job = ex.step_job(str(tmp_path / "jobs" / "fl_linear"), False, follower=True, n_el=4, end=0.01)
    with pytest.raises(RuntimeError, match="follower_load.txt needs"):
        ex.run_job(job, str(tmp_path))


def _static_tip(ex, tmp_path, n_el, follower):
    """Tip DOFs of the nonlinear static job with the same mesh and tip load."""
    job = ex.step_job(str(tmp_path / "jobs" / "static"), True, follower=follower, n_el=n_el)
    Path(job, "simulation_settings.txt").write_text(
        "[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-9\nrelative_tolerance = 1e-8\n"
        "max_iterations = 40\ntolerance_delta_u = 1e-9\n\n[Solver]\ntype = direct\n\n"
        "[Nonlinear]\nload_factors = 0.5, 1.0\n", encoding="utf-8")
    from onedfem.workflow_orchestrator.run_job import process_job

    res = tmp_path / "results" / "static"
    if res.exists():
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(job, str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    with open(res / "primary_results" / "global" / "U_global.csv", newline="", encoding="utf-8") as f:
        U = np.array([float(row[1]) for row in list(csv.reader(f))[1:]])
    return U.reshape(n_el + 1, -1)[-1, :6]


@pytest.mark.slow
def test_step_load_rings_down_to_the_elastica(tmp_path):
    ex = _example()
    over = dict(n_el=10, dt=4e-3, end=0.4, zeta=0.35)
    r = ex.run_job(ex.step_job(str(tmp_path / "jobs" / "step"), True, **over), str(tmp_path))
    n = over["n_el"]
    dpn = r["U"].shape[1] // (n + 1)
    tip = r["U"][-1, n * dpn:n * dpn + 6]
    # the same mesh's nonlinear static solution, and the elastica within the mesh's error
    ref = _static_tip(ex, tmp_path, n, follower=False)
    np.testing.assert_allclose(tip[[0, 2, 4]], ref[[0, 2, 4]], rtol=2e-3, atol=1e-5)
    assert -tip[2] / ex.ST["L"] == pytest.approx(ex.BD[1], rel=1e-2)
    assert -tip[0] / ex.ST["L"] == pytest.approx(ex.BD[0], rel=2e-2)
    # it overshoots first: the dynamic peak is above the static deflection
    assert -(r["U"][:, n * dpn + 2]).min() > 1.2 * ex.BD[1] * ex.ST["L"]


def test_follower_tip_load_rings_down_to_the_static_solution(tmp_path):
    ex = _example()
    over = dict(n_el=8, dt=4e-3, end=0.4, zeta=0.35)
    r = ex.run_job(ex.step_job(str(tmp_path / "jobs" / "fl_dyn"), True, follower=True, **over), str(tmp_path))
    n = over["n_el"]
    dpn = r["U"].shape[1] // (n + 1)
    tip = r["U"][-1, n * dpn:n * dpn + 6]
    ref = _static_tip(ex, tmp_path, n, follower=True)
    np.testing.assert_allclose(tip[[0, 2, 4]], ref[[0, 2, 4]], rtol=2e-3, atol=1e-5)
    # a follower force at the tip turns further than a dead one
    assert -tip[2] / ex.ST["L"] > ex.BD[1]


def test_linear_elements_reproduce_the_linear_job(tmp_path):
    """``nonlinear = true`` on a linear mesh gives the linear Newmark history (penalty vs elimination)."""
    ex = _example()
    src = REPO / "jobs" / "job_benchmark_transient_cantilever_multidof"
    hist = {}
    for flag in ("false", "true"):
        job = tmp_path / "jobs" / f"lin_{flag}"
        shutil.copytree(src, job)
        s = (job / "simulation_settings.txt").read_text(encoding="utf-8")
        (job / "simulation_settings.txt").write_text(
            s.replace("[Transient]\n", f"[Transient]\nnonlinear = {flag}\n"), encoding="utf-8")
        hist[flag] = ex.run_job(str(job), str(tmp_path))["U"]
    assert np.abs(hist["false"]).max() > 0.0
    np.testing.assert_allclose(hist["true"], hist["false"], atol=1e-6 * np.abs(hist["false"]).max())


def test_settings_keys_are_parsed(tmp_path):
    from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings

    p = tmp_path / "simulation_settings.txt"
    p.write_text("[Simulation]\n[Type]\ntransient\n\n[Transient]\nenabled = true\nnonlinear = true\nscheme = hht\n"
                 "hht_alpha = -0.1\n", encoding="utf-8")
    s = parse_simulation_settings(str(p))
    assert s["transient"]["nonlinear"] is True
    assert s["transient"]["scheme"] == "hht"
    assert s["transient"]["hht_alpha"] == pytest.approx(-0.1)


def test_scheme_must_be_known():
    from onedfem.simulation_runner.transient.dynamic_simulation import TransientSimulationRunner

    assert TransientSimulationRunner.nonlinear_requested({"scheme": "hht"})
    assert not TransientSimulationRunner.nonlinear_requested({"scheme": "newmark"})
    with pytest.raises(ValueError, match="scheme"):
        TransientSimulationRunner.nonlinear_requested({"scheme": "central_difference"})

