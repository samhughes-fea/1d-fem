"""Crisfield arc length (``arc_length_step``) and the nonlinear buckling runner's arc-length path."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from onedfem.processing.common.nonlinear_equilibrium import ArcLengthSystem, arc_length_step  # noqa: E402


def _cubic(u):
    """``f(u) = u (u - 1)(u - 2) / 2``: limit points at ``u = 1 ∓ 1/√3``, ``f = ±1/(3√3)``."""
    return 0.5 * u * (u - 1.0) * (u - 2.0), 1.0 - 3.0 * u + 1.5 * u * u


def _trace(psi: float, radius: float, steps: int):
    def system(U, lam):
        f, df = _cubic(U[1])
        return ArcLengthSystem(K=np.array([[df]]), R=np.array([lam - f]), F_ref=np.array([1.0]), dofs=np.array([1]))

    U, lam, prev, out = np.zeros(2), 0.0, None, []
    for k in range(steps):
        r = arc_length_step(U_prev=U, load_factor_prev=lam, radius=radius, psi=psi, previous_increment=prev,
                            system=system, newton_tol=1e-12, newton_relative_tol=None, newton_tol_delta_u=1e-10,
                            newton_max_iter=20, load_increment_index=k + 1)
        assert r.converged
        dU, dlam = r.U_global - U, r.load_factor - lam
        assert float(dU @ dU) + psi ** 2 * dlam ** 2 == pytest.approx(radius ** 2, rel=1e-8)
        prev, U, lam = (dU, dlam), r.U_global, r.load_factor
        out.append((U[1], lam))
    return np.array(out)


@pytest.mark.parametrize("psi", [0.0, 1.0])
def test_arc_length_traces_both_limit_points_of_a_cubic(psi: float) -> None:
    path = _trace(psi, 0.05, 80)
    u, lam = path[:, 0], path[:, 1]
    assert np.abs(lam - _cubic(u)[0]).max() < 1e-12          # every point is in equilibrium
    assert np.all(np.diff(u) > 0.0)                          # it keeps going forward through both limits
    peak = 1.0 / (3.0 * np.sqrt(3.0))
    assert lam.max() > 0.95 * peak and lam.min() < -0.95 * peak
    assert u[-1] > 2.0 and lam[-1] > 0.0


def _toggle_job(job: Path, n_half: int, radius: float, steps: int) -> None:
    """Williams' toggle frame: two clamped members, span 2 x 12.943 in, rise 0.386 in, apex load."""
    E, A, Iy, Lh, h = 10.3e6, 0.183, 9.0e-4, 12.943, 0.386
    ne = 2 * n_half
    x = np.linspace(-Lh, Lh, ne + 1)
    z = h * (1.0 - np.abs(x) / Lh)
    job.mkdir(parents=True)
    el = "CorotationalEulerBernoulliBeamElement3D"
    files = {
        "grid.txt": "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(
            f"{i} {xi:.15g} 0 {zi:.15g}\n" for i, (xi, zi) in enumerate(zip(x, z))),
        "element.txt": "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
                       "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
                       + "".join(f"{e} {e} {e + 1} {el} 3 3 3 0 0 3 2\n" for e in range(ne)),
        "material.txt": "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
                        + "".join(f"{e} {E:g} {E / 2.6:.12g} 0.3 1\n" for e in range(ne)),
        "section.txt": "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]\n"
                       + "".join(f"{e} {A:g} {2 * Iy:g} {Iy:g} {Iy:g} {2 * Iy:g}\n" for e in range(ne)),
        "prescribed_displacement.txt": "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n" + "".join(
            f"{k} {n} {d} 0.0 displacement\n" for k, (n, d) in enumerate(
                (n, d) for n in (0, ne) for d in ("UX", "UY", "UZ", "RX", "RY", "RZ"))),
        "point_load.txt": f"[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n0 0 {h:.15g} 0 0 -100 0 0 0\n",
        "simulation_settings.txt": "[Simulation]\n[Type]\nbuckling\n\n[Newton]\ntolerance = 1e-6\n"
                                   "relative_tolerance = 1e-9\nrelative_reference = external_force\nmax_iterations = 30\n"
                                   "tolerance_delta_u = 1e-8\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
                                   "[Buckling]\nenabled = true\nnonlinear_buckling = true\ncontinuation_method = arc_length\n"
                                   f"arc_length_radius = {radius:g}\nnum_increments = {steps}\n",
    }
    for name, text in files.items():
        (job / name).write_text(text, encoding="utf-8")


@pytest.mark.integration
def test_arc_length_job_passes_the_limit_point_of_a_toggle(tmp_path: Path) -> None:
    from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory

    n_half = 4
    _toggle_job(tmp_path / "toggle", n_half, 0.1, 40)
    res = Path(setup_job_results_directory("pytest_arc_length_toggle"))
    process_job(str(tmp_path / "toggle"), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    summary = json.loads((res / "diagnostics" / "nonlinear_buckling_summary.json").read_text(encoding="utf-8"))
    assert summary["stop_reason"] == "load_factor_reached"
    d = np.loadtxt(res / "primary_results" / "nonlinear_buckling_results" / "continuation_displacements.csv",
                   delimiter=",", skiprows=1)
    lam, w = d[:, 1], d[:, 2 + 6 * n_half + 2]
    assert np.all(np.diff(w) < 0.0)                     # the apex keeps moving down
    k = int(np.argmax(lam[w > -0.386]))                 # the limit point lies above the chord
    assert 100.0 * lam[k] == pytest.approx(33.8, rel=0.03)
    assert lam[k + 1:].min() < lam[k] and lam[-1] >= 1.0
