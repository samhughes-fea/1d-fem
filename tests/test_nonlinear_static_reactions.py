"""Bug PP-008: the reactions of a nonlinear static job are its internal force at the held DOFs.

The runner wrote ``K U - F`` with ``K`` the converged tangent, which is not the internal force of
a nonlinear state: on a 2 m steel cantilever under a 500 N tip load (tip deflection 0.4 % of the
span) the root's axial reaction came out at -70 N where statics gives 0 (D10 PP-008).

Equations check: dead loads are in equilibrium with the reactions, so the root reaction is
minus the load and the root moment minus the load's moment about the root at the deformed tip.
Tolerance 1e-6 of the load: Newton's residual tolerance there is 1e-4 N absolute and 1e-6
relative to the first residual.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest

from onedfem.workflow_orchestrator.run_job import process_job

NEWTON = """[Simulation]
[Type]
static_nonlinear

[Newton]
tolerance = 1e-4
relative_tolerance = 1e-6
relative_reference = first_residual
max_iterations = 20

[Nonlinear]
num_increments = 2
"""

_RESULT_FOLDERS = ("element_stiffness_matrices", "element_force_vectors", "primary_results",
                   "secondary_results", "logs", "maps", "diagnostics")


def write_cantilever_job(job: Path, etype: str, *, n: int = 8, length: float = 2.0, point=(), line=(),
                         settings: str = NEWTON, axis=(1.0, 0.0, 0.0)) -> Path:
    """A steel cantilever along ``axis`` clamped at node 0, as job files: 1e-3 m^2, I_y 2e-7 m^4,
    I_z 8e-7 m^4, J 1e-7 m^4. ``point`` and ``line`` are rows of ``point_load.txt`` and
    ``distributed_load.txt`` (``x y z Fx Fy Fz Mx My Mz``)."""
    job.mkdir(parents=True, exist_ok=True)
    a = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    xyz = np.outer(np.linspace(0.0, length, n + 1), a)
    (job / "grid.txt").write_text("[Grid]\n[node_id] [x] [y] [z]\n"
                                  + "".join(f"{i} {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}\n" for i, p in enumerate(xyz)))
    (job / "element.txt").write_text(
        "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
        "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
        + "".join(f"{e} {e} {e + 1} {etype} 3 3 3 2 2 3 2\n" for e in range(n)))
    (job / "material.txt").write_text("[Material]\n[element_id] [E] [G] [nu] [rho]\n"
                                      + "".join(f"{e} 2.1e11 8.1e10 0.3 7850\n" for e in range(n)))
    (job / "section.txt").write_text(
        "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
        + "".join(f"{e} 1e-3 1e-6 2e-7 8e-7 1e-7 0.8333333333333334 0.0\n" for e in range(n)))
    rows = lambda table: "".join(" ".join(f"{float(v):.17g}" for v in r) + "\n" for r in table)
    (job / "point_load.txt").write_text("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
                                        + rows(point))
    if len(line):
        (job / "distributed_load.txt").write_text(
            "[Distributed load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n" + rows(line))
    (job / "prescribed_displacement.txt").write_text(
        "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n"
        + "".join(f"{i} 0 {d} 0.0 displacement #\n" for i, d in enumerate("UX UY UZ RX RY RZ".split())))
    (job / "simulation_settings.txt").write_text(settings)
    return job


def run_job_folder(job: Path, out: Path) -> Path:
    for sub in _RESULT_FOLDERS:
        os.makedirs(out / sub, exist_ok=True)
    process_job(str(job), str(out), {}, {}, force_serial=True, max_processes_per_job=1)
    return out


def read_vector(out: Path, name: str) -> np.ndarray:
    return np.loadtxt(out / "primary_results" / "global" / name, delimiter=",", skiprows=1)[:, -1]


def read_summary(out: Path) -> dict:
    head, row = (out / "primary_results" / "primary_summary.csv").read_text().splitlines()[:2]
    return dict(zip(head.split(","), row.split(",")))


@pytest.mark.parametrize("etype, exact_moment", [("CorotationalTimoshenkoBeamElement3D", True),
                                                 ("GEBTUnshearableBeamElement3D", True),
                                                 ("NonlinearEulerBernoulliBeamElement3D", False)])
def test_reactions_balance_a_tip_load(tmp_path, etype, exact_moment):
    """Root reactions of a cantilever under a 500 N tip load: (0, 500, 0) N and the load's moment
    about the root at the deformed tip. Before the fix the axial reaction was -70 N (TL EB),
    -69 N (corotational Timoshenko) and -53 N (GEBT). The total Lagrangian Euler-Bernoulli beam
    is a moderate-rotation theory that leaves the tip's axial shortening out of the moment arm, so
    its root moment is ``P L`` (1e-5 above the exact one here) and only its force is checked."""
    P, L = 500.0, 2.0
    out = run_job_folder(write_cantilever_job(tmp_path / "job", etype, point=[(L, 0, 0, 0, -P, 0, 0, 0, 0)]),
                         tmp_path / "out")
    assert read_summary(out)["newton_converged"] == "True"
    U = read_vector(out, "U_global.csv").reshape(-1, 6)
    R = read_vector(out, "R_global.csv")[:6]
    assert abs(U[-1, 1]) > 5e-3                       # a visibly nonlinear state
    tip = np.array([L, 0.0, 0.0]) + U[-1, :3]
    M = np.cross(tip, [0.0, -P, 0.0])
    np.testing.assert_allclose(R[:3], [0.0, P, 0.0], atol=1e-6 * P)
    if exact_moment:
        np.testing.assert_allclose(R[3:], -M, atol=1e-6 * P * L)


def test_reactions_balance_a_line_load(tmp_path):
    """Corotational Timoshenko cantilever under a line load in all six components: the root force
    is minus the load's resultant (the dead load does not turn), here 5, 20 and 40 N. Before the
    fix it was off by up to 1 N."""
    L = 2.0
    s = np.linspace(0.0, L, 5)
    q0, q1 = np.array([10.0, -20.0, 30.0, 1.0, 2.0, -3.0]), np.array([-5.0, 40.0, 10.0, -2.0, 1.0, 4.0])
    line = [(x, 0.0, 0.0, *(q0 + (q1 - q0) * x / L)) for x in s]
    out = run_job_folder(write_cantilever_job(tmp_path / "job", "CorotationalTimoshenkoBeamElement3D", line=line),
                         tmp_path / "out")
    R = read_vector(out, "R_global.csv")[:3]
    np.testing.assert_allclose(R, -0.5 * L * (q0 + q1)[:3], atol=1e-6 * 40.0)
