"""Prebend and presweep from ``precurvature.txt`` on a corotational job.

References:

- A ``static_nonlinear`` job of corotational Timoshenko elements with a prebend and a
  presweep, under a small tip load, gives the displacements of the same job run as
  ``static`` with the linear Timoshenko element: both take the arc as geometry (stress-free
  at rest), with the Winkler section.
"""

from __future__ import annotations

import csv
import logging
import os
import shutil
from pathlib import Path

import numpy as np

from onedfem.workflow_orchestrator.run_job import process_job

_N_EL = 4
_K = (0.1, 0.3, -0.2)          # k_x0 (pretwist), k_y0 (prebend), k_z0 (presweep), 1/m

_NONLINEAR = (
    "[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-6\nrelative_tolerance = 1e-6\n"
    "relative_reference = first_residual\nmax_iterations = 20\ntolerance_delta_u = 1e-14\n\n"
    "[Solver]\ntype = direct\ntolerance = 1e-12\n\n[Nonlinear]\nnum_increments = 1\nline_search = false\n"
)
_LINEAR = "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n"


def _write_job(job_dir: Path, etype: str, settings: str) -> None:
    job_dir.mkdir(parents=True)
    x = np.linspace(0.0, 2.0, _N_EL + 1)
    (job_dir / "grid.txt").write_text(
        "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {xi:.12g} 0.0 0.0\n" for i, xi in enumerate(x)),
        encoding="utf-8")
    (job_dir / "element.txt").write_text(
        "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
        "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
        + "".join(f"{e} {e} {e + 1} {etype} 2 2 2 1 1 2 2\n" for e in range(_N_EL)),
        encoding="utf-8")
    (job_dir / "material.txt").write_text(
        "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
        + "".join(f"{e} 7.0e+10 2.6e+10 0.3 2700\n" for e in range(_N_EL)), encoding="utf-8")
    b, h = 0.08, 0.04
    (job_dir / "section.txt").write_text(
        "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
        + "".join(f"{e} {b * h:.6e} {b * h * (b * b + h * h) / 12:.6e} {b * h**3 / 12:.6e} {h * b**3 / 12:.6e} "
                  f"{0.196 * b * h**3:.6e} 0.833333 0.0\n" for e in range(_N_EL)), encoding="utf-8")
    (job_dir / "precurvature.txt").write_text(
        "[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n"
        + "".join(f"{e} {_K[0]} {_K[1]} {_K[2]}\n" for e in range(_N_EL)), encoding="utf-8")
    (job_dir / "prescribed_displacement.txt").write_text(
        "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
        + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))),
        encoding="utf-8")
    (job_dir / "point_load.txt").write_text(
        "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
        f"{x[-1]:.12g} 0.0 0.0 0.2 -0.3 0.5 0.04 0.0 -0.02\n", encoding="utf-8")
    (job_dir / "simulation_settings.txt").write_text(settings, encoding="utf-8")


def _run(tmp_path: Path, etype: str, settings: str) -> np.ndarray:
    job = tmp_path / "jobs" / etype
    _write_job(job, etype, settings)
    res = tmp_path / "res" / etype
    if res.exists():
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(res / sub)
    logging.getLogger().setLevel(logging.WARNING)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    with open(res / "primary_results" / "global" / "U_global.csv", newline="", encoding="utf-8") as f:
        return np.array([float(r[1]) for r in list(csv.reader(f))[1:]])


def test_prebent_swept_corotational_job_at_small_load_is_the_linear_curved_job(tmp_path):
    lin = _run(tmp_path, "LinearTimoshenkoBeamElement3D", _LINEAR)
    cr = _run(tmp_path, "CorotationalTimoshenkoBeamElement3D", _NONLINEAR)
    assert np.abs(lin).max() > 0.0
    np.testing.assert_allclose(cr, lin, rtol=0.0, atol=1e-4 * np.abs(lin).max())
