"""The corotational beams on the 45-degree bend cantilever (V25).

Kind of check: published study. A cantilever bent in plan to a 45-degree arc of radius 100, of
unit square section (``E = 1e7``, ``G = 5e6``, ``I = 1/12``, ``J = 1/6``), carries a tip force
of 300 and 600 normal to its plane (Bathe and Bolourchi 1979). It bends and twists out of its
plane through large rotations, on a mesh of straight elements along the arc.

The reference is the converged geometrically exact (Simo-Reissner) solution by shooting of
Surmont and Coache (arXiv 2412.09146, 2024), Table 8, given to 0.01. Thirty-two elements are
within 0.02 of 64, and 64 elements give the reference to its last digit, so the tolerance is
0.05 on each coordinate of the tip (docs/v/V25_bend45_cantilever.md).
"""

from __future__ import annotations

import csv
import math

import numpy as np
import pytest

R, E, G, I, J = 100.0, 1e7, 5e6, 1 / 12, 1 / 6

#: tip positions (x, y, z) by load: the shooting solution, arXiv 2412.09146 Table 8
REFERENCE = {300.0: (22.24, 58.78, 40.19), 600.0: (15.68, 47.15, 53.47)}
TOL = 0.05


def _tip(root, element: str, force: float, elements: int = 32, steps: int = 6):
    from onedfem.workflow_orchestrator.run_job import process_job

    job, res = root / "job", root / "results"
    job.mkdir(parents=True)

    def w(name, text):
        (job / name).write_text(text, encoding="utf-8")

    phi = [math.pi / 4 * i / elements for i in range(elements + 1)]
    points = [(R * (1 - math.cos(p)), R * math.sin(p)) for p in phi]
    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {x:.15g} {y:.15g} 0\n" for i, (x, y) in enumerate(points)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {element} 2 2 2 1 1 2 2\n" for e in range(elements)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n" + "".join(f"{e} {E:g} {G:g} 0 1\n" for e in range(elements)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} 1 {2 * I:.12g} {I:.12g} {I:.12g} {J:.12g} {5 / 6:.12g} 0\n" for e in range(elements)))
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))))
    x, y = points[-1]
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      f"{x:.15g} {y:.15g} 0 0 0 {force:g} 0 0 0\n")
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-9\n"
      "relative_tolerance = 1e-10\nrelative_reference = first_residual\nmax_iterations = 60\n\n"
      f"[Solver]\ntype = direct\ntolerance = 1e-12\n\n[Nonlinear]\nnum_increments = {steps}\nline_search = false\n")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
    tip = U.reshape(elements + 1, -1)[-1]
    with open(next(res.rglob("primary_summary.csv")), newline="") as f:
        status = next(csv.DictReader(f)).get("result_status")
    return np.array([x + tip[0], y + tip[1], tip[2]]), status


@pytest.mark.parametrize("element", ["CorotationalTimoshenkoBeamElement3D", "CorotationalEulerBernoulliBeamElement3D"])
@pytest.mark.parametrize("force", sorted(REFERENCE))
def test_corotational_beams_follow_the_bend(tmp_path, element, force):
    tip, status = _tip(tmp_path, element, force)
    assert status == "converged"
    np.testing.assert_allclose(tip, REFERENCE[force], atol=TOL)
