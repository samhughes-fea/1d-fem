"""A slender uniform cantilever for the linear dynamics examples (24, 25), with its exact modes.

The strip is aluminium, 1 m long, ``EI = 7 N m^2`` and ``rho A = 2.7 kg/m``, with a 0.3 mm
radius of gyration, so the Euler-Bernoulli beam (no rotary inertia) is the exact model of
it. It is clamped at ``x = 0``, a unit ``F_z`` acts at the tip, and the lag plane (``v``,
``theta_z``) is held at every node, so its bending modes are the flap modes.
"""

from __future__ import annotations

import os
import shutil
from typing import Tuple

import numpy as np
from scipy.optimize import brentq

L, E, RHO, A, I = 1.0, 70e9, 2700.0, 1e-3, 1e-10
N_EL = 40
ELEMENT = "LinearEulerBernoulliBeamElement3D"
ALPHA, BETA = 0.5, 2e-4                 # Rayleigh damping C = alpha M + beta K


def write_job(job_dir: str, settings: str, n: int = N_EL, I_x: float = 0.0, tip_load: bool = True) -> str:
    """Write the job; ``settings`` is the whole ``simulation_settings.txt``. ``I_x`` is the
    polar moment for the twist inertia (0: ``I_y + I_z``); ``tip_load = False`` leaves the
    point-load file empty."""
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {i * L / n:.12g} 0 0\n" for i in range(n + 1)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {ELEMENT} 3 4 4 0 0 3 2\n" for e in range(n)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {E / 2.6:.10g} 0.3 {RHO:g}\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]\n"
      + "".join(f"{e} {A:g} {I_x:g} {I:g} {I:g} {2 * I:g}\n" for e in range(n)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      + (f"{L:g} 0 0 0 0 1 0 0 0\n" if tip_load else ""))
    rows = [(0, d) for d in ("UX", "UY", "UZ", "RX", "RY", "RZ")]
    rows += [(i, d) for i in range(1, n + 1) for d in ("UY", "RZ")]
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{k} {i} {d} 0.0 displacement\n" for k, (i, d) in enumerate(rows)))
    w("simulation_settings.txt", settings)
    return job_dir


def run_job(job_dir: str, work: str) -> str:
    """Run a job with ``process_job``; return its results folder."""
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    return res


def natural_frequencies(n: int) -> np.ndarray:
    """Exact flap frequencies (rad/s), from ``1 + cos(bL) cosh(bL) = 0`` written as
    ``cos(bL) + sech(bL) = 0`` so that it stays finite."""
    roots = [brentq(lambda x: np.cos(x) + 2 * np.exp(-x) / (1 + np.exp(-2 * x)),
                    (k - 0.5) * np.pi - 0.5, (k - 0.5) * np.pi + 0.5) for k in range(1, n + 1)]
    return np.array(roots) ** 2 * np.sqrt(E * I / (RHO * A * L ** 4))


def tip_participation() -> float:
    """``phi_n(L)^2`` of every mass-normalised cantilever mode, ``4 / (rho A L)``."""
    return 4.0 / (RHO * A * L)


def rayleigh_ratios(wn: np.ndarray) -> np.ndarray:
    """Modal damping ratios of ``C = alpha M + beta K``."""
    return ALPHA / (2 * wn) + BETA * wn / 2


def tip_dof(n: int = N_EL) -> Tuple[int, int]:
    """``(node, component)`` of the tip deflection ``w``."""
    return n, 2
