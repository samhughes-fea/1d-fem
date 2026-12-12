"""A curved element's Gauss points: its straight sub-elements' points, acting on its own DOFs (PP-002).

A curved element (a framed type with ``precurvature.txt``) integrates a chain of straight
sub-elements. Its stiffness object carries their Gauss points, mapped to its ``xi`` and to
its global DOFs, so the Gauss-point strain, stress and energy files, the section forces and
the ply checks all see it.
"""

from __future__ import annotations

import csv
import glob
import logging
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from examples._shared import thin_walled_jobs as common  # noqa: E402

CFRP = common.Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
B, H, L, N_EL, P, K = 0.6, 0.3, 6.0, 2, 20e3, 1e-3


def _section():
    cap = [(1, a, 0.5e-3) for a in (45, -45, 0, 0, 0, 0, -45, 45)]
    web = [(1, a, 0.5e-3) for a in (45, -45, -45, 45)]
    return common.SectionSpec(
        points={1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
        walls=[(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 1), (4, 4, 1, 2)], materials={1: CFRP},
        laminates={1: cap, 2: web})


def _run(tmp_path, name, n_el, k_y0=0.0):
    """Gauss-point ``x`` and section forces ``[N, Vy, Vz, T, My, Mz]`` of a tip-loaded cantilever."""
    from onedfem.workflow_orchestrator.run_job import process_job

    spec = common.CantileverSpec(L, n_el, "LinearTimoshenkoBeamElement3D", _section(), [0, 0, P, 0, 0, 0])
    job = os.path.join(str(tmp_path), "jobs", name)
    common.write_job(job, spec)
    common.write_supports(job, spec)
    if k_y0:
        with open(os.path.join(job, "precurvature.txt"), "w", encoding="utf-8") as f:
            f.write("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n"
                    + "".join(f"{e} 0.0 {k_y0} 0.0\n" for e in range(n_el)))
    res = common.results_dir(os.path.join(str(tmp_path), "results", name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    forces = []
    for path in sorted(glob.glob(os.path.join(res, "secondary_results", "gaussian", "stress", "stress_elem_*.csv"))):
        with open(path, newline="", encoding="utf-8") as f:
            forces += [[float(v) for v in row] for row in csv.reader(r for r in f if not r.startswith("#"))
                       if row and row[0] != "N"]
    return np.array(forces)


@pytest.mark.slow
def test_curved_gauss_point_section_forces_match_a_straight_twin(tmp_path):
    from onedfem.pre_processing.element_library.framed_element import DEFAULT_SUB_ELEMENTS

    m = DEFAULT_SUB_ELEMENTS
    curved = _run(tmp_path, "curved", N_EL, k_y0=K)
    # the straight twin: one element per sub-element, so the Gauss points are the same
    straight = _run(tmp_path, "straight", N_EL * m)
    assert curved.shape == straight.shape and curved.shape[0] >= N_EL * m
    # the tip force: shear P throughout, moment P (L - x) at each sub-element's point;
    # k L = 0.006 turns them by at most that much
    np.testing.assert_allclose(curved[:, 2], P, rtol=1e-4)
    np.testing.assert_allclose(curved[:, 4], straight[:, 4], rtol=1e-3)
    np.testing.assert_allclose(curved[:, 0], 0.0, atol=P * K * L)
