"""Bars off the global x axis: straight bars point anywhere and meet at joints (space trusses).

``LinearBarElement3D`` has ``supports_rotated_frame``: its kernels run in the element's own
axes and ``framed_element`` rotates them, so a pin-jointed space truss is an ordinary job.
The references are statics (method of joints) and compatibility of the same truss.
"""

import logging
import os

import numpy as np
import pytest

from onedfem.pre_processing.element_library.element_factory import ElementFactory

E, A = 70e9, 2e-4


def _job(tmp_path, nodes, members, supports, loads):
    """A bar job: ``supports`` are fully held nodes; every other node has its rotations held."""
    job = tmp_path / "job"
    job.mkdir()

    def w(name, text):
        (job / name).write_text(text, encoding="utf-8")

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
      + "".join(f"{i} {x:.12g} {y:.12g} {z:.12g}\n" for i, (x, y, z) in enumerate(nodes)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {a} {b} LinearBarElement3D 1 1 1 1 1 1 1\n" for e, (a, b) in enumerate(members)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {E / 2.6:.8g} 0.3 2700\n" for e in range(len(members))))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]\n"
      + "".join(f"{e} {A:g} 0 1e-8 1e-8 2e-8\n" for e in range(len(members))))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      + "".join(" ".join(f"{v:.12g}" for v in (*nodes[n], *F)) + " 0 0 0\n" for n, F in loads))
    rows, i = [], 0
    for n in range(len(nodes)):
        for d in (("UX", "UY", "UZ", "RX", "RY", "RZ") if n in supports else ("RX", "RY", "RZ")):
            rows.append(f"{i} {n} {d} 0.0 displacement\n")
            i += 1
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(rows))
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n")
    return job


def _run(tmp_path, *args):
    from onedfem.workflow_orchestrator.run_job import process_job

    job = _job(tmp_path, *args)
    res = tmp_path / "results"
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(res / sub)
    level = logging.getLogger().level
    try:
        process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.getLogger().setLevel(level)
    assert not (res / "logs" / "traceback.log").is_file()
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1, usecols=1)
    N = [np.loadtxt(res / "secondary_results" / "gaussian" / "stress" / f"stress_elem_{e:06d}.csv", delimiter=",",
                    skiprows=1, ndmin=2)[0, 0] for e in range(len(args[1]))]
    return U.reshape(-1, 6), np.array(N)


def _statics(nodes, members, supports, loads):
    """Member forces (method of joints) and free-node displacements (compatibility) of a
    statically determinate pin-jointed truss."""
    X = np.asarray(nodes, dtype=float)
    free = [n for n in range(len(nodes)) if n not in supports]
    row = {n: 3 * k for k, n in enumerate(free)}
    C = np.zeros((3 * len(free), len(members)))
    F = np.zeros(3 * len(free))
    L = np.zeros(len(members))
    for e, (a, b) in enumerate(members):
        d = X[b] - X[a]
        L[e] = np.linalg.norm(d)
        for n, sign in ((a, 1.0), (b, -1.0)):
            if n in row:
                C[row[n]:row[n] + 3, e] += sign * d / L[e]      # a tension pulls each end toward the other
    for n, f in loads:
        F[row[n]:row[n] + 3] += f
    N = np.linalg.solve(C, -F)
    u = np.linalg.solve(-C.T, N * L / (E * A))                  # elongation = (u_b - u_a) . d / L
    return N, {n: u[row[n]:row[n] + 3] for n in free}


def test_bar_has_rotated_frames_but_no_curvature():
    assert ElementFactory.capability("LinearBarElement3D", "supports_rotated_frame", False)
    assert "LinearBarElement3D" not in ElementFactory.types_with("supports_element_frame")


def test_tripod_bars_carry_the_load_along_their_axes(tmp_path):
    # three bars from the ground to an apex: the apex moves as compatibility says, each bar in tension or
    # compression along its own axis
    nodes = [(1.0, 0.0, 0.0), (-0.5, 0.8, 0.0), (-0.4, -0.9, 0.0), (0.1, 0.05, 1.5)]
    members = [(0, 3), (1, 3), (2, 3)]
    loads = [(3, (400.0, -250.0, -2000.0))]
    U, N = _run(tmp_path, nodes, members, [0, 1, 2], loads)
    N_ref, u_ref = _statics(nodes, members, [0, 1, 2], loads)
    assert np.allclose(N, N_ref, rtol=1e-10)
    assert np.allclose(U[3, :3], u_ref[3], rtol=1e-10, atol=1e-15)


def test_space_truss_matches_the_method_of_joints(tmp_path):
    # a two-bay triangular boom: 3 root nodes held, 6 free nodes, 18 bars (determinate)
    r = 0.4
    tri = [(r * np.cos(a), r * np.sin(a)) for a in np.radians([90.0, 210.0, 330.0])]
    nodes = [(i * 1.0, y, z) for i in range(3) for (y, z) in tri]
    members = []
    for i in range(1, 3):
        for k in range(3):
            members += [(3 * (i - 1) + k, 3 * i + k), (3 * i + k, 3 * i + (k + 1) % 3),
                        (3 * (i - 1) + k, 3 * i + (k + 1) % 3)]
    loads = [(6, (0.0, 300.0, -1000.0)), (8, (200.0, 0.0, 0.0))]
    U, N = _run(tmp_path, nodes, members, [0, 1, 2], loads)
    N_ref, u_ref = _statics(nodes, members, [0, 1, 2], loads)
    assert np.allclose(N, N_ref, rtol=1e-9, atol=1e-6 * np.abs(N_ref).max())
    for n, u in u_ref.items():
        assert np.allclose(U[n, :3], u, rtol=1e-9, atol=1e-9 * np.abs(U).max())


def test_curved_bar_is_still_refused(tmp_path):
    with pytest.raises(ValueError, match="supports_element_frame"):
        from tests.test_precurvature_frame_types_only import _build

        _build("LinearBarElement3D", (0.0, 0.1, 0.0), tmp_path)
