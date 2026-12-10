"""A pin-jointed space truss of bars, against the method of joints.

Run from the repository root::

    python examples/beam_theory/15_space_truss/run.py

A four-bay boom of triangular cross-section (three longerons, a batten triangle and three
diagonals per bay, 36 pultruded CFRP tubes) is held at its three root joints and loaded at
the tip: a transverse force at one tip joint and a pair of forces that twist the tip
triangle. It is statically determinate (36 bars, 12 free joints, 36 equations), so:

1. **Member forces** come from equilibrium alone, the method of joints: one 3 x 3
   balance per joint, assembled and solved here.
2. **Joint displacements** come from compatibility: the elongation ``N L / EA`` of every
   bar equals the change of its length.
3. **Tip deflection** by virtual work, ``delta = sum N n L / EA`` with ``n`` the forces of a
   unit load at the tip joint, as a third, independent route to one number.

1d-fem models each tube as a ``LinearBarElement3D`` (axial and torsion only) pointing
along its own axis; the joints carry no moment, so the three rotations of every node are
held. The member force is ``N_axial`` in the secondary Gauss stress files.

Writes the job to ``jobs/`` and results to ``results/`` (not tracked), ``summary.json``
next to this file and the figure in ``figures/``.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402

# pultruded CFRP tubes, 40 x 3 mm: only the axial modulus and the area enter a pin-jointed truss
E_X, RHO = 120e9, 1550.0
D_OUT, T_WALL = 0.040, 0.003
AREA = np.pi * (D_OUT ** 2 - (D_OUT - 2 * T_WALL) ** 2) / 4
J_T = np.pi * (D_OUT ** 4 - (D_OUT - 2 * T_WALL) ** 4) / 32
BAYS, BAY, SIDE = 4, 1.0, 0.6
P_TIP, P_TWIST = 4e3, 1.5e3                    # tip transverse force and the twisting pair (N)


def geometry():
    """Joints ``(x, y, z)`` and members ``(a, b, kind)``; joints ``0, 1, 2`` are the root."""
    r = SIDE / np.sqrt(3.0)
    tri = [(r * np.cos(a), r * np.sin(a)) for a in np.radians([90.0, 210.0, 330.0])]
    nodes = [(i * BAY, y, z) for i in range(BAYS + 1) for (y, z) in tri]
    members = []
    for i in range(1, BAYS + 1):
        for k in range(3):
            members.append((3 * (i - 1) + k, 3 * i + k, "longeron"))
            members.append((3 * i + k, 3 * i + (k + 1) % 3, "batten"))
            members.append((3 * (i - 1) + k, 3 * i + (k + 1) % 3, "diagonal"))
    return nodes, members


def loads(nodes):
    """``[(joint, (Fx, Fy, Fz))]``: a downward force at the top tip joint, and a pair on the
    two lower tip joints, along +z and -z, that twists the tip triangle."""
    t = 3 * BAYS
    return [(t, (0.0, 0.0, -P_TIP)), (t + 1, (0.0, 0.0, P_TWIST)), (t + 2, (0.0, 0.0, -P_TWIST))]


def method_of_joints(nodes, members, applied):
    """Member forces (tension positive) from joint equilibrium, joint displacements from
    compatibility, and the equilibrium matrix ``C`` (free-joint equations x members)."""
    X = np.asarray(nodes, dtype=float)
    free = list(range(3, len(nodes)))
    row = {n: 3 * k for k, n in enumerate(free)}
    C = np.zeros((3 * len(free), len(members)))
    L = np.zeros(len(members))
    for e, (a, b, _) in enumerate(members):
        d = X[b] - X[a]
        L[e] = np.linalg.norm(d)
        for n, sign in ((a, 1.0), (b, -1.0)):
            if n in row:
                C[row[n]:row[n] + 3, e] += sign * d / L[e]   # a tension pulls each end toward the other
    F = np.zeros(3 * len(free))
    for n, f in applied:
        F[row[n]:row[n] + 3] += f
    N = np.linalg.solve(C, -F)
    u = np.linalg.solve(-C.T, N * L / (E_X * AREA))           # elongation = (u_b - u_a) . d / L
    U = np.zeros((len(nodes), 3))
    for n in free:
        U[n] = u[row[n]:row[n] + 3]
    return N, U, L, C, row


def virtual_work_tip(nodes, members, N, L, direction=(0.0, 0.0, -1.0)):
    """Tip-joint displacement along ``direction`` by virtual work, ``sum N n L / EA``."""
    n_unit = method_of_joints(nodes, members, [(3 * BAYS, tuple(direction))])[0]
    return float(np.sum(N * n_unit * L) / (E_X * AREA))


def write_job(job_dir, nodes, members, applied):
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
      + "".join(f"{i} {x:.12g} {y:.12g} {z:.12g}\n" for i, (x, y, z) in enumerate(nodes)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {a} {b} LinearBarElement3D 1 1 1 1 1 1 1\n" for e, (a, b, _) in enumerate(members)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E_X:g} 4.5e9 0.3 {RHO:g}\n" for e in range(len(members))))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]\n"
      + "".join(f"{e} {AREA:.10g} 0 {J_T / 2:.10g} {J_T / 2:.10g} {J_T:.10g}\n" for e in range(len(members))))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      + "".join(" ".join(f"{v:.12g}" for v in (*nodes[n], *f)) + " 0 0 0\n" for n, f in applied))
    rows = []
    for n in range(len(nodes)):
        for d in (("UX", "UY", "UZ", "RX", "RY", "RZ") if n < 3 else ("RX", "RY", "RZ")):
            rows.append(f"{len(rows)} {n} {d} 0.0 displacement\n")
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(rows))
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n")
    return job_dir


def run_job(work, nodes, members, applied):
    from onedfem.workflow_orchestrator.run_job import process_job

    job = write_job(os.path.join(work, "jobs", "space_truss"), nodes, members, applied)
    res = os.path.join(work, "results", "space_truss")
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    if os.path.isfile(os.path.join(res, "logs", "traceback.log")):
        raise RuntimeError("the space truss job failed; see its logs/traceback.log")
    U = np.loadtxt(os.path.join(res, "primary_results", "global", "U_global.csv"), delimiter=",", skiprows=1,
                   usecols=1).reshape(len(nodes), 6)[:, :3]
    stress = os.path.join(res, "secondary_results", "gaussian", "stress")
    N = np.array([np.loadtxt(os.path.join(stress, f"stress_elem_{e:06d}.csv"), delimiter=",", skiprows=1,
                             ndmin=2)[0, 0] for e in range(len(members))])
    return U, N


def figures(s: dict, nodes, members, out_dir: str) -> None:
    """The truss with each bar coloured by its force (constant along a bar), the joints of the
    deformed truss as triangles, and the 1d-fem force of every bar against the method of joints."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt
    from matplotlib import cm, colors

    X = np.asarray(nodes)
    N = np.array(s["fe_force"]) / 1e3
    U = np.array(s["fe_displacement"])
    lim = np.abs(N).max()
    norm = colors.TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim)
    cmap = plt.get_cmap("RdBu_r")
    fig = plt.figure(figsize=(14, 5.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1])
    ax = fig.add_subplot(gs[0], projection="3d")
    scale = 0.25 * BAY / np.abs(U).max()
    for e, (a, b, _) in enumerate(members):
        ax.plot(*X[[a, b]].T, color=cmap(norm(N[e])), lw=2.2)
    Xd = X + scale * U
    for a, b, _ in members:
        ax.plot(*Xd[[a, b]].T, color=fs.MUTED, lw=0.5, ls=":")
    ax.plot(*Xd[3:].T, "^", ls="none", color=fs.INK, ms=4, label=f"joints of the deformed truss (× {scale:.0f})")
    ax.plot(*X[:3].T, "s", ls="none", color=fs.INK, ms=6, label="held root joints")
    for n, f in s["loads"]:
        f = np.array(f) / max(P_TIP, P_TWIST) * 0.35
        ax.quiver(*X[n], *f, color=fs.colour("GBT"), lw=1.4, arrow_length_ratio=0.25)
    ax.set(xlabel="x (m)", yticks=[-0.3, 0.0, 0.3], zticks=[-0.3, 0.0, 0.3])
    ax.set_ylabel("y (m)", labelpad=8)
    ax.set_zlabel("z (m)", labelpad=4)
    ax.set_box_aspect((BAYS * BAY, SIDE * 1.2, SIDE * 1.2))
    ax.view_init(elev=22, azim=-60)
    fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, shrink=0.5, pad=0.0, orientation="horizontal", location="bottom",
                 label="bar force N (kN), tension positive")
    ax.legend(loc="upper left", fontsize=7)
    ax.set_title("Four-bay CFRP boom, 36 bars", loc="left", fontsize=10)
    ax = fig.add_subplot(gs[1])
    ref = np.array(s["joints_force"]) / 1e3
    kinds = [k for _, _, k in members]
    for kind, c in (("longeron", fs.colour("Timoshenko")), ("batten", fs.colour("Benscoter")),
                    ("diagonal", fs.colour("GBT"))):
        idx = [e for e, k in enumerate(kinds) if k == kind]
        fs.reference(ax, idx, ref[idx], label=None, ms=8)
        fs.solves(ax, idx, N[idx], color=c, label=f"{kind}s, 1d-fem")
    fs.reference(ax, [], [], label="method of joints", ms=8)
    ax.axhline(0, color=fs.MUTED, lw=0.6)
    ax.set(xlabel="bar number (bay by bay)", ylabel="bar force N (kN)")
    fs.panel_title(ax, "Every bar against the method of joints",
                   f"largest difference {s['force_difference'] * 100:.1e} % of the largest force")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "space_truss.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    return [
        Check("Bar forces, largest |difference| / largest |N|", s["force_difference"], None, 1e-9,
              "method of joints (statics alone)", "%", 100, 2),
        Check("Joint displacements, largest |difference| / largest |u|", s["displacement_difference"], None, 1e-9,
              "compatibility, N L / EA", "%", 100, 2),
        Check("Tip joint deflection along −z", s["tip_deflection"], s["tip_deflection_virtual_work"], 1e-9,
              "virtual work, Σ N n L / EA", "mm", 1e3, 4),
    ]


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    nodes, members = geometry()
    applied = loads(nodes)
    N_ref, U_ref, L, _, _ = method_of_joints(nodes, members, applied)
    logging.disable(logging.WARNING)
    try:
        U, N = run_job(work_dir, nodes, members, applied)
    finally:
        logging.disable(logging.NOTSET)
    tip = 3 * BAYS
    s = {"bars": len(members), "free_joints": len(nodes) - 3, "area_m2": AREA, "E_x": E_X,
         "loads": [[n, list(f)] for n, f in applied],
         "fe_force": N.tolist(), "joints_force": N_ref.tolist(), "fe_displacement": U.tolist(),
         "force_difference": float(np.abs(N - N_ref).max() / np.abs(N_ref).max()),
         "displacement_difference": float(np.abs(U - U_ref).max() / np.abs(U_ref).max()),
         "tip_deflection": float(-U[tip, 2]),
         "tip_deflection_virtual_work": virtual_work_tip(nodes, members, N_ref, L),
         "largest_tension": float(N_ref.max()), "largest_compression": float(N_ref.min()),
         "zero_force_bars": int(np.sum(np.abs(N_ref) < 1e-9 * np.abs(N_ref).max()))}
    record(s, checks(s))
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(s, f, indent=1)
    if plot:
        figures(s, nodes, members, out_dir)
    return s


if __name__ == "__main__":
    out = main()
    print(f"tip deflection {out['tip_deflection'] * 1e3:.4f} mm (virtual work "
          f"{out['tip_deflection_virtual_work'] * 1e3:.4f} mm); largest tension {out['largest_tension']:.1f} N, "
          f"compression {out['largest_compression']:.1f} N; {out['zero_force_bars']} zero-force bars")
    enforce(out)
