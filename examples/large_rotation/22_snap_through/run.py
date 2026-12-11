"""Snap-through of Williams' toggle frame, traced by arc length.

Run from the repository root::

    python examples/large_rotation/22_snap_through/run.py

Two straight members, each spanning 12.943 in, meet at an apex 0.386 in above their clamped
ends (Williams 1964: E = 10.3e6 psi, A = 0.183 in², I = 9.0e-4 in⁴). A load at the apex pushes
it down. The frame stiffens at first, reaches a limit load, softens as the members buckle
into an S and pass through the chord, and stiffens again once the apex hangs below it.

Under load control Newton cannot pass the limit point: past it there is no nearby
equilibrium at a higher load. Arc length (``continuation_method = arc_length``,
``docs/u/U13_nonlinear_buckling.md``) controls the step along the path instead, so the load
can fall and rise again.

The reference is the extensible Kirchhoff rod with the same stiffnesses, solved by shooting
(``rod_load``): by symmetry each half carries half the load, and the apex keeps its slope
and stays on the axis. For a given apex deflection the root moment, the horizontal thrust
and the load are found so that the rod ends there. The members are modelled by corotational
Euler-Bernoulli elements, which share the rod's kinematics (no shear).

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import csv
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

E, A, I_Y = 10.3e6, 0.183, 9.0e-4             # psi, in², in⁴ (Williams 1964)
LH, H = 12.943, 0.386                          # half span and rise, in
P_REF = 100.0                                  # lb: the job's load at λ = 1
ELEMENT = "CorotationalEulerBernoulliBeamElement3D"
N_HALF = 16                                    # elements per member
MESHES = (2, 4, 8, 16)
RADIUS = 0.05                                  # arc length Δl (in, the displacement vector's units)
LOAD_CONTROL_STEPS = 25


# --------------------------------------------------------------------------- reference
def _rod_end(m0: float, thrust: float, P: float, n_out: int = 0):
    """Integrate one member from its clamp: ``x, z, θ, m`` along the reference length.

    The section force is constant, ``n = (thrust, −P/2)`` (no distributed load); the axial
    strain is ``n · t / EA`` and the curvature ``m / EI``."""
    from scipy.integrate import solve_ivp

    ell, alpha = np.hypot(LH, H), np.arctan2(H, LH)
    nx, nz = thrust, -0.5 * P

    def rhs(_s, y):
        _x, _z, th, m = y
        eps = (nx * np.cos(th) + nz * np.sin(th)) / (E * A)
        xp, zp = (1.0 + eps) * np.cos(th), (1.0 + eps) * np.sin(th)
        return [xp, zp, m / (E * I_Y), -(xp * nz - zp * nx)]

    t_eval = np.linspace(0.0, ell, n_out) if n_out else None
    r = solve_ivp(rhs, (0.0, ell), [-LH, 0.0, alpha, m0], rtol=1e-12, atol=1e-14, method="DOP853", t_eval=t_eval)
    return r.y


def rod_load(w: float, guess) -> np.ndarray:
    """``(m0, thrust, P)`` of the Kirchhoff rod whose apex has moved down by ``w``."""
    from scipy.optimize import fsolve

    alpha = np.arctan2(H, LH)

    def F(q):
        x, z, th, _m = _rod_end(*q)[:, -1]
        return [x / LH, (z - (H - w)) / H, th - alpha]

    q, _info, ier, msg = fsolve(F, guess, full_output=True, xtol=1e-13)
    if ier != 1:
        raise RuntimeError(f"shooting failed at w = {w}: {msg}")
    return q


def rod_path(w_max: float, n: int = 161) -> dict:
    """The rod's load against apex deflection, by continuation in ``w``; with its limit load."""
    from scipy.optimize import minimize_scalar

    ws = np.linspace(0.0, w_max, n)[1:]
    q, out = np.array([0.0, 0.0, 1.0]), []
    for w in ws:
        q = rod_load(w, q)
        out.append(q.copy())
    out = np.array(out)
    k = int(np.argmax(np.diff(out[:, 2]) < 0.0))   # the first load maximum
    guess = out[k]
    lim = minimize_scalar(lambda w: -rod_load(w, guess)[2], bounds=(ws[k - 1], ws[k + 1]), method="bounded",
                          options={"xatol": 1e-8})
    return {"w": [0.0] + ws.tolist(), "P": [0.0] + out[:, 2].tolist(), "q": out.tolist(),
            "limit_w": float(lim.x), "limit_P": float(-lim.fun)}


def rod_at(ws, path: dict) -> np.ndarray:
    """Rod loads at the deflections ``ws``, each started from the nearest point of ``path``."""
    grid = np.array(path["w"][1:])
    q = np.array(path["q"])
    return np.array([rod_load(w, q[int(np.argmin(np.abs(grid - w)))])[2] if w > 0 else 0.0 for w in ws])


# --------------------------------------------------------------------------- jobs
def write_job(job_dir: str, n_half: int, buckling: str) -> None:
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)
    ne = 2 * n_half
    x = np.linspace(-LH, LH, ne + 1)
    z = H * (1.0 - np.abs(x) / LH)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
      + "".join(f"{i} {xi:.15g} 0 {zi:.15g}\n" for i, (xi, zi) in enumerate(zip(x, z))))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {ELEMENT} 3 3 3 0 0 3 2\n" for e in range(ne)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {E / 2.6:.12g} 0.3 0.1\n" for e in range(ne)))
    # Out of the plane the section is made stiff enough not to matter (the frame is planar).
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]\n"
      + "".join(f"{e} {A:g} {2 * I_Y:g} {I_Y:g} {100 * I_Y:g} {2 * I_Y:g}\n" for e in range(ne)))
    rows = [(n, d) for n in (0, ne) for d in ("UX", "UY", "UZ", "RX", "RY", "RZ")]
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{k} {n} {d} 0.0 displacement\n" for k, (n, d) in enumerate(rows)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      f"0 0 {H:.15g} 0 0 {-P_REF:g} 0 0 0\n")
    w("simulation_settings.txt", "[Simulation]\n[Type]\nbuckling\n\n[Newton]\ntolerance = 1e-6\n"
      "relative_tolerance = 1e-9\nrelative_reference = external_force\nmax_iterations = 30\ntolerance_delta_u = 1e-8\n\n"
      "[Solver]\ntype = direct\ntolerance = 1e-12\n\n[Buckling]\nenabled = true\nnonlinear_buckling = true\n" + buckling)


def run(work: str, name: str, n_half: int, buckling: str) -> dict:
    """One nonlinear buckling job; the converged states and the summary."""
    from onedfem.workflow_orchestrator.run_job import process_job

    job = os.path.join(work, "jobs", name)
    write_job(job, n_half, buckling)
    res = os.path.join(work, "results", name)
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "diagnostics", "nonlinear_buckling_summary.json"), encoding="utf-8") as f:
        summary = json.load(f)
    path = os.path.join(res, "primary_results", "nonlinear_buckling_results", "continuation_displacements.csv")
    with open(path, newline="", encoding="utf-8") as f:
        rows = [[float(v) for v in r] for r in list(csv.reader(f))[1:]]
    d = np.array(rows)
    U = d[:, 2:].reshape(len(d), -1, 6)
    return {"lam": d[:, 1], "U": U, "summary": summary}


def arc_length(work: str, n_half: int, steps: int = 80) -> dict:
    out = run(work, f"arc_{n_half}", n_half,
              f"continuation_method = arc_length\narc_length_radius = {RADIUS:g}\nnum_increments = {steps}\n")
    if out["summary"].get("stop_reason") != "load_factor_reached":
        raise RuntimeError(f"arc length with {n_half} elements per member stopped: {out['summary']}")
    return out


def study(work: str) -> dict:
    path = rod_path(0.80)
    meshes = []
    for n_half in MESHES:
        r = arc_length(work, n_half)
        w = -r["U"][:, n_half, 2]
        keep = (w > 0.0) & (w <= 0.80)
        ref = rod_at(w[keep], path)
        P = P_REF * r["lam"][keep]
        meshes.append({"n_half": n_half, "w": w.tolist(), "P": (P_REF * r["lam"]).tolist(),
                       "worst_over_limit": float(np.abs(P - ref).max() / path["limit_P"]),
                       "steps": int(r["summary"]["increments_completed"]), "cuts": int(r["summary"]["arc_length_cuts"])})
        if n_half == N_HALF:
            main = r
    k = int(np.argmax(np.diff(main["lam"]) < 0.0))   # the last step before the load falls
    lc = run(work, "load_control", N_HALF, f"num_increments = {LOAD_CONTROL_STEPS}\n")
    w_lc = -lc["U"][:, N_HALF, 2]
    # Where the rod's load is back up to the limit load: between the two, load control has no state.
    rw, rP = np.array(path["w"]), np.array(path["P"])
    w_back = float(rw[(rw > path["limit_w"]) & (rP >= path["limit_P"])][0])
    states = [int(i) for i in np.searchsorted(-main["U"][:, N_HALF, 2], [0.1, 0.25, 0.4, 0.55, 0.7])]
    shapes = []
    for i in states:
        wi = float(-main["U"][i, N_HALF, 2])
        q = rod_at([wi], path)  # load only; the shape below integrates the same rod
        qq = rod_load(wi, np.array(path["q"])[int(np.argmin(np.abs(np.array(path["w"][1:]) - wi)))])
        y = _rod_end(*qq, n_out=41)
        shapes.append({"P": float(P_REF * main["lam"][i]), "w": wi, "rod_P": float(q[0]),
                       "nodes_x": (np.linspace(-LH, LH, 2 * N_HALF + 1) + main["U"][i, :, 0]).tolist(),
                       "nodes_z": (H * (1 - np.abs(np.linspace(-LH, LH, 2 * N_HALF + 1)) / LH)
                                   + main["U"][i, :, 2]).tolist(),
                       "rod_x": y[0].tolist(), "rod_z": y[1].tolist()})
    return {
        "reference": {"w": path["w"], "P": path["P"], "limit_w": path["limit_w"], "limit_P": path["limit_P"],
                      "w_back": w_back},
        "n_half": N_HALF, "radius": RADIUS,
        "arc": {"w": (-main["U"][:, N_HALF, 2]).tolist(), "P": (P_REF * main["lam"]).tolist(),
                "steps": int(main["summary"]["increments_completed"]),
                "max_P": float(P_REF * main["lam"][k]), "max_w": float(-main["U"][k, N_HALF, 2])},
        "load_control": {"w": w_lc.tolist(), "P": (P_REF * lc["lam"]).tolist(),
                         "completed": int(lc["summary"]["increments_completed"]),
                         "on_falling_branch": int(np.sum((w_lc > path["limit_w"] + 0.01) & (w_lc < w_back - 0.01))),
                         "jump": [float(w_lc[w_lc <= path["limit_w"]].max()), float(w_lc[w_lc >= w_back].min())],
                         "requested": int(lc["summary"]["increments_requested"])},
        "meshes": meshes, "shapes": shapes,
    }


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Converged steps are markers; the bent frame is drawn by its nodes (explicit nodal
    values, triangles); the rod by shooting is a labelled reference line."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    ref = s["reference"]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    ax.plot(ref["w"], ref["P"], color=fs.INK, lw=0.9, label="Kirchhoff rod by shooting (reference)")
    fs.solves(ax, s["arc"]["w"], s["arc"]["P"], color=fs.colour("", 0), label="arc length, 1d-fem")
    fs.solves(ax, s["load_control"]["w"], s["load_control"]["P"], color=fs.colour("", 1), marker="s",
              label="load control, 1d-fem (jumps over the falling branch)")
    ax.plot([ref["limit_w"]], [ref["limit_P"]], "D", mfc="white", mec=fs.INK, ms=7,
            label=f"limit load {ref['limit_P']:.2f} lb")
    ax.set(xlabel="apex deflection w (in)", ylabel="apex load P (lb)", ylim=(0, 110))
    fs.panel_title(ax, "Load against deflection", f"{2 * s['n_half']} corotational Euler-Bernoulli elements")
    ax.legend(loc="upper left", fontsize=6.5)

    ax = axes[1]
    for j, sh in enumerate(s["shapes"]):
        c = fs.colour("", j)
        ax.plot(sh["rod_x"], sh["rod_z"], color=fs.INK, lw=0.6)
        ax.plot(-np.array(sh["rod_x"]), sh["rod_z"], color=fs.INK, lw=0.6)
        ax.plot(sh["nodes_x"], sh["nodes_z"], "^", ls="none", ms=3.5, color=c,
                label=f"w = {sh['w']:.2f} in, P = {sh['P']:.1f} lb")
    ax.plot([-LH, 0, LH], [0, H, 0], color=fs.MUTED, lw=0.8, ls=":", label="unloaded frame")
    ax.plot([], [], color=fs.INK, lw=0.6, label="rod by shooting (reference)")
    ax.set(xlabel="x (in)", ylabel="z (in)")
    fs.panel_title(ax, "The frame along the path", "nodes of the 1d-fem job; vertical scale exaggerated")
    ax.set_ylim(-0.4, 0.75)
    ax.legend(loc="upper center", fontsize=6.5, ncol=2)

    ax = axes[2]
    n = np.array([2 * m["n_half"] for m in s["meshes"]], dtype=float)
    fs.solves(ax, n, [m["worst_over_limit"] for m in s["meshes"]], color=fs.colour("Euler-Bernoulli"),
              label="worst |P − P_rod| / P_limit along the path")
    ax.set(xscale="log", yscale="log", xticks=n, xlabel="elements", ylabel="relative load error")
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Mesh refinement", "one arc-length job per mesh, w up to 0.8 in")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "snap_through.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    rod = "extensible Kirchhoff rod by shooting, same stiffnesses (this example)"
    main = next(m for m in s["meshes"] if m["n_half"] == s["n_half"])
    ref = s["reference"]
    return [
        Check(f"Load along the whole path, {2 * main['n_half']} elements, worst |P − P_rod| / P_limit",
              main["worst_over_limit"], None, 3e-3, rod, "%", 100, 3),
        Check("Largest load among the arc-length steps against the limit load", s["arc"]["max_P"], ref["limit_P"],
              1e-3, rod, " lb", 1, 3),
        Check("Load-control states on the falling branch (load control jumps over it)",
              s["load_control"]["on_falling_branch"], None, 0, "the rod's falling branch", "", 1, 0),
    ]


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    logging.disable(logging.ERROR)
    try:
        summary = study(work_dir)
    finally:
        logging.disable(logging.NOTSET)
    record(summary, checks(summary))
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    if plot:
        figures(summary, out_dir)
    return summary


if __name__ == "__main__":
    s = main()
    r = s["reference"]
    print(f"rod limit load {r['limit_P']:.4f} lb at w = {r['limit_w']:.4f} in")
    print(f"arc length: {s['arc']['steps']} steps, largest step load {s['arc']['max_P']:.4f} lb")
    lc = s["load_control"]
    print(f"load control: {lc['completed']} of {lc['requested']} steps; jumps from w = {lc['jump'][0]:.3f} "
          f"to {lc['jump'][1]:.3f} in (falling branch to w = {r['w_back']:.3f} in)")
    for m in s["meshes"]:
        print(f"{2 * m['n_half']} elements: worst |P - P_rod| / P_limit {m['worst_over_limit']:.2e} "
              f"({m['steps']} steps, {m['cuts']} cuts)")
    enforce(s)
