"""Nonlinear transient dynamics: a beam that swings through large rotations, and a tip load
that is suddenly applied and rings down to the large-deflection static shape.

Run from the repository root::

    python examples/dynamics/10_nonlinear_dynamics/run.py

Two jobs of ``CorotationalTimoshenkoBeamElement3D`` elements with ``[Transient] nonlinear = true``
(HHT-alpha with Newton per step on the element internal forces):

1. **Swinging beam.** A stiff aluminium beam pinned at its root (free to turn about ``y``) is
   released from horizontal under its own weight. The reference is the rigid compound pendulum,
   ``phi'' = (3 g / 2 L) cos phi`` with ``phi`` the angle below horizontal, solved by an ODE
   integrator; the beam is stiff enough (first bending frequency about 16 Hz against a swing of
   about 2 s) that its elastic deflection is a small correction. A linear transient of the same
   job is shown alongside: about the reference configuration the beam can only shear its nodes
   downward, so it falls without bound.
2. **Suddenly applied tip load.** A cantilever gets a tip force ``P L^2 / EI = 1`` at ``t = 0``
   and keeps it, with light Rayleigh damping. It rings down to the static elastica (Bisshopp and
   Drucker 1945: ``0.30172 L`` down and ``0.05643 L`` back); the linear transient rings down to
   ``P L^3 / 3 EI = L / 3`` with no shortening.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and the figure and
``summary.json`` next to this file (figures in ``figures/``).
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

ELEMENT = "CorotationalTimoshenkoBeamElement3D"
G_ACC = 9.81

# swinging beam: aluminium, 20 mm square, 1 m
SW = dict(L=1.0, b=0.02, E=70e9, rho=2700.0, n_el=16, dt=0.005, end=2.4, hht_alpha=-0.05)
# step-loaded cantilever: slender, P L^2 / EI = 1
ST = dict(L=1.0, b=0.01, h=0.02, E=70e9, rho=2700.0, n_el=16, dt=2e-3, end=1.0, k=1.0,
          zeta=0.1, hht_alpha=-0.05)


def _write(job_dir: str, files: dict) -> str:
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)
    for name, text in files.items():
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)
    return job_dir


def _beam_files(L, n, E, rho, A, Iy, Iz, J, loads, fixed, transient):
    fixed_rows = "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(fixed))
    return {
        "grid.txt": "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {i * L / n:.12g} 0 0\n" for i in range(n + 1)),
        "element.txt": "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
        "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
        + "".join(f"{e} {e} {e + 1} {ELEMENT} 2 2 2 1 1 2 2\n" for e in range(n)),
        "material.txt": "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
        + "".join(f"{e} {E:g} {E / 2.6:.10g} 0.3 {rho:g}\n" for e in range(n)),
        "section.txt": "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]\n"
        + "".join(f"{e} {A:.10g} 0 {Iy:.10g} {Iz:.10g} {J:.10g}\n" for e in range(n)),
        "point_load.txt": "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
        + "".join(f"{x:.12g} 0 0 0 0 {fz:.12g} 0 0 0\n" for x, fz in loads),
        "prescribed_displacement.txt": "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n" + fixed_rows,
        "simulation_settings.txt": "[Simulation]\n[Type]\ntransient\n\n"
        "[Newton]\ntolerance = 1e-9\nrelative_tolerance = 1e-7\nmax_iterations = 30\ntolerance_delta_u = 1e-10\n\n"
        "[Transient]\nenabled = true\n" + "".join(f"{k} = {v}\n" for k, v in transient.items()),
    }


def swing_job(job_dir: str, nonlinear: bool, **override) -> str:
    """The swinging beam; ``override`` replaces entries of ``SW``."""
    p = {**SW, **override}
    L, n, b = p["L"], p["n_el"], p["b"]
    A, I = b * b, b ** 4 / 12
    w = p["rho"] * A * L * G_ACC / n             # weight of one element, half to each of its nodes
    loads = [(i * L / n, -w * (0.5 if i in (0, n) else 1.0)) for i in range(n + 1)]
    tr = {"time_step": p["dt"], "end_time": p["end"]}
    if nonlinear:
        tr.update(nonlinear="true", scheme="hht", hht_alpha=p["hht_alpha"])
    # pinned about y at the root: UX UY UZ RX RZ held, RY free
    return _write(job_dir, _beam_files(L, n, p["E"], p["rho"], A, I, I, 0.1406 * b ** 4, loads,
                                       ("UX", "UY", "UZ", "RX", "RZ"), tr))


def step_job(job_dir: str, nonlinear: bool, follower: bool = False, **override) -> str:
    """The step-loaded cantilever; ``override`` replaces entries of ``ST``. ``follower`` puts the
    tip force in ``follower_load.txt`` (it then stays normal to the tip)."""
    p = {**ST, **override}
    L, n, b, h = p["L"], p["n_el"], p["b"], p["h"]
    A, Iy, Iz = b * h, b * h ** 3 / 12, h * b ** 3 / 12
    EI = p["E"] * Iy
    P = p["k"] * EI / L ** 2
    # Rayleigh damping, zeta at the first bending frequency through the mass term
    w1 = 1.8751 ** 2 * np.sqrt(EI / (p["rho"] * A * L ** 4))
    tr = {"time_step": p["dt"], "end_time": p["end"], "rayleigh_alpha": f"{2 * p['zeta'] * w1:.10g}"}
    if nonlinear:
        tr.update(nonlinear="true", scheme="hht", hht_alpha=p["hht_alpha"])
    files = _beam_files(L, n, p["E"], p["rho"], A, Iy, Iz, 0.229 * h * b ** 3, [] if follower else [(L, -P)],
                        ("UX", "UY", "UZ", "RX", "RY", "RZ"), tr)
    if follower:
        files["follower_load.txt"] = f"[Follower load]\n{L:g} 0 0 0 0 {-P:.12g} 0 0 0\n"
    return _write(job_dir, files)


def run_job(job_dir: str, work: str) -> dict:
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    tb = os.path.join(res, "logs", "traceback.log")
    if os.path.exists(tb):
        with open(tb, encoding="utf-8") as f:
            text = f.read()
        if text.strip():
            raise RuntimeError(text)
    out = os.path.join(res, "primary_results", "dynamic_results")
    name = os.path.basename(job_dir)
    r = {"t": np.loadtxt(os.path.join(out, f"{name}_time.txt"), ndmin=1),
         "U": np.loadtxt(os.path.join(out, f"{name}_displacements.txt"), ndmin=2)}
    e = os.path.join(out, f"{name}_energy.csv")
    if os.path.exists(e):
        r["energy"] = np.loadtxt(e, delimiter=",", skiprows=1, ndmin=2)
        r["newton"] = np.loadtxt(os.path.join(out, f"{name}_newton.csv"), delimiter=",", skiprows=1, ndmin=2)
    return r


def rigid_pendulum(t: np.ndarray, L: float) -> np.ndarray:
    """Angle below horizontal of a rigid rod pinned at one end, released from horizontal."""
    from scipy.integrate import solve_ivp

    sol = solve_ivp(lambda _, q: [q[1], 1.5 * G_ACC / L * np.cos(q[0])], (0.0, float(t[-1])), [0.0, 0.0],
                    t_eval=t, rtol=1e-11, atol=1e-12)
    return sol.y[0]


BD = (0.05643, 0.30172)      # Bisshopp and Drucker: tip shortening and deflection / L at P L^2 / EI = 1


def _tip(r: dict, n_el: int) -> np.ndarray:
    dpn = r["U"].shape[1] // (n_el + 1)
    return r["U"][:, n_el * dpn: n_el * dpn + 6]


def _swing_angle(r: dict) -> np.ndarray:
    """Chord angle of the tip below horizontal, from the tip node's displacement."""
    tip = _tip(r, SW["n_el"])
    return np.unwrap(np.arctan2(-tip[:, 2], SW["L"] + tip[:, 0]))


def checks(summary: dict) -> list:
    """The example's checks against its references (V19)."""
    sw, st = summary["swing"], summary["step"]
    src = "static elastica (Bisshopp and Drucker 1945)"
    return [
        Check("Swinging beam: largest tip-angle error", sw["max_angle_error_rad"], None, 5e-3,
              "rigid compound pendulum, ODE solution", "mrad", 1e3, 2),
        Check("Step load: final tip deflection / L", st["nonlinear_final_tip_over_L"]["u_z"],
              st["elastica_tip_over_L"]["u_z"], 3e-3, src),
        Check("Step load: final tip shortening / L", st["nonlinear_final_tip_over_L"]["u_x"],
              st["elastica_tip_over_L"]["u_x"], 5e-3, src),
    ]


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    logging.disable(logging.WARNING)
    try:
        runs = {
            "swing_nonlinear": run_job(swing_job(os.path.join(work_dir, "jobs", "swing_nonlinear"), True), work_dir),
            "swing_linear": run_job(swing_job(os.path.join(work_dir, "jobs", "swing_linear"), False), work_dir),
            "step_nonlinear": run_job(step_job(os.path.join(work_dir, "jobs", "step_nonlinear"), True), work_dir),
            "step_linear": run_job(step_job(os.path.join(work_dir, "jobs", "step_linear"), False), work_dir),
        }
    finally:
        logging.disable(logging.NOTSET)
    sw = runs["swing_nonlinear"]
    phi = _swing_angle(sw)
    phi_ref = rigid_pendulum(sw["t"], SW["L"])
    e = sw["energy"]
    st_tip = _tip(runs["step_nonlinear"], ST["n_el"])[-1] / ST["L"]
    lin_tip = _tip(runs["step_linear"], ST["n_el"])[-1] / ST["L"]
    summary = {
        "swing": {
            "steps": int(sw["t"].size - 1),
            "max_angle_error_rad": float(np.abs(phi - phi_ref).max()),
            "max_angle_rad": float(phi.max()),
            "max_angle_ref_rad": float(phi_ref.max()),
            "max_kinetic_energy_J": float(e[:, 1].max()),
            "max_energy_balance_J": float(np.abs(e[:, 5]).max()),
            "newton_iterations_mean": float(sw["newton"][:, 2].mean()),
            "newton_iterations_max": int(sw["newton"][:, 2].max()),
            "linear_tip_drop_at_end_over_L": float(-_tip(runs["swing_linear"], SW["n_el"])[-1, 2] / SW["L"]),
        },
        "step": {
            "nonlinear_final_tip_over_L": {"u_x": float(st_tip[0]), "u_z": float(st_tip[2])},
            "elastica_tip_over_L": {"u_x": -BD[0], "u_z": -BD[1]},
            "linear_final_tip_over_L": {"u_x": float(lin_tip[0]), "u_z": float(lin_tip[2])},
            "linear_static_over_L": -ST["k"] / 3.0,
        },
    }
    record(summary, checks(summary))
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    if plot:
        figures(runs, out_dir)
    return {"runs": runs, "summary": summary}


def figures(runs: dict, out_dir: str) -> None:
    """Nodes of the deformed beam are triangles (explicit nodal values). Time-step values are
    markers, one per step shown, never joined. The rigid pendulum and the elastica are the
    reference lines."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    L = SW["L"]
    n = SW["n_el"]
    sw, swl = runs["swing_nonlinear"], runs["swing_linear"]
    t = sw["t"]
    phi_ref = rigid_pendulum(t, L)
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6))

    ax = axes[0, 0]
    dpn = sw["U"].shape[1] // (n + 1)
    x0 = np.linspace(0.0, L, n + 1)
    for i, ts in enumerate((0.0, 0.2, 0.35, 0.5, 0.65, 0.8)):
        k = int(np.argmin(np.abs(t - ts)))
        U = sw["U"][k].reshape(n + 1, dpn)
        c = fs.colour("", i)
        fs.analytic(ax, [0.0, L * np.cos(phi_ref[k])], [0.0, -L * np.sin(phi_ref[k])],
                    label="rigid pendulum (ODE)" if i == 0 else None, lw=0.8)
        fs.nodal(ax, x0 + U[:, 0], U[:, 2], color=c, label=f"t = {t[k]:.2f} s", ms=3.2)
    ax.set_aspect("equal")
    ax.set(xlabel="x (m)", ylabel="z (m)")
    ax.legend(loc="lower left", fontsize=7)
    fs.panel_title(ax, "Beam released from horizontal",
                   f"pinned root, own weight; {n} corotational Timoshenko elements, nodes shown")

    ax = axes[0, 1]
    every = 4
    fs.analytic(ax, t, np.degrees(phi_ref), label="rigid pendulum (ODE)")
    fs.solves(ax, t[::every], np.degrees(_swing_angle(sw))[::every], color=fs.colour("Timoshenko"),
              label="nonlinear transient (HHT)", ms=3.4)
    fs.solves(ax, swl["t"][::every], np.degrees(_swing_angle(swl))[::every], color=fs.colour("GBT"),
              marker="s", ms=3.0,
              label=f"linear transient (tip {-_tip(swl, n)[-1, 2] / L:.0f} L down at the end)")
    ax.set(xlabel="time (s)", ylabel="tip chord angle below horizontal (deg)", ylim=(-10, 200))
    ax.legend(loc="lower right")
    fs.panel_title(ax, "Swing angle", f"every {every}th of {t.size - 1} time steps")

    ax = axes[1, 0]
    e = sw["energy"]
    kin, w_int, w_ext, bal = e[:, 1], e[:, 2], e[:, 4], e[:, 5]
    ax.plot(t[::every], kin[::every], "o", ls="none", mfc="white", mec=fs.colour("Timoshenko"), ms=5.0, mew=0.9,
            label="kinetic")
    fs.solves(ax, t[::every], w_ext[::every], color=fs.colour("", 2), marker="s", label="work of the weight", ms=2.6)
    fs.solves(ax, t[::every], w_int[::every], color=fs.colour("", 3), marker="D", label="strain energy", ms=2.6)
    ax.set(xlabel="time (s)", ylabel="energy (J)")
    ax2 = ax.twinx()
    ax2.plot(t[::every], 1e3 * bal[::every], "x", ls="none", color="black", ms=3.4, label="balance (right axis)")
    ax2.set_ylabel("balance: kinetic + strain − work − initial (mJ)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="center right")
    fs.panel_title(ax, "Energy of the swing",
                   f"HHT α = {SW['hht_alpha']}: largest balance error {np.abs(bal).max():.1e} J "
                   f"of {kin.max():.2f} J")

    ax = axes[1, 1]
    for key, label, c, m in (("step_nonlinear", "nonlinear", fs.colour("Timoshenko"), "o"),
                             ("step_linear", "linear", fs.colour("GBT"), "s")):
        r = runs[key]
        tip = _tip(r, ST["n_el"]) / ST["L"]
        k = slice(None, None, 4)
        fs.solves(ax, r["t"][k], -tip[k, 2], color=c, marker=m, label=f"{label}: deflection", ms=3.0)
        ax.plot(r["t"][k], -tip[k, 0], m, ls="none", mfc="white", mec=c, ms=3.4, mew=0.8,
                label=f"{label}: shortening")
    for v, lab in ((BD[1], "elastica (Bisshopp and Drucker)"), (BD[0], None), (ST["k"] / 3, "linear static")):
        fs.analytic(ax, [0.0, ST["end"]], [v, v], label=lab, lw=0.8,
                    color="black" if lab != "linear static" else "0.55")
    ax.set(xlabel="time (s)", ylabel="tip displacement / L")
    ax.legend(loc="center right", fontsize=7)
    fs.panel_title(ax, "Tip load applied at t = 0", f"P L² / EI = {ST['k']:g}, Rayleigh damping "
                   f"ζ = {ST['zeta']:g} at the first mode; every 4th step")
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "nonlinear_dynamics.png"))


if __name__ == "__main__":
    s = main()["summary"]
    print(json.dumps(s, indent=1))
    enforce(s)
