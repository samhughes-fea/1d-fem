"""The 45-degree bend of Bathe and Bolourchi: a curved cantilever loaded out of its plane.

Run from the repository root::

    python examples/large_rotation/20_curved_cantilever_45/run.py

An eighth of a circle (R = 100, unit square section, E = 1e7, nu = 0) is clamped at one end
and loaded at the other by a force normal to its plane, up to P = 600 (``P R^2 / EI = 7.2``).
It bends and twists through large rotations. The beam is meshed with corotational
Timoshenko elements curved by ``precurvature.txt`` (``k_z0 = 1/R``): each element is
stress-free on its arc (``docs/r/R6_element_frames.md``, ``docs/r/R9_large_rotation.md``).

The benchmark has no closed form. Table 8 of Ferreira et al. (2024, arXiv:2412.09146)
collects the tip position at P = 300 and 600 from ten published solutions and adds a
converged shooting solution of the Cosserat rod. This example solves the same rod by
shooting at every load (``cosserat_tips``: same stiffnesses, GJ = EI as in Simo and Vu-Quoc),
checks that it reproduces Table 8's shooting values, and uses it as the reference. The
published spread is shown with it.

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

R, E = 100.0, 1.0e7
G = E / 2.0                                    # nu = 0
# GJ = EI, as in Simo and Vu-Quoc (1986) and the shooting solution of arXiv:2412.09146
# (the square's own torsion constant 0.1406 moves the tip at P = 600 by 0.3 % of R)
SQUARE = {"A": 1.0, "I_x": 1 / 6, "I_y": 1 / 12, "I_z": 1 / 12, "J_t": 1 / 6, "kappa": 5 / 6}
ELEMENT = "CorotationalTimoshenkoBeamElement3D"
MESHES = (8, 16, 32)
N_EL = 32
LOADS = (100.0, 200.0, 300.0, 400.0, 500.0, 600.0)
# Tip positions (x along the tangent at the root, y towards the centre, z along the load)
# from Table 8 of arXiv:2412.09146, its (x, y, z) being this example's (y, x, z).
PUBLISHED = {
    300.0: {"Bathe and Bolourchi (1979)": (59.2, 22.5, 39.5), "Simo and Vu-Quoc (1986)": (58.84, 22.33, 40.08),
            "Cardona and Gérardin (1988)": (58.64, 22.14, 40.35), "Dutta (1992)": (58.56, 22.20, 40.46),
            "Crivelli and Felippa (1993)": (58.85, 22.31, 40.08), "Smoleński (1999)": (58.51, 22.19, 40.25),
            "Ghosh (2009)": (58.89, 22.26, 40.08), "Zupan, Saje and Zupan (2009)": (58.56, 22.14, 40.47)},
    600.0: {"Bathe and Bolourchi (1979)": (47.2, 15.9, 53.4), "Simo and Vu-Quoc (1986)": (47.23, 15.79, 53.37),
            "Cardona and Gérardin (1988)": (47.04, 15.55, 53.50), "Dutta (1992)": (47.02, 15.66, 53.57),
            "Crivelli and Felippa (1993)": (47.25, 15.75, 53.37),
            "Ibrahimbegović, Frey and Kožar (1995)": (47.21, 15.62, 53.50), "Smoleński (1999)": (47.01, 15.69, 53.54),
            "Mäkinen (2007)": (47.01, 15.62, 53.50), "Ghosh (2009)": (47.29, 15.67, 53.37),
            "Zupan, Saje and Zupan (2009)": (46.89, 15.61, 53.60), "Fan and Zhu (2016)": (47.20, 15.68, 53.45)},
}
SHOOTING = {300.0: (58.78, 22.24, 40.19), 600.0: (47.15, 15.68, 53.47)}


def cosserat_tips(loads) -> dict:
    """Tip positions of the Simo-Reissner (Cosserat) rod with the same stiffnesses, by shooting.

    The tip force is the only load, so the section force is ``n = (0, 0, P)`` everywhere and
    the unknowns are the three root moments, found so that the tip moment vanishes. Each load
    starts from the previous one's root moment (continuation in 25-unit steps).
    """
    from scipy.integrate import solve_ivp
    from scipy.optimize import fsolve

    s = SQUARE
    c_n = np.array([E * s["A"], s["kappa"] * G * s["A"], s["kappa"] * G * s["A"]])
    c_m = np.array([G * s["J_t"], E * s["I_y"], E * s["I_z"]])
    k0, e1, length = np.array([0.0, 0.0, 1.0 / R]), np.array([1.0, 0.0, 0.0]), np.pi * R / 4

    def skew(v):
        return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])

    def rhs(_, y, n):
        Q, m = y[3:12].reshape(3, 3), y[12:15]
        r_s = Q @ (e1 + Q.T @ n / c_n)
        return np.concatenate([r_s, (Q @ skew(k0 + Q.T @ m / c_m)).ravel(), -np.cross(r_s, n)])

    def end(m0, P):
        y0 = np.concatenate([np.zeros(3), np.eye(3).ravel(), m0])
        return solve_ivp(rhs, (0.0, length), y0, args=(np.array([0.0, 0.0, P]),), method="DOP853",
                         rtol=1e-12, atol=1e-12).y[:, -1]

    tips, m0 = {}, np.zeros(3)
    for P in np.arange(25.0, max(loads) + 1.0, 25.0):
        m0 = fsolve(lambda m: end(m, P)[12:15] / 1e3, m0, xtol=1e-12)
        if P in loads:
            tips[float(P)] = end(m0, P)[:3]
    return tips


def arc(n: int) -> np.ndarray:
    th = np.linspace(0.0, np.pi / 4, n + 1)
    return np.column_stack([R * np.sin(th), R * (1 - np.cos(th)), np.zeros(n + 1)])


def write_job(job_dir: str, n: int, P: float, steps: int) -> str:
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)
    xyz = arc(n)
    s = SQUARE

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
      + "".join(f"{i} {x:.15g} {y:.15g} {z:.15g}\n" for i, (x, y, z) in enumerate(xyz)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {ELEMENT} 2 2 2 1 1 2 2\n" for e in range(n)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {G:g} 0.0 1\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} {s['A']:g} {s['I_x']:.12g} {s['I_y']:.12g} {s['I_z']:.12g} {s['J_t']:g} {s['kappa']:.12g} 0\n"
                for e in range(n)))
    # [winkler] 0: the published solutions are thin curved rods (R / h = 100 makes it 1e-5 anyway)
    w("precurvature.txt", "[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0] [winkler]\n"
      + "".join(f"{e} 0 0 {1 / R:.15g} 0\n" for e in range(n)))
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))))
    x, y, z = xyz[-1]
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      f"{x:.15g} {y:.15g} {z:.15g} 0 0 {P:g} 0 0 0\n")
    factors = ", ".join(f"{f:.12g}" for f in np.linspace(0.0, 1.0, steps + 1)[1:])
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-6\n"
      "relative_tolerance = 1e-10\nrelative_reference = first_residual\nmax_iterations = 40\n"
      "tolerance_delta_u = 1e-12\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
      f"[Nonlinear]\nload_factors = {factors}\nline_search = false\n")
    return job_dir


def run(job_dir: str, work: str) -> np.ndarray:
    """Run the job; return the nodal displacements ``(n_nodes, 6)`` at the last load step."""
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    # the nonlinear runner stops with a warning after a failed increment and writes that state:
    # refuse it unless the last converged increment reached the full load
    with open(os.path.join(res, "logs", "newton_history.csv"), newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    done = [float(r["load_factor"]) for r in rows if r["residual_ok"].strip() == "1"]
    if not done or done[-1] < 1.0 - 1e-12:
        raise RuntimeError(f"{os.path.basename(job_dir)}: Newton did not reach the full load")
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(-1, 6)


def study(work: str) -> dict:
    ref = cosserat_tips(LOADS)
    path = []
    for P in LOADS:
        U = run(write_job(os.path.join(work, "jobs", f"n{N_EL}_P{P:g}"), N_EL, P, max(2, int(P // 50))), work)
        pos = arc(N_EL) + U[:, :3]
        path.append({"P": P, "tip": pos[-1].tolist(), "nodes": pos.tolist(), "cosserat": ref[P].tolist(),
                     "distance_over_R": float(np.linalg.norm(pos[-1] - ref[P]) / R)})
    conv = []
    for n in MESHES:
        U = run(write_job(os.path.join(work, "jobs", f"n{n}_P600"), n, 600.0, 12), work)
        tip = arc(n)[-1] + U[-1, :3]
        conv.append({"n_el": n, "tip": tip.tolist(), "distance_over_R": float(np.linalg.norm(tip - ref[600.0]) / R)})
    compare = {}
    for P in (300.0, 600.0):
        tip = np.array(next(p["tip"] for p in path if p["P"] == P))
        pub = np.array(list(PUBLISHED[P].values()))
        compare[f"{P:g}"] = {"tip": tip.tolist(), "cosserat": ref[P].tolist(), "table_8_shooting": list(SHOOTING[P]),
                             "cosserat_vs_table_over_R": float(np.linalg.norm(ref[P] - np.array(SHOOTING[P])) / R),
                             "distance_over_R": float(np.linalg.norm(tip - ref[P]) / R),
                             "published_spread_over_R": float(max(np.linalg.norm(a - b) for a in pub for b in pub) / R)}
    return {"n_el": N_EL, "path": path, "compare": compare, "convergence": conv}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Load steps and meshes are markers; the deformed beam is drawn by its nodes (explicit
    nodal values, triangles); published solutions are hollow markers."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(15, 4.4))
    ax = fig.add_subplot(1, 3, 1, projection="3d")
    x0 = arc(200)
    ax.plot(x0[:, 0], x0[:, 1], x0[:, 2], color=fs.MUTED, lw=0.8, label="unloaded arc (geometry)")
    for j, p in enumerate(s["path"]):
        nd = np.array(p["nodes"])
        ax.plot(nd[:, 0], nd[:, 1], nd[:, 2], "^", ls="none", ms=3, color=fs.colour("", j), label=f"P = {p['P']:g}")
    ax.set(xlabel="x", ylabel="y", zlabel="z")
    ax.view_init(elev=18, azim=-60)
    ax.set_title("Nodes of the bent beam", loc="left", fontsize=10)
    ax.legend(loc="upper left", fontsize=6.5)

    ax = fig.add_subplot(1, 3, 2)
    P = np.array([p["P"] for p in s["path"]])
    tips = np.array([p["tip"] for p in s["path"]])
    for k, lab in enumerate(("x", "y", "z")):
        c = fs.colour("", k)
        fs.solves(ax, P, tips[:, k], color=c, label=f"tip {lab}, 1d-fem")
        for Pref in (300.0, 600.0):
            pub = np.array(list(PUBLISHED[Pref].values()))[:, k]
            ax.plot(np.full(pub.size, Pref), pub, "_", color=fs.INK, ms=9, mew=0.8)
            ax.plot([Pref], [SHOOTING[Pref][k]], "D", mfc="white", mec=fs.INK, ms=7,
                    label="shooting, Table 8 of arXiv:2412.09146" if (k == 0 and Pref == 300.0) else None)
        ax.plot(P, [p["cosserat"][k] for p in s["path"]], "o", mfc="none", mec=fs.INK, ms=10, mew=0.7,
                label="Cosserat rod by shooting (this example)" if k == 0 else None)
    ax.plot([], [], "_", color=fs.INK, ms=9, label="ten published solutions")
    ax.set(xlabel="tip force P", ylabel="tip position")
    fs.panel_title(ax, "Tip position along the load path", f"{s['n_el']} curved corotational Timoshenko elements")
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.4), fontsize=6.5)

    ax = fig.add_subplot(1, 3, 3)
    n = np.array([c["n_el"] for c in s["convergence"]], dtype=float)
    fs.solves(ax, n, [c["distance_over_R"] for c in s["convergence"]], color=fs.colour("Timoshenko"),
              label="1d-fem against the Cosserat rod")
    ax.axhline(s["compare"]["600"]["published_spread_over_R"], color=fs.MUTED, ls="--", lw=0.8,
               label="spread of the published solutions")
    ax.set(xscale="log", yscale="log", xticks=n, xlabel="elements", ylabel="|tip − reference| / R at P = 600")
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Mesh refinement", "one nonlinear static job per mesh")
    ax.legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "curved_cantilever_45.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    table = "arXiv:2412.09146, Table 8 (values to 0.01)"
    rod = "Cosserat rod by shooting, same stiffnesses (this example)"
    out = [Check(f"Shooting reproduces Table 8 at P = {P}, |difference| / R", s["compare"][P]["cosserat_vs_table_over_R"],
                 None, 2e-4, table, "%", 100, 3) for P in ("300", "600")]
    out.append(Check(f"Tip position, {s['n_el']} elements, worst of the six loads, |difference| / R",
                     max(p["distance_over_R"] for p in s["path"]), None, 5e-4, rod, "%", 100, 3))
    return out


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
    for P, c in s["compare"].items():
        print(f"P = {P}: tip {np.round(c['tip'], 2)}, Cosserat {np.round(c['cosserat'], 2)}, |d|/R {c['distance_over_R']:.2e}, "
              f"published spread / R {c['published_spread_over_R']:.2e}")
    for c in s["convergence"]:
        print(f"{c['n_el']} elements: |d|/R {c['distance_over_R']:.2e}")
    enforce(s)
