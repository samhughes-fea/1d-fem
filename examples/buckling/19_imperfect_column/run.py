"""An imperfect column: amplification of a bow under compression, and the Southwell plot.

Run from the repository root::

    python examples/buckling/19_imperfect_column/run.py

A pin-ended aluminium column (L = 1 m, 20 mm square, E = 70 GPa) is made with a
stress-free bow ``w0 sin(pi x / L)`` of ``w0 = L / 500`` in the grid, and compressed by an
end load ``P``. Linear theory gives the midspan deflection exactly for this bow:

    w(L/2) = w0 / (1 - P / P_e),   P_e = pi^2 EI / L^2

1. **Amplification.** Nonlinear static jobs with corotational Euler-Bernoulli elements, one
   per load from 0.1 to 0.95 ``P_e``, against ``1 / (1 - P / P_e)``.
2. **Southwell plot.** The extra deflection ``d`` over ``P`` against ``d`` is a straight
   line of slope ``1 / P_cr`` (Southwell 1932), the standard way to read a buckling load
   off a test of an imperfect column. Its fit to the computed points is compared with the
   linear buckling load of the straight column (a buckling job) and with Euler's.

The bow is geometry: the nodes sit on it and the elements are stress-free there. That
differs from ``imperfection_scale`` of a nonlinear buckling job (``docs/u/U13_nonlinear_buckling.md``),
which only seeds Newton's starting displacement with a buckling mode; a column below its
buckling load returns from that start to the straight state.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import csv
import glob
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

L, E, SIDE = 1.0, 70e9, 0.02
G = E / 2.6
A, I = SIDE ** 2, SIDE ** 4 / 12
EI = E * I
P_E = np.pi ** 2 * EI / L ** 2
W0 = L / 500
ELEMENT = "CorotationalEulerBernoulliBeamElement3D"
N_EL = 32
RATIOS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)


def bowed_rod_midspan(P: float) -> float:
    """Midspan deflection of the bowed column as an extensible elastica, by shooting.

    The rod's stress-free shape is the bow, with curvature ``kappa_0(s)`` along its arc
    length ``s``. Under the end load its curvature is ``kappa_0 - P z / EI`` and its axial
    strain ``-P cos(theta) / EA``; the root slope is found so that the far end comes back to
    ``z = 0``.
    """
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq

    k = np.pi / L
    xs = np.linspace(0.0, L, 4001)
    zp = W0 * k * np.cos(k * xs)
    ds = np.sqrt(1 + zp ** 2)
    s_x = np.concatenate([[0.0], np.cumsum(0.5 * (ds[1:] + ds[:-1]) * np.diff(xs))])
    kappa0 = -W0 * k * k * np.sin(k * xs) / ds ** 3
    length = s_x[-1]

    def rhs(s_, y):
        _, z, th = y
        stretch = 1.0 - P * np.cos(th) / (E * A)
        return [stretch * np.cos(th), stretch * np.sin(th), np.interp(s_, s_x, kappa0) - P * z / EI]

    def solve(d):
        return solve_ivp(rhs, (0.0, length), [0.0, 0.0, np.arctan(zp[0]) + d], rtol=1e-11, atol=1e-13,
                         max_step=length / 400, dense_output=True)

    d = brentq(lambda d_: solve(d_).y[1, -1], -1e-3, 0.5)
    return float(solve(d).sol(np.linspace(0.0, length, 4001))[1].max())


def write_job(job_dir: str, settings: str, P: float, bow: float) -> str:
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    x = np.linspace(0.0, L, N_EL + 1)
    z = bow * np.sin(np.pi * x / L)
    element = ELEMENT if bow else "LinearEulerBernoulliBeamElement3D"
    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {xi:.15g} 0 {zi:.15g}\n"
                                                               for i, (xi, zi) in enumerate(zip(x, z))))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {element} 3 3 3 0 0 3 2\n" for e in range(N_EL)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {G:.12g} 0.3 2700\n" for e in range(N_EL)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} {A:g} {2 * I:.12g} {I:.12g} {I:.12g} {0.1406 * SIDE ** 4:.12g} {5 / 6:.12g} 0\n"
                for e in range(N_EL)))
    rows = [(0, d) for d in ("UX", "UY", "UZ", "RX")] + [(N_EL, d) for d in ("UY", "UZ")]
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{k} {i} {d} 0.0 displacement\n" for k, (i, d) in enumerate(rows)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      f"{L:g} 0 0 {-P:.15g} 0 0 0 0 0\n")
    w("simulation_settings.txt", settings)
    return job_dir


def nonlinear_settings(steps: int) -> str:
    factors = ", ".join(f"{f:.12g}" for f in np.linspace(0.0, 1.0, steps + 1)[1:])
    return ("[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-6\nrelative_tolerance = 1e-10\n"
            "relative_reference = first_residual\nmax_iterations = 40\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
            f"[Nonlinear]\nload_factors = {factors}\nline_search = false\n")


BUCKLING = ("[Simulation]\n[Type]\nbuckling\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
            "[Buckling]\nenabled = true\nnum_modes = 2\nbuckling_prestress = linear_static\nbuckling_load_factor = 1.0\n")


def run(job_dir: str, work: str) -> str:
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    return res


def converged_displacements(res: str) -> np.ndarray:
    """``(n + 1, 6)``; refuses a job whose Newton loop stopped short of the full load (#191)."""
    with open(os.path.join(res, "logs", "newton_history.csv"), newline="", encoding="utf-8") as f:
        done = [float(r["load_factor"]) for r in csv.DictReader(f) if r["residual_ok"].strip() == "1"]
    if not done or done[-1] < 1.0 - 1e-12:
        raise RuntimeError(f"{res}: Newton did not reach the full load")
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(N_EL + 1, -1)[:, :6]


def study(work: str) -> dict:
    jobs = os.path.join(work, "jobs")
    res = run(write_job(os.path.join(jobs, "buckling"), BUCKLING, 1.0, 0.0), work)
    f = glob.glob(os.path.join(res, "primary_results", "modal_results", "*_buckling_load_factors.txt"))[0]
    P_cr = float(np.sort(np.abs(np.loadtxt(f)))[0])
    x = np.linspace(0.0, L, N_EL + 1)
    mid = N_EL // 2
    path = []
    for r in RATIOS:
        P = r * P_E
        U = converged_displacements(run(write_job(os.path.join(jobs, f"P{r:g}"), nonlinear_settings(10), P, W0), work))
        z = W0 * np.sin(np.pi * x / L) + U[:, 2]
        rod = bowed_rod_midspan(P)
        path.append({"ratio": r, "P": P, "w_mid": float(z[mid]), "amplification": float(z[mid] / W0),
                     "linear": 1.0 / (1.0 - r), "elastica": rod / W0,
                     "nodes": np.column_stack([x + U[:, 0], z]).tolist()})
    d = np.array([p["w_mid"] - W0 for p in path])
    Ps = np.array([p["P"] for p in path])
    slope, intercept = np.polyfit(d, d / Ps, 1)
    return {"n_el": N_EL, "P_euler": P_E, "P_cr_buckling_job": P_cr, "path": path,
            "southwell": {"slope": float(slope), "intercept": float(intercept), "P_cr": float(1 / slope),
                          "w0_estimate": float(intercept / slope)}}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Nodes are explicit nodal values (triangles); loads are markers; ``w0 sin / (1 - P/P_e)``
    and ``1 / (1 - P/P_e)`` are analytic lines; the Southwell line is a least-squares fit."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    xs = np.linspace(0.0, L, 200)
    for j, p in enumerate([p for p in s["path"] if p["ratio"] in (0.5, 0.8, 0.9, 0.95)]):
        nd = np.array(p["nodes"])
        c = fs.colour("", j)
        ax.plot(xs, 1e3 * W0 * np.sin(np.pi * xs / L) / (1 - p["ratio"]), color=fs.INK, ls=":", lw=0.9,
                label="w0 sin(πx/L) / (1 − P/P_e) (analytic)" if j == 0 else None)
        ax.plot(nd[:, 0], 1e3 * nd[:, 1], "^", ls="none", ms=3.5, color=c, label=f"P = {p['ratio']:g} P_e")
    ax.plot(xs, 1e3 * W0 * np.sin(np.pi * xs / L), color=fs.MUTED, lw=0.8, label="the bow, w0 = L/500")
    ax.set(xlabel="x (m)", ylabel="lateral position z (mm)")
    fs.panel_title(ax, "The bowed column under load", f"{s['n_el']} corotational Euler-Bernoulli elements")
    ax.legend(loc="upper left", fontsize=6.5)

    ax = axes[1]
    r = np.array([p["ratio"] for p in s["path"]])
    rr = np.linspace(0.0, 0.96, 200)
    ax.plot(rr, 1 / (1 - rr), color=fs.INK, ls=":", lw=0.9, label="1 / (1 − P/P_e) (analytic)")
    fs.solves(ax, r, [p["amplification"] for p in s["path"]], color=fs.colour("", 0),
              label="midspan w / w0, 1d-fem")
    ax.plot(r, [p["elastica"] for p in s["path"]], "o", mfc="none", mec=fs.INK, ms=9, mew=0.7,
            label="extensible elastica by shooting")
    ax.set(xlabel="P / P_e", ylabel="amplification of the bow")
    fs.panel_title(ax, "Amplification", "one nonlinear static job per load")
    ax.legend(loc="upper left", fontsize=7)

    ax = axes[2]
    d = np.array([p["w_mid"] - W0 for p in s["path"]])
    Ps = np.array([p["P"] for p in s["path"]])
    sw = s["southwell"]
    dd = np.linspace(0.0, d.max() * 1.05, 50)
    ax.plot(1e3 * dd, 1e6 * (sw["slope"] * dd + sw["intercept"]), color=fs.MUTED, ls="--", lw=0.8,
            label=f"least-squares line: P_cr = {sw['P_cr']:.0f} N")
    fs.solves(ax, 1e3 * d, 1e6 * d / Ps, color=fs.colour("", 1), label="d / P, 1d-fem")
    ax.set(xlabel="extra midspan deflection d (mm)", ylabel="d / P (mm per kN)")
    fs.panel_title(ax, "Southwell plot", f"Euler P_e = {s['P_euler']:.0f} N")
    ax.legend(loc="upper left", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "imperfect_column.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    rod = max(abs(p["amplification"] / p["elastica"] - 1) for p in s["path"])
    lin = max(abs(p["amplification"] / p["linear"] - 1) for p in s["path"] if p["ratio"] <= 0.5)
    return [
        Check("Buckling job, straight column", s["P_cr_buckling_job"], s["P_euler"], 1e-4, "Euler, π²EI/L²", "N", 1, 6),
        Check("Midspan deflection, 0.1 to 0.95 P_e, worst |relative error|", rod, None, 2e-3,
              "extensible elastica of the bowed rod, by shooting (this example)", "%", 100, 3),
        Check("Amplification up to 0.5 P_e, worst |relative error|", lin, None, 3e-3,
              "1 / (1 − P/P_e) (linear theory)", "%", 100, 3),
        Check("Southwell estimate of the buckling load", s["southwell"]["P_cr"], s["P_euler"], 5e-3,
              "Euler, π²EI/L²", "N", 1, 6),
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
    print(f"P_e {s['P_euler']:.2f} N, buckling job {s['P_cr_buckling_job']:.2f} N, Southwell {s['southwell']['P_cr']:.2f} N"
          f" (w0 {1e3 * s['southwell']['w0_estimate']:.3f} mm)")
    for p in s["path"]:
        print(f"P/P_e {p['ratio']:.2f}: w/w0 {p['amplification']:.5f}  elastica {p['elastica']:.5f}  "
              f"linear {p['linear']:.5f}")
    enforce(s)
