"""Curved beams: the Winkler-Bach thick bar and a quarter-circle cantilever loaded out of plane.

Run from the repository root::

    python examples/geometry/18_curved_beam/run.py

1d-fem curves an element with ``precurvature.txt`` (``k_z0 = 1/R``: the element is an arc
in its x-y plane, ``docs/r/R6_element_frames.md``). Its fifth column ``[winkler]`` chooses
whether the section takes the curvature, the shorter inner fibres of a thick curved bar:

1. **Thick curved bar under a tip moment**, a quarter circle of radius R and depth h from
   R/h = 1.5 to 20. With ``[winkler] 1`` the tip rotation is Winkler-Bach's
   ``M L / (E A e R)`` (``e`` the centroid to neutral-axis distance); with ``[winkler] 0``
   the arc is a chain of straight sub-elements and turns as ``M L / EI``.
2. **Quarter-circle cantilever loaded out of its plane**, which bends and twists at once
   (``[winkler] 0``, the thin curved beam). Castigliano gives the tip deflection exactly:
   ``P R^3 (pi / (4 EI) + (3 pi / 4 - 2) / GJ) + P R pi / (2 kappa G A)``.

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

E, G, KAPPA = 70e9, 26e9, 0.8333
ELEMENT = "LinearTimoshenkoBeamElement3D"
R_OVER_H = (1.5, 2.0, 3.0, 5.0, 10.0, 20.0)
BAR = {"R": 1.0, "b": 0.1, "M": 1e5, "n_el": 16}
RING = {"R": 1.0, "a": 0.02, "P": 10.0}       # square section a x a
MESHES = (4, 8, 16, 32)
J_SQUARE = 0.1406                             # Saint-Venant J / a^4 of a square


def write_job(job_dir: str, n: int, R: float, b: float, h: float, J: float, load, winkler: int) -> dict:
    """A quarter circle in the x-y plane from (0, 0) with its centre at (0, R), clamped at the
    root, a load ``(F_x, F_y, F_z, M_x, M_y, M_z)`` at the tip. ``b`` is the section's width out
    of the plane (along z) and ``h`` its depth in the plane."""
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)
    t = np.linspace(0.0, np.pi / 2, n + 1)
    xyz = np.column_stack([R * np.sin(t), R * (1 - np.cos(t)), 0 * t])
    A, I_y, I_z = b * h, h * b ** 3 / 12, b * h ** 3 / 12

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
      + "".join(f"{i} {x:.15g} {y:.15g} {z:.15g}\n" for i, (x, y, z) in enumerate(xyz)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {ELEMENT} 2 2 2 2 2 2 2\n" for e in range(n)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {G:g} 0.3 2700\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} {A:.12g} {I_y + I_z:.12g} {I_y:.12g} {I_z:.12g} {J:.12g} {KAPPA} 0.0\n" for e in range(n)))
    w("precurvature.txt", "[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0] [winkler]\n"
      + "".join(f"{e} 0 0 {1 / R:.15g} {winkler}\n" for e in range(n)))
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))))
    x, y, z = xyz[-1]
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      f"{x:.15g} {y:.15g} {z:.15g} " + " ".join(f"{v:g}" for v in load) + "\n")
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n"
      "max_iterations = 500\n")
    return {"A": A, "I_y": I_y, "I_z": I_z, "J": J, "theta": t.tolist()}


def run(job_dir: str, work: str) -> np.ndarray:
    """Run a static job; return the nodal displacements ``(n_nodes, 6)`` (global axes)."""
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="") as fh:
        U = np.array([float(r[1]) for r in list(csv.reader(fh))[1:]])
    return U.reshape(-1, 6) if U.size % 6 == 0 else U.reshape(-1, 7)[:, :6]


def winkler_bach(R: float, h: float) -> float:
    """``E A e R / EI`` of a rectangle: the thick bar's bending stiffness over the straight one."""
    e = R - h / np.log((R + h / 2) / (R - h / 2))
    return e * R / (h ** 2 / 12)


def thick_bar(work: str) -> dict:
    R, b, M, n = BAR["R"], BAR["b"], BAR["M"], BAR["n_el"]
    L = np.pi * R / 2
    rows = []
    for rh in R_OVER_H:
        h = R / rh
        out = {}
        for wk in (1, 0):
            p = write_job(os.path.join(work, "jobs", f"bar_{rh:g}_w{wk}"), n, R, b, h, 0.2 * b ** 3 * h,
                          (0, 0, 0, 0, 0, M), wk)
            out[wk] = float(run(os.path.join(work, "jobs", f"bar_{rh:g}_w{wk}"), work)[-1, 5])
        straight = M * L / (E * p["I_z"])
        exact = straight / winkler_bach(R, h)
        rows.append({"R_over_h": rh, "winkler": out[1], "no_winkler": out[0], "winkler_bach": exact,
                     "straight": straight, "winkler_difference": out[1] / exact - 1,
                     "no_winkler_difference": out[0] / straight - 1})
    return {"rows": rows}


def ring(work: str) -> dict:
    R, a, P = RING["R"], RING["a"], RING["P"]
    A, I, J = a * a, a ** 4 / 12, J_SQUARE * a ** 4
    exact = P * R ** 3 * (np.pi / (4 * E * I) + (3 * np.pi / 4 - 2) / (G * J)) + P * R * np.pi / (2 * KAPPA * G * A)
    parts = {"bending": P * R ** 3 * np.pi / (4 * E * I), "torsion": P * R ** 3 * (3 * np.pi / 4 - 2) / (G * J),
             "shear": P * R * np.pi / (2 * KAPPA * G * A)}
    conv, field = [], None
    for n in MESHES:
        # [winkler] 0: Castigliano's thin curved beam; the correction would stiffen the bending
        # of this a/R = 0.02 ring by about (a/R)^2 / 15 = 3e-5
        p = write_job(os.path.join(work, "jobs", f"ring_{n}"), n, R, a, a, J, (0, 0, P, 0, 0, 0), 0)
        U = run(os.path.join(work, "jobs", f"ring_{n}"), work)
        conv.append({"n_el": n, "tip": float(U[-1, 2]), "difference": float(U[-1, 2] / exact - 1)})
        if n == MESHES[-1]:
            field = {"theta": p["theta"], "U": U.tolist()}
    return {"exact": exact, "parts": parts, "convergence": conv, "field": field}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Each solve is a marker; Winkler-Bach, M L / EI and Castigliano are analytic; the out-of-
    plane deflection and twist along the arc are each element's shape-function field."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs
    from onedfem.post_processing.graphical_visualisers.beam_field_sampling import beam_curve

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.1))
    ax = axes[0]
    rows = s["thick_bar"]["rows"]
    rh = np.array([r["R_over_h"] for r in rows])
    rr = np.geomspace(1.2, 25, 120)
    fs.analytic(ax, rr, [1 / winkler_bach(1.0, 1.0 / x) for x in rr], label="Winkler-Bach, M L / (E A e R)")
    fs.analytic(ax, rr, np.ones_like(rr), color=fs.MUTED, label="straight beam, M L / EI")
    fs.solves(ax, rh, [r["winkler"] / r["straight"] for r in rows], color=fs.colour("Timoshenko"),
              label="1d-fem, [winkler] 1")
    fs.solves(ax, rh, [r["no_winkler"] / r["straight"] for r in rows], color=fs.colour("GBT"), marker="s",
              label="1d-fem, [winkler] 0")
    ax.set(xscale="log", xlabel="R / h", ylabel="tip rotation / (M L / EI)", xticks=rh)
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Thick quarter-circle bar, tip moment", f"{BAR['n_el']} curved Timoshenko elements")
    ax.legend(loc="lower right", fontsize=7)

    rg = s["ring"]
    ax = axes[1]
    th = np.array(rg["field"]["theta"])
    sarc = RING["R"] * th
    U = np.array(rg["field"]["U"])
    xs, wv = beam_curve(sarc, U, 2, ELEMENT)
    fs.field(ax, xs, 1e3 * wv, color=fs.colour("Timoshenko"), label="deflection w (mm)")
    fs.nodal(ax, sarc[::4], 1e3 * U[::4, 2], color=fs.colour("Timoshenko"))
    # twist about the local tangent: the global rotations turned into the arc's tangent
    twist = U[:, 3] * np.cos(th) + U[:, 4] * np.sin(th)
    Ut = np.zeros_like(U)
    Ut[:, 3] = twist
    _, tv = beam_curve(sarc, Ut, 3, ELEMENT)
    fs.field(ax, xs, 1e3 * tv, color=fs.colour("GBT"), label="twist about the tangent (mrad)")
    fs.nodal(ax, sarc[::4], 1e3 * twist[::4], color=fs.colour("GBT"))
    ax.plot(sarc[-1], 1e3 * rg["exact"], "D", mfc="white", mec=fs.INK, ms=8, label="tip deflection, Castigliano")
    ax.set(xlabel="arc length s (m)", ylabel="mm, mrad")
    fs.panel_title(ax, "Quarter circle loaded out of its plane", f"P = {RING['P']:g} N at the tip, "
                                                                 f"{MESHES[-1]} elements")
    ax.legend(loc="upper left", fontsize=7)
    fs.marks_legend(ax, ("field", "nodal"), loc="lower right", labels={"nodal": "nodal value (every 4th)"})

    ax = axes[2]
    n = np.array([c["n_el"] for c in rg["convergence"]], dtype=float)
    d = np.abs([c["difference"] for c in rg["convergence"]])
    fs.solves(ax, n, 100 * d, color=fs.colour("Timoshenko"), label="tip deflection")
    ax.loglog(n, 100 * d[0] * (n / n[0]) ** -2.0, color=fs.MUTED, lw=0.7, ls=":", label="slope −2")
    ax.set(xlabel="elements", ylabel="|difference| from Castigliano (%)", xticks=n)
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Mesh refinement", "curved elements, [winkler] 0, one static job per mesh")
    ax.legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "curved_beam.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    rows = s["thick_bar"]["rows"]
    thick = rows[0]
    fine = s["ring"]["convergence"][-1]
    return [
        Check(f"Thick bar R/h = {thick['R_over_h']:g}, [winkler] 1, tip rotation", thick["winkler"],
              thick["winkler_bach"], 1e-4, "Winkler-Bach, M L / (E A e R)", "rad", 1, 6),
        Check("Thick bar, R/h = 1.5 to 20, [winkler] 1, largest difference",
              max(abs(r["winkler_difference"]) for r in rows), None, 1e-4, "Winkler-Bach", "%", 100, 2),
        Check("Thick bar, R/h = 1.5 to 20, [winkler] 0, largest difference",
              max(abs(r["no_winkler_difference"]) for r in rows), None, 1e-4, "M L / EI (chain of straight "
              "sub-elements)", "%", 100, 2),
        Check(f"Quarter circle out of plane, {fine['n_el']} elements, tip deflection", fine["tip"],
              s["ring"]["exact"], 5e-5, "Castigliano (bending, torsion and shear)", "m", 1, 6),
    ]


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    logging.disable(logging.ERROR)
    try:
        summary = {"thick_bar": thick_bar(work_dir), "ring": ring(work_dir)}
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
    for r in s["thick_bar"]["rows"]:
        print(f"R/h {r['R_over_h']:5g}: Winkler-Bach / straight {r['winkler_bach'] / r['straight']:.5f}, "
              f"[winkler] 1 {100 * r['winkler_difference']:+.4f} %, [winkler] 0 {100 * r['no_winkler_difference']:+.4f} %")
    for c in s["ring"]["convergence"]:
        print(f"ring {c['n_el']:3d} elements: {100 * c['difference']:+.4f} %")
    enforce(s)
