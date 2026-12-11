"""Rolling a cantilever into a circle: an end moment of 2 pi EI / L.

Run from the repository root::

    python examples/large_rotation/21_roll_up_cantilever/run.py

A straight cantilever (L = 1, square section 0.1, E = 1e7) under a tip moment ``M``
bends into an arc of curvature ``M / EI``; at ``M = 2 pi EI / L`` it closes into a full
circle with its tip back on the root. The exact tip is

    x = (EI / M) sin(M L / EI),   z = (EI / M) (1 - cos(M L / EI)),   rotation = M L / EI

for every beam that carries the moment without stretching or shearing, so the classic
benchmark separates the elements that carry finite rotations from those that do not.

Each element type runs as nonlinear static jobs at five moments, from an eighth of the
circle to the whole, with load steps of a sixteenth:

- ``GEBTUnshearableBeamElement3D`` (geometrically exact, unshearable);
- ``CorotationalEulerBernoulliBeamElement3D`` and ``CorotationalTimoshenkoBeamElement3D``;
- ``GeometricallyExactShearDeformableBeam3D``, which today runs the Total Lagrangian
  Timoshenko weak form (``docs/r/R9_large_rotation.md``, ``docs/r/R12_geometrically_exact_beam.md``):
  shown to mark where that formulation stops following the arc.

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
from typing import Optional

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402

L, E, SIDE = 1.0, 1.0e7, 0.1
G = E / 2.0
A, I = SIDE ** 2, SIDE ** 4 / 12
EI = E * I
GEBT, CR_EB, CR_TS, GE = ("GEBTUnshearableBeamElement3D", "CorotationalEulerBernoulliBeamElement3D",
                          "CorotationalTimoshenkoBeamElement3D", "GeometricallyExactShearDeformableBeam3D")
ELEMENTS = (GEBT, CR_EB, CR_TS, GE)
SHORT = {GEBT: "GEBT, unshearable", CR_EB: "corotational Euler-Bernoulli", CR_TS: "corotational Timoshenko",
         GE: "GeometricallyExactShearDeformable (TL weak form)"}
FRACTIONS = (0.125, 0.25, 0.5, 0.75, 1.0)       # of the moment that closes the circle
N_EL = 16
MESHES = (8, 16, 32)


def exact_tip(frac: float) -> np.ndarray:
    """``(x, z, rotation)`` of the exact tip; rotation about ``-y`` (the tip turns up and back)."""
    th = 2 * np.pi * frac
    return np.array([L * np.sin(th) / th, L * (1 - np.cos(th)) / th, th])


def write_job(job_dir: str, element: str, n: int, frac: float) -> str:
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {i * L / n:.15g} 0 0\n" for i in range(n + 1)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {element} 2 2 2 1 1 2 2\n" for e in range(n)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n" + "".join(f"{e} {E:g} {G:g} 0 1\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} {A:g} {2 * I:.12g} {I:.12g} {I:.12g} {0.1406 * SIDE ** 4:.12g} {5 / 6:.12g} 0\n" for e in range(n)))
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))))
    # a negative M_y turns the tip from +x towards +z
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      f"{L:g} 0 0 0 0 0 0 {-frac * 2 * np.pi * EI / L:.15g} 0\n")
    steps = max(1, int(round(16 * frac)))
    factors = ", ".join(f"{f:.12g}" for f in np.linspace(0.0, 1.0, steps + 1)[1:])
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-6\n"
      "relative_tolerance = 1e-10\nrelative_reference = first_residual\nmax_iterations = 40\n\n"
      "[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
      f"[Nonlinear]\nload_factors = {factors}\nline_search = false\n")
    return job_dir


def run(job_dir: str, work: str, n: int) -> Optional[np.ndarray]:
    """Run the job; the nodal ``(n + 1, 6)`` displacements, or None if Newton stopped short of the full load
    (the nonlinear runner then writes its last state, #191)."""
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "logs", "newton_history.csv"), newline="", encoding="utf-8") as f:
        done = [float(r["load_factor"]) for r in csv.DictReader(f) if r["residual_ok"].strip() == "1"]
    if not done or done[-1] < 1.0 - 1e-12:
        return None
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(n + 1, -1)[:, :6]


def tip_of(U: np.ndarray) -> np.ndarray:
    """``(x, z, rotation)`` of the tip from the nodal displacements."""
    return np.array([L + U[-1, 0], U[-1, 2], -U[-1, 4]])


def study(work: str) -> dict:
    jobs = os.path.join(work, "jobs")
    paths = {}
    for el in ELEMENTS:
        rows = []
        for frac in FRACTIONS:
            U = run(write_job(os.path.join(jobs, f"{el}_{frac:g}"), el, N_EL, frac), work, N_EL)
            ex = exact_tip(frac)
            if U is None:
                rows.append({"fraction": frac, "converged": False, "exact": ex.tolist()})
                continue
            tip = tip_of(U)
            xn = np.linspace(0.0, L, N_EL + 1)
            rows.append({"fraction": frac, "converged": True, "tip": tip.tolist(), "exact": ex.tolist(),
                         "distance_over_L": float(np.hypot(*(tip[:2] - ex[:2])) / L),
                         "rotation_error": float(tip[2] / ex[2] - 1),
                         "nodes": np.column_stack([xn + U[:, 0], U[:, 2]]).tolist()})
        paths[el] = rows
    conv = []
    for n in MESHES:
        U = run(write_job(os.path.join(jobs, f"mesh_{n}"), CR_TS, n, 1.0), work, n)
        conv.append({"n_el": n, "distance_over_L": float(np.hypot(*(tip_of(U)[:2] - exact_tip(1.0)[:2])) / L)})
    return {"n_el": N_EL, "paths": paths, "convergence": conv}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Nodes are explicit nodal values (triangles); load levels are markers; the exact arcs
    and tip paths are analytic lines."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    ax = axes[0]
    for j, row in enumerate(s["paths"][GEBT]):
        th = 2 * np.pi * row["fraction"]
        s_ = np.linspace(0.0, L, 200)
        ax.plot(np.sin(th * s_ / L) * L / th, (1 - np.cos(th * s_ / L)) * L / th, color=fs.INK, ls=":", lw=0.9)
        nd = np.array(row["nodes"])
        ax.plot(nd[:, 0], nd[:, 1], "^", ls="none", ms=3.5, color=fs.colour("", j),
                label=f"M = {row['fraction']:g} × 2πEI/L")
    ax.plot([], [], color=fs.INK, ls=":", lw=0.9, label="exact arc (analytic)")
    ax.set(xlabel="x", ylabel="z", aspect="equal", ylim=(-0.05, 1.0))
    fs.panel_title(ax, "Nodes of the rolled beam", f"{s['n_el']} GEBT unshearable elements")
    ax.legend(loc="upper center", ncol=2, fontsize=6.5)

    ax = axes[1]
    fr = np.linspace(0.02, 1.0, 200)
    ax.plot(fr, [exact_tip(f)[2] for f in fr], color=fs.INK, ls=":", lw=0.9, label="exact, M L / EI (analytic)")
    for j, el in enumerate(ELEMENTS):
        ok = [r for r in s["paths"][el] if r["converged"]]
        fs.solves(ax, [r["fraction"] + 0.006 * (j - 1.5) for r in ok], [r["tip"][2] for r in ok],
                  color=fs.colour("", j), label=SHORT[el])
        bad = [r for r in s["paths"][el] if not r["converged"]]
        if bad:
            ax.plot([r["fraction"] for r in bad], [0.0] * len(bad), "x", color=fs.colour("", j),
                    label="Newton stopped short of the load")
    ax.set(xlabel="M / (2πEI/L)", ylabel="tip rotation (rad)")
    fs.panel_title(ax, "Tip rotation against the moment", "one nonlinear static job per moment")
    ax.legend(loc="upper left", fontsize=6.5)

    ax = axes[2]
    n = np.array([c["n_el"] for c in s["convergence"]], dtype=float)
    fs.solves(ax, n, [c["distance_over_L"] for c in s["convergence"]], color=fs.colour("", 2),
              label="corotational Timoshenko, full circle")
    ax.plot(n, s["convergence"][-1]["distance_over_L"] * (n[-1] / n) ** 4, color=fs.MUTED, ls="--", lw=0.8,
            label="slope h⁴ (guide)")
    ax.set(xscale="log", yscale="log", xticks=n, xlabel="elements", ylabel="|tip − root| / L at M = 2πEI/L")
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Mesh refinement", "the chord polygon of the corotational elements")
    ax.legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "roll_up_cantilever.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    src = "exact circle, M L / EI"
    out = []
    for el, tol in ((GEBT, 2e-3), (CR_EB, 3e-3), (CR_TS, 3e-3)):
        rows = s["paths"][el]
        worst = max(r["distance_over_L"] if r["converged"] else np.inf for r in rows)
        out.append(Check(f"{SHORT[el]}, {s['n_el']} elements, worst tip |difference| / L of five moments", worst,
                         None, tol, src, "%", 100, 3))
    c = s["convergence"][-1]
    out.append(Check(f"Corotational Timoshenko, {c['n_el']} elements, full circle, tip |difference| / L",
                     c["distance_over_L"], None, 2e-4, src, "%", 100, 3))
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
    for el, rows in s["paths"].items():
        print(SHORT[el])
        for r in rows:
            if r["converged"]:
                print(f"  {r['fraction']:5g}: tip {np.round(r['tip'], 4)} exact {np.round(r['exact'], 4)} "
                      f"|d|/L {r['distance_over_L']:.2e}")
            else:
                print(f"  {r['fraction']:5g}: Newton stopped short of the load")
    for c in s["convergence"]:
        print(f"{c['n_el']} elements: |d|/L {c['distance_over_L']:.2e}")
    enforce(s)
