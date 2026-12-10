"""A section given as its 6 x 6 stiffness: bend-twist coupling from a table.

Run from the repository root::

    python examples/beam_theory/14_coupled_stiffness_input/run.py

Section properties often arrive as a 6 x 6 table: a BeamDyn blade file, windIO elastic
properties, VABS or BECAS output. ``section_matrix.txt`` takes them in 1d-fem's beam axes
(``engine``) or in BeamDyn's blade frame (``beamdyn``) (``docs/u/U6_thin_walled_section_input.md``).

The table here is the stiffness of a CFRP box (0.6 x 0.3 m, 6 m long) whose caps carry
plies at +20 degrees on the bottom and -20 degrees on the top, in wall axes: the same fibre
direction in space, so the box twists when it bends (circumferentially asymmetric
stiffness, as in a bend-twist coupled blade). Where the table comes from is the section
provider's business (see anisotropic-section-model's examples); this example takes
it as given.

1. **Frames.** The same table written in the ``engine`` and the ``beamdyn`` frame, and the
   thin-walled section it came from, give the same displacements.
2. **Response.** A tip flap force and a tip torque, one job each, on 32 Timoshenko
   elements, against the unit-load integral of the table's inverse, ``int F_1^T C F dx``,
   which is exact for the coupled Timoshenko beam.
3. **Reciprocity.** The tip twist under a unit flap force equals the tip flap deflection
   under a unit torque (Maxwell-Betti); the coupling is symmetric.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import csv
import json
import logging
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402
from thin_walled_jobs import (CantileverSpec, Material, SectionSpec, build_analysis, results_dir,  # noqa: E402
                              write_job, write_supports)

CFRP = Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
B, H, L, N_EL = 0.6, 0.3, 6.0, 32
T_PLY, THETA = 0.5e-3, 20.0
P, T = 10e3, 5e3                                  # tip flap force (z, N) and tip torque (N m)
ELEMENT = "LinearTimoshenkoBeamElement3D"
LOADS = {"flap": [0.0, 0.0, P, 0.0, 0.0, 0.0], "torque": [0.0, 0.0, 0.0, T, 0.0, 0.0]}


def section() -> SectionSpec:
    def cap(sign):
        return [(1, a, T_PLY) for a in (45.0, -45.0, sign * THETA, sign * THETA, sign * THETA, sign * THETA,
                                        -45.0, 45.0)]
    return SectionSpec(
        points={1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
        walls=[(1, 1, 2, 1), (2, 2, 3, 3), (3, 3, 4, 2), (4, 4, 1, 3)],
        materials={1: CFRP},
        laminates={1: cap(+1.0), 2: cap(-1.0), 3: [(1, a, T_PLY) for a in (45.0, -45.0, -45.0, 45.0)]}, n_sub=4)


def to_beamdyn(K: np.ndarray) -> np.ndarray:
    """The engine-frame stiffness in BeamDyn's blade frame (anisotropic-section-model's frame B)."""
    from onedfem.sections import B_FROM_BEAM

    return B_FROM_BEAM @ K @ B_FROM_BEAM.T


def run(work: str, name: str, load, table: "tuple | None") -> np.ndarray:
    """One static job; ``table`` is ``(frame, K)`` for a table section, None for the thin-walled one."""
    from onedfem.pre_processing.parsing.section_matrix_parser import format_section_matrix_file
    from onedfem.workflow_orchestrator.run_job import process_job

    spec = CantileverSpec(L, N_EL, ELEMENT, section(), load)
    job = os.path.join(work, "jobs", name)
    write_job(job, spec)
    write_supports(job, spec)
    if table is not None:
        for f in ("laminate.txt", "section_geometry.txt"):
            os.remove(os.path.join(job, f))
        with open(os.path.join(job, "section_matrix.txt"), "w", encoding="utf-8") as f:
            f.write(format_section_matrix_file({1: (table[0], table[1], None)}))
    res = results_dir(os.path.join(work, "results", name))
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(N_EL + 1, -1)[:, :6]


def unit_load(C: np.ndarray, load: str, x0: float = L) -> np.ndarray:
    """``[w, theta_x]`` at ``x0`` of the coupled Timoshenko beam under the tip ``load``, by unit loads at ``x0``."""
    xg, wg = np.polynomial.legendre.leggauss(8)
    xg, wg = 0.5 * x0 * (xg + 1), 0.5 * x0 * wg

    def F(x, Pz, Tx, at):   # resultants [N, M_y, M_z, V_y, V_z, T] of loads at ``at``; an upward force hogs: M_y < 0
        return np.array([0.0, -Pz * (at - x), 0.0, 0.0, Pz, Tx])

    Pz, Tx = (P, 0.0) if load == "flap" else (0.0, T)
    w = sum(wi * F(x, 1.0, 0.0, x0) @ C @ F(x, Pz, Tx, L) for x, wi in zip(xg, wg))
    th = sum(wi * F(x, 0.0, 1.0, x0) @ C @ F(x, Pz, Tx, L) for x, wi in zip(xg, wg))
    return np.array([w, th])


def study(work: str) -> dict:
    an = build_analysis(section())
    K = an.stiffness
    out = {"stiffness_engine": K.tolist(), "stiffness_beamdyn": to_beamdyn(K).tolist(), "cases": {}}
    for load, vec in LOADS.items():
        Us = {"thin-walled": run(work, f"{load}_thin_walled", vec, None),
              "engine": run(work, f"{load}_engine", vec, ("engine", K)),
              "beamdyn": run(work, f"{load}_beamdyn", vec, ("beamdyn", to_beamdyn(K)))}
        exact = unit_load(an.flexibility, load)
        xs = np.linspace(L / 40, L, 40)
        line = np.array([unit_load(an.flexibility, load, x0) for x0 in xs])
        out["cases"][load] = {
            "tip": {k: [float(U[-1, 2]), float(U[-1, 3])] for k, U in Us.items()},
            "exact": exact.tolist(),
            "frame_difference": max(float(np.abs(Us[k] - Us["thin-walled"]).max()) for k in ("engine", "beamdyn"))
            / float(np.abs(Us["thin-walled"]).max()),
            "w": Us["beamdyn"][:, 2].tolist(), "twist": Us["beamdyn"][:, 3].tolist(),
            "U": Us["beamdyn"].tolist(), "exact_line": {"x": xs.tolist(), "w": line[:, 0].tolist(),
                                                          "twist": line[:, 1].tolist()}}
    f, t = out["cases"]["flap"]["tip"]["beamdyn"], out["cases"]["torque"]["tip"]["beamdyn"]
    out["reciprocity"] = {"twist_per_flap_force": f[1] / P, "deflection_per_torque": t[0] / T}
    return out


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """The table is the input; deflection and twist are the elements' shape functions with
    the nodes as triangles; the unit-load integrals are analytic lines."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs
    from onedfem.post_processing.graphical_visualisers.beam_field_sampling import beam_curve

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    K = np.array(s["stiffness_engine"])
    d = np.sqrt(np.abs(np.diag(K)))
    Kn = K / np.outer(d, d)
    im = ax.imshow(Kn, cmap="RdBu_r", vmin=-1, vmax=1)
    names = ["ε", "κ_y", "κ_z", "γ_xy", "γ_xz", "φ′"]
    ax.set_xticks(range(6), names)
    ax.set_yticks(range(6), names)
    for i in range(6):
        for j in range(6):
            if abs(Kn[i, j]) > 1e-6:
                ax.text(j, i, f"{Kn[i, j]:.2f}", ha="center", va="center", fontsize=7,
                        color="white" if abs(Kn[i, j]) > 0.6 else fs.INK)
    ax.grid(False)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fs.panel_title(ax, "The input table, engine frame", "K_ij / √(K_ii K_jj): bend-twist and extension-shear")

    xn = np.linspace(0.0, L, N_EL + 1)
    for ax, load, title in ((axes[1], "flap", f"Tip flap force {P / 1e3:g} kN"),
                            (axes[2], "torque", f"Tip torque {T / 1e3:g} kN m")):
        c = s["cases"][load]
        U = np.array(c["U"])
        ex = c["exact_line"]
        ax2 = ax.twinx()
        for k, (comp, axis, lab, scale) in enumerate(((2, ax, "w (mm)", 1e3), (3, ax2, "twist θ_x (mrad)", 1e3))):
            col = fs.colour("", k)
            xs, vs = beam_curve(xn, U, comp, ELEMENT)
            axis.plot(xs, scale * vs, color=col, lw=1.4, label=f"{lab.split(' ')[0]}, 1d-fem (beamdyn table)")
            axis.plot(xn, scale * U[:, comp], "^", ls="none", color=col, ms=3)
            axis.plot([0.0] + ex["x"], [0.0] + [scale * v for v in ex["w" if comp == 2 else "twist"]],
                      color=fs.INK, ls=":", lw=0.9, label="unit-load integral (analytic)" if k == 0 else None)
            axis.set_ylabel(lab, color=col)
        ax.set(xlabel="x (m)")
        fs.panel_title(ax, title, f"{N_EL} Timoshenko elements")
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        leg = ax2.legend(h1 + h2, l1 + l2, loc="center left" if load == "flap" else "upper center", fontsize=6.5,
                         frameon=True, framealpha=0.95)
        leg.get_frame().set_edgecolor("none")
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "coupled_stiffness_input.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    out = []
    for load in ("flap", "torque"):
        c = s["cases"][load]
        out.append(Check(f"{load}: engine and beamdyn tables against the thin-walled section, max |ΔU| / max |U|",
                         c["frame_difference"], None, 1e-12, "the same section", "", 1, 3))
    integral = "unit-load integral of the table's inverse"
    f, t = s["cases"]["flap"], s["cases"]["torque"]
    out += [Check("Tip flap deflection under the flap force", f["tip"]["beamdyn"][0], f["exact"][0], 1e-3, integral,
                  "mm", 1e3, 5),
            Check("Tip twist under the flap force (bend-twist coupling)", f["tip"]["beamdyn"][1], f["exact"][1], 1e-6,
                  integral, "mrad", 1e3, 5),
            Check("Tip twist under the torque", t["tip"]["beamdyn"][1], t["exact"][1], 1e-6, integral, "mrad", 1e3, 5),
            Check("Reciprocity: twist per flap force against deflection per torque",
                  s["reciprocity"]["twist_per_flap_force"], s["reciprocity"]["deflection_per_torque"], 1e-9,
                  "Maxwell-Betti", "rad/N", 1, 6)]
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
    for load, c in s["cases"].items():
        print(load, {k: np.round(v, 7).tolist() for k, v in c["tip"].items()}, "exact", np.round(c["exact"], 7).tolist())
    print(s["reciprocity"])
    enforce(s)
