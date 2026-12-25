"""One job read at every level of resolution: beam, Gauss point, node, wall and ply.

Run from the repository root::

    python examples/beam_theory/13_resolution_levels/run.py

A 4 m CFRP box cantilever (0.6 x 0.3 m, caps ``[45/-45/0_8/-45/45]``, webs
``[45/-45/-45/45]``) carries a 10 kN tip force along ``z``, on 16 Timoshenko elements with
a thin-walled section. One static job writes its results at five levels, and each is
checked against a reference worked out by hand:

1. **Beam.** The tip deflection, against the unit-load integral of the section's
   flexibility, ``int F_1^T C F dx``.
2. **Gauss points** (``tertiary_results/gaussian/section_forces``). The beam is statically
   determinate, so ``V_z = P`` and ``M_y = P (L - x)``; a linear Timoshenko element holds
   one moment, the value at its middle.
3. **Nodes** (``nodal_section_forces.csv``). The Gauss values projected to the nodes:
   shown against the exact moment, to make the projection's own error visible.
4. **Walls** (``wall_stresses.csv``). The axial stress resultant ``N_xx`` around the
   section at the root element's middle, against ``N_xx = (A_11 - A_12^2 / A_22) eps_x``
   with ``eps_x = eps - z kappa_y`` from the beam strains and ``A`` from classical laminate
   theory of each wall (free hoop stress, balanced walls). The section's walls are joined
   at the corners and push on each other a little there, which the hand value leaves out.
5. **Plies.** The fibre stress ``sigma_11`` through the bottom cap at its centre, against
   classical laminate theory by hand: the wall's mid-plane and bending strains (``N_ss =
   M_ss = 0``) and each ply's reduced stiffness. The corners hold the cap's cross-bending a
   little, which again the hand value leaves out.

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
from thin_walled_jobs import CantileverSpec, Material, SectionSpec, build_analysis, run as run_job  # noqa: E402

CFRP = Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
B, H = 0.6, 0.3
L, N_EL = 4.0, 16
P = 10e3
T_PLY = 0.5e-3
CAP = (45.0, -45.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -45.0, 45.0)
WEB = (45.0, -45.0, -45.0, 45.0)
ELEMENT = "LinearTimoshenkoBeamElement3D"


def section() -> SectionSpec:
    return SectionSpec(
        points={1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
        walls=[(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 1), (4, 4, 1, 2)],  # bottom cap, rear web, top cap, front web
        materials={1: CFRP}, laminates={1: [(1, a, T_PLY) for a in CAP], 2: [(1, a, T_PLY) for a in WEB]}, n_sub=4)


# --------------------------------------------------------------------------- hand calculations
def ply_q() -> np.ndarray:
    m = CFRP
    nu21 = m.nu12 * m.E2 / m.E1
    d = 1 - m.nu12 * nu21
    return np.array([[m.E1 / d, m.nu12 * m.E2 / d, 0.0], [m.nu12 * m.E2 / d, m.E2 / d, 0.0], [0.0, 0.0, m.G12]])


def q_bar(theta: float) -> np.ndarray:
    """Reduced stiffness of a ply at ``theta`` degrees in wall axes ``(x, s)``, engineering shear."""
    c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
    T = np.array([[c * c, s * s, 2 * c * s], [s * s, c * c, -2 * c * s], [-c * s, c * s, c * c - s * s]])
    R = np.diag([1.0, 1.0, 2.0])
    return np.linalg.inv(T) @ ply_q() @ R @ T @ np.linalg.inv(R)


def abd(plies) -> tuple:
    """``A`` and ``D`` of a laminate (symmetric, so ``B = 0``), plies listed from ``n = -t/2``."""
    t = T_PLY * len(plies)
    zs = -t / 2 + T_PLY * np.arange(len(plies) + 1)
    A = sum(q_bar(a) * (zs[k + 1] - zs[k]) for k, a in enumerate(plies))
    D = sum(q_bar(a) * (zs[k + 1] ** 3 - zs[k] ** 3) / 3 for k, a in enumerate(plies))
    return A, D


def wall_axial_stiffness(plies) -> float:
    """``A_11 - A_12^2 / A_22``: the axial membrane stiffness with the hoop stress free."""
    A, _ = abd(plies)
    return float(A[0, 0] - A[0, 1] ** 2 / A[1, 1])


def cap_ply_sigma11(eps: float, kappa_y: float, n: float, ply: int) -> float:
    """Fibre stress through the bottom cap (wall line at ``z = -H/2``, ``n`` outward is ``-z``)
    at its centre: mid-plane strain ``eps_x0 = eps + (H/2) kappa_y`` and wall curvature
    ``kappa_x = kappa_y``, with ``N_ss = M_ss = 0`` giving ``eps_s0`` and ``kappa_s``."""
    A, D = abd(CAP)
    ex0 = eps + (H / 2) * kappa_y
    es0 = -A[0, 1] / A[1, 1] * ex0
    kx = kappa_y
    ks = -D[0, 1] / D[1, 1] * kx
    ex, es = ex0 - n * kx, es0 - n * ks
    c, s = np.cos(np.radians(CAP[ply])), np.sin(np.radians(CAP[ply]))
    sxx, sss, txs = q_bar(CAP[ply]) @ [ex, es, 0.0]
    return float(c * c * sxx + s * s * sss + 2 * c * s * txs)


# --------------------------------------------------------------------------- the job and its levels
def read_csv(path: str) -> list:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def study(work: str) -> dict:
    sec = section()
    an = build_analysis(sec)
    res = run_job(CantileverSpec(L, N_EL, ELEMENT, sec, [0.0, 0.0, P, 0.0, 0.0, 0.0]), work, "box")
    out_dir = os.path.join(work, "results", "box")
    # 1. beam
    C = an.flexibility
    xg, wg = np.polynomial.legendre.leggauss(8)
    xg, wg = 0.5 * L * (xg + 1), 0.5 * L * wg
    F = lambda x: np.array([0.0, P * (L - x), 0.0, 0.0, P, 0.0])        # N, M_y, M_z, V_y, V_z, T  # noqa: E731
    tip_exact = float(sum(w * F(x) @ C @ F(x) for x, w in zip(xg, wg)) / P)
    # 2. Gauss points
    gp = read_csv(os.path.join(out_dir, "secondary_results", "gaussian", "gauss_points.csv"))
    gauss = []
    for e in range(N_EL):
        rows = read_csv(os.path.join(out_dir, "tertiary_results", "gaussian", "section_forces",
                                     f"section_forces_elem_{e:06d}.csv"))
        xs = [float(g["x"]) for g in gp if int(g["element_id"]) == e]
        for x, r in zip(xs, rows):
            gauss.append({"element": e, "x": x, "Vz": float(r["Vz"]), "My": float(r["My"])})
    # 3. nodes
    nodal = [{"x": L * i / N_EL, "Vz": float(r["Vz"]), "My": float(r["My"])}
             for i, r in enumerate(read_csv(os.path.join(out_dir, "tertiary_results", "nodal", "nodal_section_forces.csv")))]
    # 4. walls, root element
    e = np.linalg.solve(an.stiffness, F(0.5 * L / N_EL))
    walls = []
    seen = set()
    for r in res.wall_rows:
        if r["element_id"] != "0":
            continue
        key = (r["wall_id"], r["s"])
        if key in seen:
            continue
        seen.add(key)
        y, z = float(r["y"]), float(r["z"])
        lam = CAP if r["wall_id"] in ("1", "3") else WEB
        walls.append({"wall": int(r["wall_id"]), "s": float(r["s"]), "y": y, "z": z, "N_xx": float(r["N_xx"]),
                      "hand": wall_axial_stiffness(lam) * (e[0] - z * e[1])})
    # 5. plies, bottom cap centre
    plies = [{"ply": int(r["ply"]), "n": float(r["n"]), "sigma_11": float(r["sigma_11"]),
              "hand": cap_ply_sigma11(e[0], e[1], float(r["n"]), int(r["ply"]))}
             for r in res.wall_rows if r["element_id"] == "0" and r["wall_id"] == "1" and abs(float(r["y"])) < 1e-12]
    return {"n_el": N_EL, "tip": float(res.U[-1, 2]), "tip_exact": tip_exact, "beam_strains": e.tolist(),
            "gauss": gauss, "nodal": nodal, "walls": walls, "plies": plies}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Gauss values are small solid circles, element values filled squares, projected nodal
    values hollow circles (the B2 marks); wall and ply values are the job's recovery points;
    the hand calculations are analytic lines."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    ax = axes[0]
    x = np.linspace(0.0, L, 2)
    fs.analytic(ax, x, P * (L - x) / 1e3, label="statics, P (L − x)")
    g = s["gauss"]
    fs.gauss(ax, [p["x"] for p in g], [p["My"] / 1e3 for p in g], label="Gauss points")
    mids = (np.arange(s["n_el"]) + 0.5) * L / s["n_el"]
    ax.plot(mids, [g[2 * e]["My"] / 1e3 for e in range(s["n_el"])], "s", ls="none", color=fs.INK, ms=4,
            label="element value")
    fs.projected(ax, [p["x"] for p in s["nodal"]], [p["My"] / 1e3 for p in s["nodal"]], label="projected to nodes")
    ax.set(xlabel="x (m)", ylabel="M_y (kN m)")
    fs.panel_title(ax, "Gauss points and nodes", f"{s['n_el']} Timoshenko elements: one moment each")
    ax.legend(loc="upper right", fontsize=7)

    ax = axes[1]
    names = {1: "bottom cap", 2: "rear web", 3: "top cap", 4: "front web"}
    for j, wall in enumerate((1, 2, 3, 4)):
        rows = sorted([w for w in s["walls"] if w["wall"] == wall], key=lambda w: w["s"])
        c = fs.colour("", j)
        ax.plot([w["s"] for w in rows], [w["N_xx"] / 1e3 for w in rows], "^", ls="none", color=c, ms=4,
                label=f"{names[wall]}, wall_stresses.csv")
        ax.plot([w["s"] for w in rows], [w["hand"] / 1e3 for w in rows], color=fs.INK, ls=":", lw=0.9,
                label="(A₁₁ − A₁₂²/A₂₂) ε_x, by hand" if j == 0 else None)
    ax.set(xlabel="s along the wall (m)", ylabel="N_xx (kN/m)")
    fs.panel_title(ax, "Walls, root element", "axial stress resultant around the box")
    ax.legend(loc="center right", fontsize=6.5)

    ax = axes[2]
    pl = s["plies"]
    ax.plot([p["sigma_11"] / 1e6 for p in pl], [1e3 * p["n"] for p in pl], "^", ls="none", color=fs.colour("", 0),
            ms=4, label="ply faces, wall_stresses.csv")
    ax.plot([p["hand"] / 1e6 for p in pl], [1e3 * p["n"] for p in pl], color=fs.INK, ls=":", lw=0.9,
            label="classical laminate theory, by hand")
    ax.set(xlabel="σ₁₁ (MPa)", ylabel="n through the cap (mm), negative outward")
    fs.panel_title(ax, "Plies, bottom cap centre", "0° plies carry the bending; ±45° plies little")
    ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "resolution_levels.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    PL = P * L
    mids = [(e + 0.5) * L / s["n_el"] for e in range(s["n_el"])]
    gauss_err = max(abs(g["My"] - P * (L - mids[g["element"]])) / PL for g in s["gauss"])
    shear_err = max(abs(g["Vz"] - P) / P for g in s["gauss"])
    wall_err = max(abs(w["N_xx"] - w["hand"]) for w in s["walls"]) / max(abs(w["hand"]) for w in s["walls"])
    ply_err = max(abs(p["sigma_11"] - p["hand"]) for p in s["plies"]) / max(abs(p["hand"]) for p in s["plies"])
    return [
        Check("1 beam: tip deflection", s["tip"], s["tip_exact"], 2e-3, "unit-load integral of the section flexibility",
              "mm", 1e3, 5),
        Check("2 Gauss points: M_y against P (L − x) at the element middles, / P L", gauss_err, None, 1e-9, "statics",
              "", 1, 3),
        Check("2 Gauss points: V_z against P, worst", shear_err, None, 1e-9, "statics", "", 1, 3),
        Check("4 walls: N_xx around the section, worst / largest", wall_err, None, 1e-5,
              "hoop-free wall stiffness by hand", "", 1, 3),
        Check("5 plies: σ₁₁ through the bottom cap, worst / largest", ply_err, None, 1e-3,
              "classical laminate theory by hand", "", 1, 3),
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
    print(f"tip {1e3 * s['tip']:.4f} mm, unit-load integral {1e3 * s['tip_exact']:.4f} mm")
    print("root node M_y projected", s["nodal"][0]["My"], "exact", P * L)
    enforce(s)
