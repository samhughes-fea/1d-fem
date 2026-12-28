# examples/thin_walled/03_ply_failure/run.py
"""Ply failure margins of a composite box spar at the beam's Gauss points.

Run from the repository root::

    python examples/thin_walled/03_ply_failure/run.py

The box spar of ``box_spar`` (0.6 x 0.3 m, 12-ply carbon caps, +-45 webs, 6 m) carries a
flapwise tip force and a torque. With ``ply_strength.txt`` in the job, 1d-fem checks every
ply at every Gauss point of every element by four criteria (maximum stress, Tsai-Wu,
Hashin, Puck) and writes ``ply_failure.csv``. The run is linear, so the smallest reserve
factor ``1 / exposure`` is the first-ply-failure load factor. The same spar is solved with
thin-walled sections and with the section meshed in 2D.

On the 2D section each web stands on the face of the cap it meets, so the mesh has a
re-entrant corner at every web foot. The stresses there are singular: the largest exposure
in that corner grows as the mesh is refined (Tsai-Wu 0.42, 0.58 and 0.77 with 1, 2 and 4
element rows per ply), so it is not a strength result. The 2D first-ply failure is taken
outside a zone of ``CORNER_ZONE`` (10 mm) round each web foot, where every mesh and the
tied joint give the same exposures; the corner's own peak is kept in ``summary.json`` as
``2d_corner`` and marked on the figures, not hidden.

Writes ``jobs/`` and ``results/`` (not tracked), and the figures and ``summary.json`` next
to this file.
"""

from __future__ import annotations

import csv
import json
import logging
import os
import sys
from typing import Dict, List

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if p not in sys.path:
        sys.path.insert(0, p)

from checks import Check, enforce, record  # noqa: E402
from thin_walled_jobs import CantileverSpec, Material, SectionSpec, build_analysis, results_dir, write_job, write_supports  # noqa: E402

from onedfem.pre_processing.parsing.ply_strength_parser import format_ply_strength_file, strength_columns  # noqa: E402
from anisotropic_section_model.ply_failure import CRITERIA, material_strength  # noqa: E402

CFRP = Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
# carbon-epoxy strengths (T300/914-like) and Puck's carbon parameters
STRENGTH = material_strength(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6, p_TL_t=0.35, p_TL_c=0.30, p_TT=0.25)
B, H, T_PLY = 0.6, 0.3, 0.5e-3
L, N_EL = 6.0, 24
LOAD = [0.0, 0.0, 20e3, 5e3, 0.0, 0.0]      # flapwise tip force (z) and torque, N and N m
NAMES = {"max_stress": "maximum stress", "tsai_wu": "Tsai-Wu", "hashin": "Hashin", "puck": "Puck"}
COLOURS = {"max_stress": "#8b8a83", "tsai_wu": "#2a78d6", "hashin": "#eb6834", "puck": "#1baf7a"}
WALLS = {"1": "bottom cap", "2": "rear web", "3": "top cap", "4": "front web"}
CORNER_ZONE = 0.010     # m: the 2D first-ply failure is taken this far or more from every web foot
CORNER_NOTE = ("singular re-entrant corner at the web foot: grows with mesh refinement, not a strength result; "
               "the 2D first-ply failure is taken outside it")


def section() -> SectionSpec:
    cap = [(1, a, T_PLY) for a in (45, -45, 0, 0, 0, 0, 0, 0, 0, 0, -45, 45)]   # 6 mm
    web = [(1, a, T_PLY) for a in (45, -45, -45, 45)]                          # 2 mm
    return SectionSpec(
        points={1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
        walls=[(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 1), (4, 4, 1, 2)],
        materials={1: CFRP}, laminates={1: cap, 2: web}, n_sub=4)


def run_case(work: str, kind: str) -> List[dict]:
    """Solve the spar with ``kind`` sections ("thin_walled" or "2d"); rows of ``ply_failure.csv``."""
    from onedfem.workflow_orchestrator.run_job import process_job

    spec = CantileverSpec(L, N_EL, "LinearTimoshenkoBeamElement3D", section(), LOAD)
    job = os.path.join(work, "jobs", kind)
    write_job(job, spec)
    write_supports(job, spec)
    if kind == "2d":
        from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
        from anisotropic_section_model.solid.mesh import SectionMesh

        an = build_analysis(spec.section)
        mesh = SectionMesh.from_thin_walled(an.section, an.laminates, elements_along=12)
        write_section_mesh_2d(os.path.join(job, "section_mesh_2d.txt"), {1: mesh})
        os.remove(os.path.join(job, "section_geometry.txt"))
    with open(os.path.join(job, "ply_strength.txt"), "w", encoding="utf-8") as f:
        f.write(format_ply_strength_file({1: STRENGTH}))
    res = results_dir(os.path.join(work, "results", kind))
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "secondary_results", "ply_failure", "ply_failure.csv"), newline="",
              encoding="utf-8") as f:
        return list(csv.DictReader(f))


def first_ply_failure(rows: List[dict]) -> Dict[str, dict]:
    """Per criterion: the largest exposure, its load factor (``1 / exposure``), mode and place."""
    out = {}
    for c in CRITERIA:
        r = max(rows, key=lambda r: float(r[c]))
        f = float(r[c])
        mode = r.get(f"{c}_mode", "") or ""
        place = WALLS.get(r["wall_id"], f"section element {r['section_element']}") if r["wall_id"] else \
            f"section element {r['section_element']}"
        out[c] = {"exposure": f, "load_factor": 1.0 / f, "mode": mode, "x": float(r["x"]), "place": place,
                  "ply": r["ply"], "y": float(r["y"]), "z": float(r["z"])}
    return out


def corner_distance(r: dict) -> float:
    """Distance of a row's ``(y, z)`` from the nearest web foot (the wall mid-lines' corners)."""
    return float(np.hypot(abs(float(r["y"])) - B / 2, abs(float(r["z"])) - H / 2))


def split_corners(rows: List[dict]) -> tuple:
    """2D rows ``(outside, inside)`` the ``CORNER_ZONE`` round the web feet."""
    inside = [r for r in rows if corner_distance(r) < CORNER_ZONE]
    return [r for r in rows if corner_distance(r) >= CORNER_ZONE], inside


def hand_check(x: float) -> Dict[str, float]:
    """The worst ply of the rear web at the root Gauss point ``x``, by hand.

    Independent of the section provider: classical thin-walled theory for the wall forces and
    classical laminate theory for the ply stresses. Each wall acts as a membrane with its
    laminate's axial stiffness ``1 / a11`` and no hoop force. The flapwise force gives the
    open-section shear flow at the corner, ``V (EA)_cap (B/2)(H/2) / EI`` (zero at the cap
    centres by symmetry), the torque adds ``T / 2A``, and the bending moment ``V (L - x)``
    puts the web's bottom end in tension. The ply strains follow from the web's membrane
    compliance, the ply stresses from the reduced stiffness ``Q``. Wall bending is left out.
    Returns the largest exposure over the web's +45 and -45 plies for maximum stress,
    Tsai-Wu (``F12* = -0.5``) and Hashin matrix tension.
    """
    m, st = CFRP, STRENGTH.strength
    nu21 = m.nu12 * m.E2 / m.E1
    d = 1.0 - m.nu12 * nu21
    Q = np.array([[m.E1 / d, m.nu12 * m.E2 / d, 0.0], [m.nu12 * m.E2 / d, m.E2 / d, 0.0], [0.0, 0.0, m.G12]])

    def to_ply(theta: float) -> np.ndarray:     # engineering strains, wall axes (x, s) to ply axes
        c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
        return np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])

    def compliance(angles) -> np.ndarray:
        return np.linalg.inv(sum(to_ply(a).T @ Q @ to_ply(a) * T_PLY for a in angles))

    lam = {k: [a for _, a, _ in v] for k, v in section().laminates.items()}
    a_cap, a_web = compliance(lam[1]), compliance(lam[2])
    ea_cap, ea_web = 1.0 / a_cap[0, 0], 1.0 / a_web[0, 0]
    ei = 2 * ea_cap * B * (H / 2) ** 2 + 2 * ea_web * H ** 3 / 12
    V, T = LOAD[2], LOAD[3]
    q = V * ea_cap * (B / 2) * (H / 2) / ei + T / (2 * B * H)
    eps_x = V * (L - x) * (H / 2) / ei
    eps = a_web @ np.array([eps_x / a_web[0, 0], 0.0, q])
    F1, F2 = 1 / st.Xt - 1 / st.Xc, 1 / st.Yt - 1 / st.Yc
    F11, F22, F66 = 1 / (st.Xt * st.Xc), 1 / (st.Yt * st.Yc), 1 / st.S12 ** 2
    F12 = -0.5 * np.sqrt(F11 * F22)
    out = {"max_stress": 0.0, "tsai_wu": 0.0, "hashin": 0.0}
    for theta in (45, -45):
        s1, s2, t12 = Q @ (to_ply(theta) @ eps)
        out["max_stress"] = max(out["max_stress"], s1 / st.Xt if s1 > 0 else -s1 / st.Xc,
                                s2 / st.Yt if s2 > 0 else -s2 / st.Yc, abs(t12) / st.S12)
        a = F11 * s1 ** 2 + F22 * s2 ** 2 + F66 * t12 ** 2 + 2 * F12 * s1 * s2
        b = F1 * s1 + F2 * s2
        out["tsai_wu"] = max(out["tsai_wu"], 2 * a / (-b + np.sqrt(b * b + 4 * a)))
        if s2 > 0:
            out["hashin"] = max(out["hashin"], float(np.sqrt((s2 / st.Yt) ** 2 + (t12 / st.S12) ** 2)))
    return {k: float(v) for k, v in out.items()}


def checks(result: dict) -> list:
    """The example's checks against its references (V19): the hand calculation of the worst ply."""
    src = "hand calculation: thin-walled shear flows and classical laminate theory"
    h = result["hand_check"]
    return [Check(f"{NAMES[c][:1].upper() + NAMES[c][1:]} exposure, rear web at the root, thin-walled", h[c]["thin_walled"], h[c]["by_hand"],
                  0.02, src) for c in ("max_stress", "tsai_wu", "hashin")]


def along_span(rows: List[dict]) -> Dict[str, np.ndarray]:
    """Per Gauss point (sorted by x): the largest exposure over the section, per criterion."""
    by_x: Dict[float, Dict[str, float]] = {}
    for r in rows:
        d = by_x.setdefault(float(r["x"]), {c: 0.0 for c in CRITERIA})
        for c in CRITERIA:
            d[c] = max(d[c], float(r[c]))
    xs = np.array(sorted(by_x))
    return {"x": xs, **{c: np.array([by_x[x][c] for x in xs]) for c in CRITERIA}}


def contour_coordinates(r: dict) -> tuple:
    """``(contour distance, n)`` of a row: from its wall and ``s`` (thin-walled rows), or from
    the nearest wall mid-line of the box to its ``(y, z)`` (2D section rows)."""
    if r["wall_id"]:
        w = r["wall_id"]
        return _OFFSETS[w] + float(r["s"]), float(r["n"])
    y, z = float(r["y"]), float(r["z"])
    # walls: 1 bottom (+y), 2 rear web (+z), 3 top (-y), 4 front web (-z); n = x cross s points inward
    d = {"1": abs(z + H / 2), "2": abs(y - B / 2), "3": abs(z - H / 2), "4": abs(y + B / 2)}
    w = min(d, key=d.get)
    s_, n = {"1": (y + B / 2, z + H / 2), "2": (z + H / 2, B / 2 - y),
             "3": (B / 2 - y, H / 2 - z), "4": (H / 2 - z, y + B / 2)}[w]
    return _OFFSETS[w] + s_, n


_OFFSETS = {"1": 0.0, "2": B, "3": B + H, "4": 2 * B + H}


def figures(tw: List[dict], so: List[dict], out_dir: str) -> None:
    """Exposure along the span at every Gauss point, and maps of the exposure over every ply
    face (thin-walled) or quadrature point (2D) of the root Gauss point's section, unrolled."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8), sharey=True)
    so_out, so_in = split_corners(so)
    zone = f"{CORNER_ZONE * 1e3:.0f} mm"
    for ax, rows, title, note in ((axes[0], tw, "Thin-walled sections",
                                   "largest exposure over the section at each Gauss point"),
                                  (axes[1], so_out, "2D sections",
                                   f"largest exposure outside {zone} of the web feet (filled) and inside (hollow)")):
        a = along_span(rows)
        for c in CRITERIA:
            fs.gauss(ax, a["x"], a[c], color=COLOURS[c], label=NAMES[c], ms=3.4)
        ax.set(xlabel="span x at the beam Gauss points (m)")
        fs.panel_title(ax, title, note)
    corner = along_span(so_in)
    for c in CRITERIA:
        fs.projected(axes[1], corner["x"], corner[c], color=COLOURS[c], ms=3.4)
    axes[0].set_ylabel("exposure (1 / first-ply-failure load factor)")
    axes[0].legend(loc="upper right")
    fs.marks_legend(axes[1], ("gauss", "projected"), loc="upper right",
                    labels={"gauss": f"beam Gauss point, outside {zone} of the web feet",
                            "projected": "beam Gauss point, inside: a singular corner,\n"
                                         "grows with mesh refinement"})
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "exposure_along_span.png"))

    # the root Gauss point: exposure on every ply face / quadrature point, around the unrolled contour
    fig, axes = plt.subplots(2, 2, figsize=(12, 5.6), sharex=True, sharey="row")
    for i, (rows, label) in enumerate(((tw, "thin-walled: every ply face at points along each wall"),
                                       (so, "2D section: every quadrature point of the section mesh"))):
        g0 = min(float(r["x"]) for r in rows)
        root = [r for r in rows if float(r["x"]) == g0]
        cn = np.array([contour_coordinates(r) for r in root])
        for j, c in enumerate(("tsai_wu", "puck")):
            ax = axes[i, j]
            e = np.array([float(r[c]) for r in root])
            order = np.argsort(e)
            sc = ax.scatter(cn[order, 0], cn[order, 1] * 1e3, c=e[order], s=6 if i == 0 else 3, cmap="viridis",
                            vmin=0, vmax=max(e.max(), 1e-12), marker="s", lw=0)
            outside = np.ones(len(root), bool)
            if i == 1:
                outside = np.array([corner_distance(r) >= CORNER_ZONE for r in root])
                for o in list(_OFFSETS.values()) + [2 * (B + H)]:
                    ax.axvspan(o - CORNER_ZONE, o + CORNER_ZONE, color="#d4570b", alpha=0.12, lw=0)
                kc = int(np.argmax(np.where(outside, -np.inf, e)))
                ax.plot(cn[kc, 0], cn[kc, 1] * 1e3, "x", color="#d4570b", ms=7, mew=1.2)
                ax.annotate(f"corner {e[kc]:.3f}", (cn[kc, 0], cn[kc, 1] * 1e3), xytext=(8, -12),
                            textcoords="offset points", fontsize=7, color="#d4570b")
            k = int(np.argmax(np.where(outside, e, -np.inf)))
            ax.plot(cn[k, 0], cn[k, 1] * 1e3, "o", mfc="none", mec="#d4570b", ms=9, mew=1.4)
            ax.annotate(f"{e[k]:.3f}", (cn[k, 0], cn[k, 1] * 1e3), xytext=(8, 6), textcoords="offset points",
                        fontsize=7, color="#d4570b")
            for w, o in _OFFSETS.items():
                ax.axvline(o, color=fs.MUTED, lw=0.6)
                if i == 0:
                    ax.text(o + 0.02, 1.0, WALLS[w], transform=ax.get_xaxis_transform(), fontsize=6.5,
                            color=fs.MUTED, va="bottom")
            ax.grid(False)
            fig.colorbar(sc, ax=ax, pad=0.01, label=f"{NAMES[c]} exposure")
            if i == 1:
                ax.set_xlabel("contour distance (m)")
            if j == 0:
                ax.set_ylabel("n through the wall (mm)")
            ax.set_title(f"{NAMES[c]}, {label}", fontsize=8, pad=14 if i == 0 else 6)
    fig.suptitle(f"Root Gauss point (x = {min(float(r['x']) for r in tw):.3f} m): exposure over the unrolled "
                 f"section; circle = worst point; shaded: {CORNER_ZONE * 1e3:.0f} mm round each web foot, "
                 "a singular corner (cross: its peak, not a strength result)", x=0.01, ha="left")
    fig.tight_layout()
    fs.save(fig, os.path.join(out_dir, "figures", "root_contour.png"))


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    logging.disable(logging.WARNING)
    try:
        tw = run_case(work_dir, "thin_walled")
        so = run_case(work_dir, "2d")
    finally:
        logging.disable(logging.NOTSET)
    result = {"load": LOAD, "strength": strength_columns(STRENGTH),
              "thin_walled": first_ply_failure(tw)}
    so_out, so_in = split_corners(so)
    result["2d"] = first_ply_failure(so_out)
    result["2d_corner_zone"] = CORNER_ZONE
    result["2d_corner"] = {"note": CORNER_NOTE, **first_ply_failure(so_in)}
    x_root = min(float(r["x"]) for r in tw)
    hand = hand_check(x_root)
    result["hand_check"] = {c: {"by_hand": hand[c], "thin_walled": result["thin_walled"][c]["exposure"],
                                "difference": result["thin_walled"][c]["exposure"] / hand[c] - 1.0}
                            for c in hand}
    record(result, checks(result))
    if plot:
        figures(tw, so, out_dir)
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(result, f, indent=1)
    return result


if __name__ == "__main__":
    s = main()
    print(json.dumps(s, indent=1))
    enforce(s)
