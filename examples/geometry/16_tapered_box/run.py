"""A tapered composite box: the Resal effect and layup sensitivities of tapered sections.

Run from the repository root::

    python examples/geometry/16_tapered_box/run.py

A 4 m CFRP box cantilever, 0.4 m wide, whose depth falls linearly from 0.5 m at the root
to 0.2 m at the tip, under a 10 kN tip force along ``z``. Every element has its own
thin-walled section (the box at the element's mid-length) and the taper coupling of its
walls in ``section_taper.txt`` (``docs/u/U6_thin_walled_section_input.md``).

1. **Tip deflection.** In a tapered beam the inclined caps carry part of the shear (Resal):
   the webs see ``V_z - M_y h'/h`` rather than ``V_z``. The reference is the unit-load
   integral of the tapered beam, ``delta = int F_1^T K_t(x)^-1 F(x) dx``, with ``K_t`` the
   section stiffness at ``x`` plus its taper coupling, and Resal's own formula (``V_z``
   replaced by ``V_z - M_y h'/h`` on the untapered section). The same mesh without
   ``section_taper.txt`` (a stepped, piecewise prismatic beam) converges to the beam
   without the Resal effect, and shows its size.
2. **Layup sensitivities of the tapered sections.** The derivatives of the tip deflection
   and the compliance with respect to cap and web ply angles and thicknesses
   (``layup_sensitivity.txt``), which differentiate the taper coupling through its split by
   laminate (``[Section_Taper_Laminate]``), against central differences of re-solved jobs.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import csv
import json
import logging
import os
import sys
from typing import Dict, List, Optional

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402
from thin_walled_jobs import Material, _card, results_dir  # noqa: E402

from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter  # noqa: E402
from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file  # noqa: E402

CFRP = Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
T_PLY = 0.5e-3
WIDTH, H_ROOT, H_TIP, L = 0.4, 0.5, 0.2, 4.0
P = 10e3                                        # tip force along z, N
ELEMENT = "LinearTimoshenkoBeamElement3D"
N_EL = 16
MESHES = (2, 4, 8, 16, 32)
CAP, WEB = 1, 2                                 # laminate ids
CAP_PLIES = (45.0, -45.0, 0.0, 0.0, 0.0, 0.0, -45.0, 45.0)
WEB_PLIES = (45.0, -45.0, -45.0, 45.0)
PARAMS = [LayupParameter(CAP, 2, "thickness"), LayupParameter(CAP, 0, "angle"), LayupParameter(CAP, 1, "angle"),
          LayupParameter(WEB, 0, "thickness"), LayupParameter(WEB, 0, "angle")]


def depth(x):
    return H_ROOT + (H_TIP - H_ROOT) * np.asarray(x) / L


def laminates(changes: Optional[Dict[LayupParameter, float]] = None) -> Dict[int, list]:
    lams = {CAP: [(1, a, T_PLY) for a in CAP_PLIES], WEB: [(1, a, T_PLY) for a in WEB_PLIES]}
    for prm, dv in (changes or {}).items():
        mid, ang, t = lams[prm.laminate_id][prm.ply]
        lams[prm.laminate_id][prm.ply] = (mid, ang + dv, t) if prm.kind == "angle" else (mid, ang, t + dv)
    return lams


def wall_laminates(lams: Dict[int, list]):
    from anisotropic_section_model.thin_walled import WallLaminate
    from laminate_constitutive_model import Ply

    card = _card(CFRP)
    return {lid: WallLaminate([Ply(card, t, a) for _, a, t in plies]) for lid, plies in lams.items()}


def box(h: float):
    """The box's wall lines at depth ``h``: caps (laminate 1) at ``z = -h/2, +h/2``, webs (2) at ``y = +-b/2``."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall

    b = WIDTH
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, CAP), MidlineWall(2, 2, 3, WEB), MidlineWall(3, 3, 4, CAP), MidlineWall(4, 4, 1, WEB)]
    return MidlineGeometry({k: np.array(v) for k, v in pts.items()}, walls)


# --------------------------------------------------------------------------- references
def section_stiffness(x: float, wl, taper: bool) -> np.ndarray:
    """6 x 6 section stiffness in beam axes ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi']``
    at ``x``, with the taper coupling of a short step around it if ``taper``."""
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis
    from anisotropic_section_model.thin_walled.taper import section_taper
    from onedfem.sections import B_FROM_BEAM

    K = ThinWalledSectionAnalysis(box(float(depth(x))), wl).stiffness
    if taper:
        d = 1e-3
        tp = section_taper(box(float(depth(x - d / 2))), box(float(depth(x + d / 2))), wl, d)
        K = K + B_FROM_BEAM.T @ tp.matrix() @ B_FROM_BEAM
    return K


def resultants(x: float, P_: float = 1.0) -> np.ndarray:
    """``[N, M_y, M_z, V_y, V_z, T]`` at ``x`` under the tip force ``P_`` along ``z``
    (the convention of ``ThinWalledSectionAnalysis``: an upward tip force gives ``M_y = -P (L - x)``)."""
    return np.array([0.0, -P_ * (L - x), 0.0, 0.0, P_, 0.0])


def unit_load_deflection(kind: str, n_gauss: int = 24) -> float:
    """Tip deflection under ``P``: ``kind`` ``"tapered"`` (taper coupling in the section),
    ``"prismatic"`` (none) or ``"resal"`` (Resal's ``V_z - M_y h'/h`` on the untapered section)."""
    wl = wall_laminates(laminates())
    xg, wg = np.polynomial.legendre.leggauss(n_gauss)
    xg, wg = 0.5 * L * (xg + 1), 0.5 * L * wg
    out = 0.0
    for x, w in zip(xg, wg):
        F1 = resultants(x)
        K = section_stiffness(x, wl, kind == "tapered")
        if kind == "resal":
            beta = (H_TIP - H_ROOT) / L / float(depth(x))
            F1 = F1.copy()
            F1[4] -= beta * F1[1]
        out += w * F1 @ np.linalg.solve(K, P * F1)
    return float(out)


# --------------------------------------------------------------------------- jobs
def write_job(job_dir: str, n: int, taper: bool, lams: Dict[int, list], params=None) -> str:
    from anisotropic_section_model.thin_walled.taper import section_taper
    from onedfem.pre_processing.parsing.section_taper_parser import format_section_taper_file

    if os.path.isdir(job_dir):
        import shutil

        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    xn = np.linspace(0.0, L, n + 1)
    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {x:.15g} 0 0\n" for i, x in enumerate(xn)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {ELEMENT} 2 2 2 2 2 2 2\n" for e in range(n)))
    # classical inputs are required by the parsers but unused with a thin-walled section
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n" + "".join(f"{e} 7e10 2.7e10 0.3 0\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} 1e-3 0.0 1e-8 1e-8 1e-9 0.8333 0.0\n" for e in range(n)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n" f"{L:g} 0 0 0 0 {P:g} 0 0 0\n")
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))))
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n")
    m = CFRP
    w("laminate.txt", "[Ply_Material]\n[material_id] [E1] [E2] [G12] [nu12] [G13] [G23] [rho]\n"
      f"1 {m.E1:.9g} {m.E2:.9g} {m.G12:.9g} {m.nu12:.9g} {m.G13:.9g} {m.G23:.9g} {m.rho:.9g}\n"
      "[Laminate]\n[laminate_id] [ply] [material_id] [angle_deg] [thickness]\n"
      + "".join(f"{lid} {k + 1} {mid} {a:.12g} {t:.12g}\n" for lid, plies in lams.items()
                for k, (mid, a, t) in enumerate(plies)))
    geo = ["[Section_Point]", "[section_id] [point_id] [y] [z]"]
    walls = ["[Section_Wall]", "[section_id] [wall_id] [point_start] [point_end] [laminate_id]"]
    for e in range(n):
        g = box(float(depth(0.5 * (xn[e] + xn[e + 1]))))
        geo += [f"{e + 1} {p} {y:.15g} {z:.15g}" for p, (y, z) in g.points.items()]
        walls += [f"{e + 1} {wl.wall_id} {wl.start} {wl.end} {wl.laminate_id}" for wl in g.walls]
    w("section_geometry.txt", "\n".join(geo + walls) + "\n[Section_Mesh]\n[section_id] [n_sub]\n"
      + "".join(f"{e + 1} 2\n" for e in range(n)))
    w("element_section.txt", "[Element_Section]\n[element_id] [section_id]\n" + "".join(f"{e} {e + 1}\n" for e in range(n)))
    if taper:
        wl = wall_laminates(lams)
        w("section_taper.txt", format_section_taper_file(
            {e: section_taper(box(float(depth(xn[e]))), box(float(depth(xn[e + 1]))), wl, xn[e + 1] - xn[e])
             for e in range(n)}))
    if params:
        w("layup_sensitivity.txt", format_layup_sensitivity_file(
            params, [Response("displacement", n, "UZ"), Response("compliance")]))
    return job_dir


def run(job_dir: str, work: str) -> str:
    from onedfem.workflow_orchestrator.run_job import process_job

    res = results_dir(os.path.join(work, "results", os.path.basename(job_dir)))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    return res


def displacements(res: str, n: int) -> np.ndarray:
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(n + 1, -1)


def sensitivities(res: str) -> Dict[str, Dict[str, dict]]:
    out: Dict[str, Dict[str, dict]] = {}
    with open(os.path.join(res, "secondary_results", "sensitivity", "layup_sensitivity.csv"), newline="",
              encoding="utf-8") as f:
        for r in csv.DictReader(f):
            out.setdefault(r["response"], {})[r["parameter"]] = r
    return out


def value(rows, response: str) -> float:
    return float(next(iter(rows[response].values()))["response_value"])


def study(work: str) -> dict:
    jobs = os.path.join(work, "jobs")
    ref = {k: unit_load_deflection(k) for k in ("tapered", "prismatic", "resal")}
    conv: Dict[str, List[dict]] = {"tapered": [], "stepped": []}
    shapes = {}
    for n in MESHES:
        for kind in ("tapered", "stepped"):
            U = displacements(run(write_job(os.path.join(jobs, f"{kind}_{n}"), n, kind == "tapered", laminates()),
                                  work), n)
            conv[kind].append({"n_el": n, "tip": float(U[-1, 2])})
            if n == N_EL:
                shapes[kind] = U[:, :6].tolist()
    base = sensitivities(run(write_job(os.path.join(jobs, "sens"), N_EL, True, laminates(), PARAMS), work))
    sens = []
    for prm in PARAMS:
        h = 1e-3 if prm.kind == "angle" else 1e-7
        rp = sensitivities(run(write_job(os.path.join(jobs, f"fd_{prm.label}_p"), N_EL, True,
                                         laminates({prm: +h}), [prm]), work))
        rm = sensitivities(run(write_job(os.path.join(jobs, f"fd_{prm.label}_m"), N_EL, True,
                                         laminates({prm: -h}), [prm]), work))
        for resp, by_param in base.items():
            d = float(by_param[prm.label]["derivative"])
            fd = (value(rp, resp) - value(rm, resp)) / (2 * h)
            sens.append({"parameter": prm.label, "kind": prm.kind, "response": resp, "analytic": d,
                         "central_difference": fd, "relative_error": abs(d - fd) / max(abs(fd), 1e-300)})
    return {"n_el": N_EL, "reference": ref, "convergence": conv, "shapes": shapes, "sensitivities": sens}


def pretty(label: str) -> str:
    """``L1.p3.thickness`` as ``cap ply 3 (0°)\nthickness``."""
    lam, ply, kind = label.split(".")
    lid, k = int(lam[1:]), int(ply[1:])
    angle = (CAP_PLIES if lid == CAP else WEB_PLIES)[k - 1]
    return f"{'cap' if lid == CAP else 'web'} ply {k} ({angle:g}°)\n{kind}"


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Deflections are the elements' shape functions; meshes and derivatives are markers;
    the unit-load integrals are references."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs
    from onedfem.post_processing.graphical_visualisers.beam_field_sampling import beam_curve

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    xn = np.linspace(0.0, L, s["n_el"] + 1)
    for j, (kind, label) in enumerate((("tapered", "with section_taper.txt"), ("stepped", "stepped (no taper)"))):
        U = np.array(s["shapes"][kind])
        c = fs.colour("", j)
        xs, ws = beam_curve(xn, U, 2, ELEMENT)
        ax.plot(xs, 1e3 * ws, color=c, lw=1.4, label=f"w, {label}")
        ax.plot(xn, 1e3 * U[:, 2], "^", ls="none", color=c, ms=3.5)
    ax.plot([L], [1e3 * s["reference"]["tapered"]], "D", mfc="white", mec=fs.INK, ms=7,
            label="tip, unit-load integral with taper")
    ax.plot([L], [1e3 * s["reference"]["prismatic"]], "s", mfc="white", mec=fs.INK, ms=7,
            label="tip, unit-load integral without")
    ax.set(xlabel="x (m)", ylabel="deflection w (mm)")
    fs.panel_title(ax, "Deflection along the span", f"{s['n_el']} Timoshenko elements, 10 kN at the tip")
    ax.legend(loc="upper left", fontsize=7)

    ax = axes[1]
    for j, (kind, refkey, label) in enumerate((("tapered", "tapered", "with taper, against its integral"),
                                               ("stepped", "prismatic", "stepped, against the integral without"))):
        n = np.array([c["n_el"] for c in s["convergence"][kind]], dtype=float)
        err = [abs(c["tip"] / s["reference"][refkey] - 1) for c in s["convergence"][kind]]
        fs.solves(ax, n, err, color=fs.colour("", j), label=label)
    resal = abs(s["reference"]["prismatic"] / s["reference"]["tapered"] - 1)
    ax.axhline(resal, color=fs.MUTED, ls="--", lw=0.8, label="size of the Resal effect")
    ax.set(xscale="log", yscale="log", xticks=n, xlabel="elements", ylabel="|relative error| of the tip deflection")
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Mesh refinement", "one static job per mesh")
    ax.legend(loc="lower left", fontsize=7)

    ax = axes[2]
    rows = s["sensitivities"]
    labels = sorted({r["parameter"] for r in rows}, key=[r["parameter"] for r in rows].index)
    for j, resp in enumerate(sorted({r["response"] for r in rows})):
        sel = [r for r in rows if r["response"] == resp]
        xs = np.arange(len(sel)) + (j - 0.5) * 0.25
        fs.solves(ax, xs, [max(r["relative_error"], 1e-12) for r in sel], color=fs.colour("", j),
                  label=f"{'tip deflection' if resp.startswith('UZ') else resp}: analytic against central differences")
    ax.set(yscale="log", xticks=range(len(labels)), ylabel="|relative difference|")
    ax.set_xticklabels([pretty(lbl) for lbl in labels], fontsize=7)
    fs.panel_title(ax, "Layup sensitivities of the tapered sections", "each derivative against two re-solved jobs")
    ax.legend(loc="upper left", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "tapered_box.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    ref = s["reference"]
    tip = next(c["tip"] for c in s["convergence"]["tapered"] if c["n_el"] == s["n_el"])
    fine = s["convergence"]["tapered"][-1]
    step = s["convergence"]["stepped"][-1]
    integral = "unit-load integral of the tapered beam (this example)"
    return [
        Check(f"Tip deflection, {s['n_el']} tapered elements", tip, ref["tapered"], 1e-3, integral, "mm", 1e3, 5),
        Check(f"Tip deflection, {fine['n_el']} tapered elements", fine["tip"], ref["tapered"], 1e-4, integral,
              "mm", 1e3, 5),
        Check(f"Tip deflection, {fine['n_el']} tapered elements, Resal", fine["tip"], ref["resal"], 1e-4,
              "Resal: V_z - M_y h'/h in the webs", "mm", 1e3, 5),
        Check(f"Tip deflection, {step['n_el']} stepped elements (no taper)", step["tip"], ref["prismatic"], 1e-4,
              "unit-load integral without the taper coupling", "mm", 1e3, 5),
        Check("Layup sensitivities, worst |relative difference|", max(r["relative_error"] for r in s["sensitivities"]),
              None, 1e-4, "central differences of re-solved jobs", "%", 100, 3),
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
    print({k: f"{1e3 * v:.5f} mm" for k, v in s["reference"].items()})
    for kind, rows in s["convergence"].items():
        print(kind, [(c["n_el"], f"{1e3 * c['tip']:.5f}") for c in rows])
    for r in s["sensitivities"]:
        print(f"{r['response']:>12} {r['parameter']:>28}  {r['analytic']: .6e}  {r['central_difference']: .6e}  "
              f"{r['relative_error']:.1e}")
    enforce(s)
