"""Why is 2D GBT's torsion-distortion mode of the thin box 3.6 % high?

The box of ``tests/test_gbt_2d_sections.py`` (0.3 x 0.12 m, 2 mm aluminium walls, 1.5 m
cantilever, 16 GBT elements) is run as a free-vibration job three ways:

- 2D GBT: the section meshed in 2D (``SectionMesh.from_thin_walled``), its distortional
  modes from ``solid.cross_section_modes``;
- thin-walled GBT: the same box as a thin-walled section;
- CalculiX: the same 2D section mesh extruded into ``C3D20R`` bricks (60 along the span),
  the reference (``validation/gbt_2d_box``).

Three suspected causes of the gap are switched one at a time:

1. through-thickness and along-wall discretisation of the 2D mesh (``rows_per_ply`` 1, 2,
   4 and ``elements_along`` 6, 12, 24): if the walls are too stiff in bending because one
   quadratic element spans the 2 mm wall, the gap falls as the mesh is refined;
2. Poisson restraint in the 2D modes (the in-plane problem is plane strain and the
   membrane hoop strain of the mode warping stays restrained, ASM's
   ``solid/cross_section_modes.py``): run with ``nu = 0``, where no restraint of that kind
   exists;
3. corners: mitred corners (``junctions="auto"``) against strips tied at their mid-line
   ends (``junctions="tie"``).

Every 2D variant is compared with a CalculiX model built from that same 2D mesh, so the
reference changes with the mesh too. Needs ``ccx`` on the PATH (about 15 minutes).
Writes ``summary.json`` and ``gbt_2d_box_study.png`` here::

    python validation/gbt_2d_box/study/run.py
"""

from __future__ import annotations

import json
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for p in (REPO, os.path.join(REPO, "examples", "_shared"), os.path.join(REPO, "validation", "iea15mw_sections")):
    if p not in sys.path:
        sys.path.insert(0, p)

import thin_walled_jobs as common  # noqa: E402

GBT = "LinearGBTBeamElement3D"
N_EL = 16
LENGTH = 1.5
MODES = 8
N_ALONG_CCX = 60
N_FREQ = 8


def box_section(nu: float):
    b, h, t = 0.3, 0.12, 2e-3
    E = 70e9
    G = 26.9e9 if nu == 0.3 else E / (2.0 * (1.0 + nu))
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [(1, 1, 2, 1), (2, 2, 3, 1), (3, 3, 4, 1), (4, 4, 1, 1)]
    mat = {1: common.Material(E, E, G, nu, G, G, 2700.0)}
    return common.SectionSpec(pts, walls, mat, {1: [(1, 0.0, t)]}, n_sub=4)


def box_mesh(nu: float, rows_per_ply: int, elements_along: int, junctions: str):
    from anisotropic_section_model.solid.mesh import SectionMesh

    tw = common.build_analysis(box_section(nu))
    return SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=elements_along,
                                        rows_per_ply=rows_per_ply, junctions=junctions)


def gbt_frequencies(work: str, name: str, nu: float, mesh=None, modes: int = MODES) -> list:
    """Lowest frequencies (Hz) of the GBT cantilever; ``mesh`` None: thin-walled section."""
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
    from onedfem.workflow_orchestrator.run_job import process_job
    import onedfem.processing.static.diagnostics.runtime_monitor_telemetry as rm

    rm.RuntimeMonitorTelemetry.CPU_INTERVAL = 0.0
    spec = common.CantileverSpec(LENGTH, N_EL, GBT, box_section(nu), tip_load=[0.0] * 6, modes=modes, warping=1)
    jd = os.path.join(work, "jobs", name)
    common.write_job(jd, spec)
    common.write_supports(jd, spec)
    if mesh is not None:
        os.remove(os.path.join(jd, "section_geometry.txt"))
        os.remove(os.path.join(jd, "laminate.txt"))
        write_section_mesh_2d(os.path.join(jd, "section_mesh_2d.txt"), {1: mesh})
    with open(os.path.join(jd, "simulation_settings.txt"), "w", encoding="utf-8") as f:
        f.write(f"[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = {N_FREQ}\n")
    res = common.results_dir(os.path.join(work, "res", name))
    logging.disable(logging.WARNING)
    try:
        process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.disable(logging.NOTSET)
    path = os.path.join(res, "primary_results", "modal_results", f"{name}_frequencies.txt")
    return [float(v) for v in np.loadtxt(path)[:N_FREQ]]


def calculix_frequencies(work: str, name: str, mesh) -> list:
    """Lowest frequencies (Hz) of the 2D mesh extruded into C3D20R bricks, clamped at the root."""
    import prism

    d = os.path.join(work, "ccx", name)
    os.makedirs(d, exist_ok=True)
    deck = os.path.join(d, "box.inp")
    prism.write_deck(mesh, LENGTH, N_ALONG_CCX, deck, (0, 1))
    with open(deck, encoding="utf-8") as f:
        head, rest = f.read().split("*RIGID BODY", 1)
    text = head + rest.split("\n", 1)[1].split("*BOUNDARY")[0]
    for mid, m in mesh.materials.items():
        text = text.replace(f"*MATERIAL, NAME=M{mid}\n", f"*MATERIAL, NAME=M{mid}\n*DENSITY\n{m.rho!r}\n")
    text += f"*BOUNDARY\nROOT, 1, 3, 0.0\n*STEP\n*FREQUENCY\n{N_FREQ + 4}\n*END STEP\n"
    with open(deck, "w", encoding="utf-8") as f:
        f.write(text)
    subprocess.run(["ccx", "box"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(os.path.join(d, "box.dat"), encoding="utf-8") as f:
        dat = f.read()
    block = dat.split("E I G E N V A L U E   O U T P U T")[1]
    freqs = [float(ln.split()[3]) for ln in block.splitlines()
             if re.match(r"\s+\d+\s+[-\d.E+]+\s+[-\d.E+]+\s+[-\d.E+]+", ln)]
    return freqs[:N_FREQ]


VARIANTS = [
    # (key, label, nu, rows_per_ply, elements_along, junctions)
    ("base", "baseline: 1 row, 12 along, mitred", 0.3, 1, 12, "auto"),
    ("rows2", "2 rows through the wall", 0.3, 2, 12, "auto"),
    ("rows4", "4 rows through the wall", 0.3, 4, 12, "auto"),
    ("along6", "6 along each wall", 0.3, 1, 6, "auto"),
    ("along24", "24 along each wall", 0.3, 1, 24, "auto"),
    ("along48", "48 along each wall", 0.3, 1, 48, "auto"),
    ("fine", "4 rows, 48 along", 0.3, 4, 48, "auto"),
    ("tie", "tied corners", 0.3, 1, 12, "tie"),
    ("nu0", "nu = 0", 0.0, 1, 12, "auto"),
    ("nu0_along48", "nu = 0, 48 along", 0.0, 1, 48, "auto"),
]


def main(work: str = "") -> dict:
    work = work or tempfile.mkdtemp(prefix="gbt_box_study_")
    out = {"modes": MODES, "n_el": N_EL, "n_along_ccx": N_ALONG_CCX, "variants": {}, "thin_walled": {}}
    for nu in (0.3, 0.0):
        out["thin_walled"][str(nu)] = gbt_frequencies(work, f"tw_nu{nu}", nu)
    for key, label, nu, rows, along, junctions in VARIANTS:
        mesh = box_mesh(nu, rows, along, junctions)
        f_gbt = gbt_frequencies(work, f"gbt_{key}", nu, mesh)
        f_ccx = calculix_frequencies(work, key, mesh)
        out["variants"][key] = {
            "label": label, "nu": nu, "rows_per_ply": rows, "elements_along": along, "junctions": junctions,
            "n_section_elements": int(len(mesh.elements)), "gbt_hz": f_gbt, "calculix_hz": f_ccx,
            "torsion_distortion_gap": f_gbt[1] / f_ccx[1] - 1.0,
            "thin_walled_gap": out["thin_walled"][str(nu)][1] / f_ccx[1] - 1.0,
        }
        v = out["variants"][key]
        print(f"{key:8s} gbt {f_gbt[1]:7.2f}  ccx {f_ccx[1]:7.2f}  gap {100 * v['torsion_distortion_gap']:+5.2f} %"
              f"  thin-walled {100 * v['thin_walled_gap']:+5.2f} %", flush=True)
    with open(os.path.join(HERE, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    plot(out)
    plot_corners()
    if work.startswith(tempfile.gettempdir()):
        shutil.rmtree(work, ignore_errors=True)
    return out


def plot(out: dict) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    keys = [k for k, *_ in VARIANTS]
    labels = [out["variants"][k]["label"] for k in keys]
    gbt = [100 * out["variants"][k]["torsion_distortion_gap"] for k in keys]
    tw = [100 * out["variants"][k]["thin_walled_gap"] for k in keys]
    y = np.arange(len(keys))
    fig, ax = plt.subplots(figsize=(8, 4.2), constrained_layout=True)
    lo, hi = -6.0, 8.0          # the tied-corner bars run off the axis: their values are printed
    clip = np.clip
    ax.barh(y - 0.2, clip(gbt, lo, hi), height=0.4, color="#2a6fb0", label="2D GBT, 8 modes")
    ax.barh(y + 0.2, clip(tw, lo, hi), height=0.4, color="#b0b0b0", label="thin-walled GBT, 8 modes")
    for yi, g in zip(y, gbt):
        gc = float(clip(g, lo, hi))
        ax.text(gc + 0.1 if g < hi else hi - 0.1, yi - 0.2, f"{g:+.2f} %" + (" (off axis)" if g > hi else ""),
                va="center", ha="left" if g < hi else "right", fontsize=8, color="k" if g < hi else "w")
    for yi, t in zip(y, tw):
        if t < lo:
            ax.text(lo + 0.1, yi + 0.2, f"{t:+.2f} % (off axis)", va="center", ha="left", fontsize=8)
    ax.set_xlim(lo, hi)
    ax.axvline(0.0, color="k", lw=0.8)
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlabel("torsion-distortion frequency against CalculiX C3D20R on the same mesh (%)")
    ax.legend(loc="lower right", fontsize=8)
    fig.savefig(os.path.join(HERE, "gbt_2d_box_study.png"), dpi=150)
    plt.close(fig)


def plot_corners() -> None:
    """One corner of the box, mitred and tied: the mesh as built, with the tied nodes and
    what each follows (its weighted master position)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    corner = np.array([0.15, -0.06])
    half = 3.2e-3
    fig, axes = plt.subplots(1, 2, figsize=(8, 4.2), constrained_layout=True)
    for ax, junctions, title in zip(axes, ("auto", "tie"), ("mitred (junctions=\"auto\")", "tied (junctions=\"tie\")")):
        mesh = box_mesh(0.3, 1, 12, junctions)
        X = np.asarray(mesh.nodes, dtype=np.float64)
        for conn in mesh.elements:
            c = np.asarray(conn)
            ring = X[[c[0], c[4], c[1], c[5], c[2], c[6], c[3], c[7], c[0]]]   # Q8 edges through mid-side nodes
            ax.plot(1e3 * (ring[:, 0] - corner[0]), 1e3 * (ring[:, 1] - corner[1]), color="#2a6fb0", lw=0.9)
        near = np.all(np.abs(X - corner) < half, axis=1)
        ax.plot(1e3 * (X[near, 0] - corner[0]), 1e3 * (X[near, 1] - corner[1]), "o", ms=3, color="#2a6fb0")
        for node, masters in mesh.ties.items():
            target = sum(w * X[m] for m, w in masters)
            if not np.all(np.abs(X[node] - corner) < half):
                continue
            ax.plot(1e3 * (X[node, 0] - corner[0]), 1e3 * (X[node, 1] - corner[1]), "s", ms=6,
                    mfc="none", mec="#c0392b", mew=1.4)
            ax.annotate("", xy=1e3 * (target - corner), xytext=1e3 * (X[node] - corner),
                        arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.0))
        ax.set_title(title, fontsize=10)
        ax.set_aspect("equal")
        ax.set_xlim(-half * 1e3, half * 1e3)
        ax.set_ylim(-half * 1e3, half * 1e3)
        ax.set_xlabel("y from the corner (mm)")
    axes[0].set_ylabel("z from the corner (mm)")
    axes[1].plot([], [], "s", ms=6, mfc="none", mec="#c0392b", mew=1.4, label="tied node: moves with the point the arrow\nshows (pinned when that is the strip's end node)")
    axes[1].legend(loc="upper left", fontsize=7)
    fig.savefig(os.path.join(HERE, "gbt_2d_box_corners.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
