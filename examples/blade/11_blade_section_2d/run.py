"""2D section stresses of an IEA 15 MW blade section: a cap-web junction and a sandwich panel.

Run from the repository root (needs implicit-geometry-kernel, ``1d-fem[geometry]``)::

    python examples/blade/11_blade_section_2d/run.py

The 70 % span station of the IEA Wind 15 MW blade (catalogue key ``iea15``, ``examples/_shared/iea15mw_stations.py``) is cut by
implicit-geometry-kernel and meshed by it with layered ``Q8`` elements, two rows per ply. It
carries the section forces of the outboard 20 m of the blade under a flapwise tip load
and a torque. The example shows:

1. **Axial stress** over the section, against the thin-walled model's ply stresses at the
   middle of the suction-side spar cap.
2. **Interlaminar stresses on the ply interfaces** (``interface_stresses``), largest where
   the shear web meets the spar cap, where a thin-walled model has none to give.
3. **Through-thickness profiles in a sandwich panel** (gelcoat, glass face, foam core,
   glass face): axial stress and in-plane shear, against the thin-walled model's ply
   stresses at the same point.

Writes ``summary.json`` next to this file and figures in ``figures/``.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for p in (REPO, HERE, os.path.join(REPO, "examples", "_shared")):
    if p not in sys.path:
        sys.path.insert(0, p)
from private_data import PrivateDataUnavailable  # noqa: E402
from checks import Check, enforce, record  # noqa: E402

try:
    import iea15mw_stations as S
except PrivateDataUnavailable as exc:  # the blade lives in the private catalogue
    if __name__ != "__main__":
        raise
    print(f"Skipped: {exc}")
    sys.exit(0)

INDEX = 20                     # 70 % span
ARM = 20.0                     # m from the tip load to the section
P_FLAP, TORQUE = 200e3, 100e3  # N and N m
PANEL_X = 0.65                 # chord fraction of the suction-side panel probe
COL = {"face": "#2a78d6", "core": "#eda100", "tw": "#0b0b0b"}


def section_forces() -> np.ndarray:
    """``FORCES`` order (N, M_y, M_z, V_y, V_z, T): flapwise shear V_z with its moment
    M_y = -ARM V_z, and the torque."""
    return np.array([0.0, -ARM * P_FLAP, 0.0, 0.0, P_FLAP, TORQUE])


def build(rows_per_ply: int = 2, element_size=None):
    from implicit_geometry_kernel.mesh import section_solid_mesh

    from onedfem.interfaces.blade.solid_sections import section_mesh
    from onedfem.interfaces.blade.thin_walled_sections import thin_walled_from_cut
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    cut = S.geometry(INDEX).section_at(0.5)
    lams = S.laminates(INDEX)
    mesh = section_mesh(cut, lams, section_solid_mesh, rows_per_ply=rows_per_ply, element_size=element_size)
    gs = thin_walled_from_cut(cut, lams)
    return cut, mesh, SolidSectionAnalysis(mesh), gs, gs.analysis()


def element_centres(mesh) -> np.ndarray:
    return np.array([mesh.nodes[c[:len(c) // 2]].mean(axis=0) for c in mesh.elements])


def panel_column(mesh, sa, chord: float, pitch: float):
    """The stack of elements through the suction-side skin at ``PANEL_X`` of the chord, inside first."""
    y0 = (PANEL_X - pitch) * chord
    start = None
    for e, lab in enumerate(mesh.labels):
        X = mesh.nodes[mesh.elements[e][:len(mesh.elements[e]) // 2]]
        if lab.startswith("skin_suction") and X[:, 0].min() <= y0 < X[:, 0].max():
            start = e
            break
    nb = sa._row_neighbours
    stack = [start]
    for side in (+1, -1):
        e = start
        while (e, side) in nb:
            e = nb[(e, side)]
            stack.append(e)
    cen = element_centres(mesh)
    return sorted(stack, key=lambda e: cen[e, 1])


def panel_profile(sa, mesh, column, forces, n_line: int = 21):
    """Wall-axis stresses through the panel, from each element's Gauss points.

    For each element of the column this takes the three Gauss points on its ``xi = 0`` line
    (``point_stresses``; quadrature order ``3 i + j``, so ``i = 1``) and the projection of
    the element's nine Gauss values along that line (``gauss_projection.element_line``).
    Heights ``n`` are measured from the inner face through the skin.

    Returns ``(gauss, lines)``: ``gauss`` rows ``(n, sigma_xx, tau_xs, tau_xn, material id)``;
    ``lines`` one ``(n (n_line,), values (n_line, 3), material id)`` per element, values in
    the order ``sigma_xx, tau_xs, tau_xn``.
    """
    from onedfem.post_processing.solid.gauss_projection import GAUSS_1D, element_line
    from anisotropic_section_model.solid.elements import shape

    by_el = {}
    for p in sa.point_stresses(forces=forces):
        by_el.setdefault(p.element, []).append(p)
    gauss, lines = [], []
    for e in column:
        X = mesh.nodes[mesh.elements[e]]
        mid = int(mesh.material_ids[e])
        nine = np.array([[q.stress_wall[0], q.stress_wall[5], q.stress_wall[4]] for q in by_el[e]])
        eta, vals = element_line(nine, xi=0.0, n=n_line)
        lines.append((np.array([shape("Q8", 0.0, t)[0] @ X for t in eta]), vals, mid))
        for j in range(3):
            gauss.append((shape("Q8", 0.0, GAUSS_1D[j])[0] @ X, *nine[3 + j], mid))
    # the suction-side skin: the inner face is the lowest point of the column, the outer the highest
    ends = np.vstack([np.vstack([pos[0], pos[-1]]) for pos, _, _ in lines])
    lo, hi = ends[np.argmin(ends[:, 1])], ends[np.argmax(ends[:, 1])]
    nrm = (hi - lo) / np.linalg.norm(hi - lo)
    gauss = [(float((q - lo) @ nrm), *v, m) for q, *v, m in gauss]
    lines = [((pos - lo) @ nrm, vals, m) for pos, vals, m in lines]
    return gauss, lines


def thin_walled_panel(tw, gs, y_target: float, forces, points_per_ply: int = 21):
    """Thin-walled ply stresses at the suction-side skin point nearest ``y_target``.

    Returns the recovery and one ``(n, sigma_xx, tau_xs, tau_xn)`` array per ply, ``n`` from
    the inner face. Within a ply the recovered stress is the laminate's own (linear in ``n``
    for the membrane stresses), so each ply is sampled densely and drawn on its own.
    """
    from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

    sec = tw.section
    best = None
    for w in sec.walls:
        if not gs.wall_names[w.wall_id].startswith("skin_suction"):
            continue
        a, b = (np.asarray(p, float) for p in sec.endpoints(w))
        if b[1] < 0 and a[1] < 0:
            continue
        if min(a[0], b[0]) <= y_target <= max(a[0], b[0]):
            s = abs(y_target - a[0]) / abs(b[0] - a[0]) * np.linalg.norm(b - a)
            best = (w.wall_id, s)
            break
    rec = SaintVenantRecovery(tw).at(best[0], best[1], forces, points_per_ply=points_per_ply)
    lam = tw.laminates[sec.wall(best[0]).laminate_id]
    h = sum(p.thickness for p in lam.plies)
    plies = {}
    for pp in rec.plies:
        plies.setdefault(pp.ply, []).append((pp.n + 0.5 * h, pp.stress_wall[0], pp.stress_wall[2], pp.tau_xn))
    return rec, [np.array(v) for _, v in sorted(plies.items())]


def cap_check(sa, mesh, tw, gs, forces):
    """Mean sigma_xx over the suction-side cap carbon: 2D (area-weighted over the cap
    elements) against thin-walled (the carbon plies' stresses, length-weighted over the cap walls)."""
    from anisotropic_section_model.solid.elements import shape
    from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

    g, wg = np.polynomial.legendre.leggauss(2)
    num = den = 0.0
    for e, lab in enumerate(mesh.labels):
        if not lab.startswith("spar_cap_suction"):
            continue
        X = mesh.nodes[mesh.elements[e]]
        for a, wa in zip(g, wg):
            for b, wb in zip(g, wg):
                da = wa * wb * np.linalg.det(shape(mesh.kinds[e], a, b)[1] @ X)
                num += da * sa.stress_at(e, a, b, forces=forces).stress[0]
                den += da
    s2d = num / den
    sec = tw.section
    rec = SaintVenantRecovery(tw)
    num = den = 0.0
    for w in sec.walls:
        if not gs.wall_names[w.wall_id].startswith("spar_cap_suction"):
            continue
        a, b = (np.asarray(p, float) for p in sec.endpoints(w))
        L = float(np.linalg.norm(b - a))
        r = rec.at(w.wall_id, 0.5 * L, forces, points_per_ply=3)
        plies = tw.laminates[w.laminate_id].plies
        c = [pp.stress_wall[0] for pp in r.plies if plies[pp.ply].material.elastic.E1 > 1e11]
        num += L * float(np.mean(c))
        den += L
    stw = num / den
    return {"solid_2d": float(s2d), "thin_walled": float(stw), "difference": float(s2d / stw - 1.0)}


def trailing_edge(mesh):
    """The trailing-edge tip (the node farthest from the centroid) and the chord."""
    X = np.asarray(mesh.nodes, float)
    tip = X[np.argmax(np.linalg.norm(X - X.mean(axis=0), axis=1))]
    return tip, float(np.linalg.norm(X - tip, axis=1).max())


def junction_interfaces(sa, mesh, forces, te_radius=0.02):
    """Interface stresses on all ply interfaces, and the largest interlaminar shear among them.

    The sharp trailing edge is a zero-radius corner where the skin plies close on each
    other: its interface stresses grow with mesh refinement, so the largest value is taken
    outside ``te_radius`` (fraction of the chord) of the tip and the tip's is reported apart.
    """
    res = sa.interface_stresses(forces=forces, xi=(0.0,))
    lab = mesh.labels
    tip, chord = trailing_edge(mesh)
    out = []
    for e, f, y, z, s in res:
        out.append({"below": int(e), "above": int(f), "y": y, "z": z, "sigma_nn": float(s[0]),
                    "tau_sn": float(s[1]), "tau_xn": float(s[2]), "labels": [lab[e], lab[f]],
                    "at_trailing_edge": bool(np.hypot(y - tip[0], z - tip[1]) < te_radius * chord)})
    key = lambda r: np.hypot(r["tau_xn"], r["tau_sn"])
    away = [r for r in out if not r["at_trailing_edge"]]
    worst = max(away, key=key) if away else None
    at_te = [r for r in out if r["at_trailing_edge"]]
    return out, worst, (max(at_te, key=key) if at_te else None)


# ---------------------------------------------------------------------------
MATERIAL_STYLE = {"Gelcoat": ("gelcoat", "#c9ced4"), "glass_uni": ("glass UD", "#3f7fae"),
                  "CarbonUD": ("carbon UD", "#28323d"), "glass_biax": ("glass biax", "#8dbbdc"),
                  "glass_triax": ("glass triax", "#5f9fca"), "medium_density_foam": ("foam", "#e8c766")}


def mesh_figure(mesh, out_dir):
    """The section mesh coloured by material, with close-ups of the cap-web junction and the
    trailing edge; every element is drawn by its corner nodes."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Patch, Rectangle

    names = _material_names(mesh)
    polys = [mesh.nodes[c[:len(c) // 2]] for c in mesh.elements]
    mats = [names.get(m, "") for m in mesh.material_ids]
    cols = [MATERIAL_STYLE.get(m, ("", "#9aa5b1"))[1] for m in mats]
    rear = [e for e, m in enumerate(mats) if m == "CarbonUD"]
    cen = np.array([p.mean(axis=0) for p in polys])
    cap_c = cen[rear]
    # close-up 1: the rear end of the pressure-side cap, where the rear web meets it
    lo = cap_c[cap_c[:, 1] < 0]
    k = int(np.argmax(lo[:, 0])) if len(lo) else 0
    z1 = (lo[k, 0] - 0.08, lo[k, 1] - 0.05, 0.16, 0.12) if len(lo) else None
    te = cen[int(np.argmax(cen[:, 0]))]
    z2 = (te[0] - 0.16, te[1] - 0.05, 0.2, 0.1)
    fig = plt.figure(figsize=(12, 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1])
    ax = fig.add_subplot(gs[0, :])
    ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors="none"))
    ax.autoscale_view()
    ax.set_aspect("equal")
    for zz in (z1, z2):
        if zz:
            ax.add_patch(Rectangle(zz[:2], zz[2], zz[3], fill=False, ec=fs.INK, lw=0.7, ls=":"))
    used = sorted({m for m in mats if m in MATERIAL_STYLE}, key=list(MATERIAL_STYLE).index)
    ax.legend(handles=[Patch(fc=MATERIAL_STYLE[m][1], label=MATERIAL_STYLE[m][0]) for m in used],
              loc="upper right", ncol=3)
    ax.set(xlabel="y (m)", ylabel="z (m)")
    fs.panel_title(ax, f"IEA 15 MW, r = {S.station(INDEX)['r']:.1f} m: 2D section mesh",
                   f"{len(polys)} layered Q8 and T6 elements, two rows per ply, cut from the loft by implicit-geometry-kernel")
    for j, (zz, title) in enumerate(((z1, "Rear web at the pressure-side cap"), (z2, "Trailing edge"))):
        az = fig.add_subplot(gs[1, j])
        az.add_collection(PolyCollection(polys, facecolors=cols, edgecolors="white", linewidths=0.25))
        az.set_aspect("equal")
        if zz:
            az.set(xlim=(zz[0], zz[0] + zz[2]), ylim=(zz[1], zz[1] + zz[3]))
        az.grid(False)
        az.set(xlabel="y (m)", ylabel="z (m)" if j == 0 else "")
        fs.panel_title(az, title, "element edges in white")
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "section_mesh.png"))


def figures(ctx, out_dir):
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    from onedfem.post_processing.solid.gauss_projection import element_patches

    mesh, sa, forces = ctx["mesh"], ctx["sa"], ctx["forces"]
    mesh_figure(mesh, out_dir)
    polys = [mesh.nodes[c[:len(c) // 2]] for c in mesh.elements]
    by_el = {}
    for p in sa.point_stresses(forces=forces):
        by_el.setdefault(p.element, []).append(p.stress[0])

    # 1. axial stress: each element's Gauss values, projected over it
    # (``gauss_projection``) (no averaging between elements)
    sub, val = [], []
    for e, conn in enumerate(mesh.elements):
        P, v = element_patches(mesh.nodes, conn, np.array(by_el[e]), n_sub=3)
        sub += P
        val.append(v)
    val = np.concatenate(val) / 1e6
    fig, ax = plt.subplots(figsize=(10, 3.6))
    lim = np.abs(val).max()
    pc = PolyCollection(sub, array=val, cmap="RdBu_r", edgecolors="face", linewidths=0.15)
    pc.set_clim(-lim, lim)
    ax.add_collection(pc)
    ax.autoscale_view()
    ax.set_aspect("equal")
    cb = fig.colorbar(pc, ax=ax, shrink=0.8)
    cb.set_label("axial stress σxx, MPa (Gauss values projected per element)", fontsize=8)
    ax.set_title(f"IEA 15 MW, r = {S.station(INDEX)['r']:.1f} m: σxx under a {P_FLAP / 1e3:.0f} kN flap load "
                 f"{ARM:.0f} m outboard and a {TORQUE / 1e3:.0f} kN m torque", fontsize=9, loc="left")
    _style(ax)
    fig.tight_layout()
    fs.save(fig, os.path.join(out_dir, "figures", "axial_stress.png"))
    plt.close(fig)

    # 2. interface shear, whole section and the zoomed junction
    rows, worst = ctx["interfaces"], ctx["worst"]
    Y = np.array([r["y"] for r in rows])
    Z = np.array([r["z"] for r in rows])
    T = np.array([np.hypot(r["tau_xn"], r["tau_sn"]) for r in rows]) / 1e6
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw={"width_ratios": [2.2, 1]})
    for ax, zoom in zip(axes, (False, True)):
        ax.add_collection(PolyCollection(polys, facecolors="#e9e8e3", edgecolors="#fcfcfb", linewidths=0.2))
        # the colour scale ends at the largest value away from the sharp trailing edge;
        # trailing-edge points above it are drawn as open red rings
        te = np.array([r["at_trailing_edge"] for r in rows])
        vmax = T[~te].max() if (~te).any() else T.max()
        sc = ax.scatter(Y, Z, c=np.minimum(T, vmax), s=6 if not zoom else 22, cmap="viridis", vmin=0, vmax=vmax, zorder=3)
        over = te & (T > vmax)
        if over.any() and not zoom:
            ax.scatter(Y[over], Z[over], s=40, facecolors="none", edgecolors="#c0392b", lw=0.8, zorder=4,
                       label=f"sharp trailing edge, up to {T[over].max():.1f} MPa (mesh dependent)")
            ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0.0, -0.12), frameon=False)
        ax.set_aspect("equal")
        if zoom and worst is not None:
            h = 0.12
            ax.set_xlim(worst["y"] - h, worst["y"] + h)
            ax.set_ylim(worst["z"] - h, worst["z"] + h)
            ax.set_title("cap-web junction", fontsize=9, loc="left")
        else:
            ax.autoscale_view()
            ax.set_title("interlaminar shear |τ| on every ply interface", fontsize=9, loc="left")
        _style(ax)
    cb = fig.colorbar(sc, ax=axes, shrink=0.85)
    cb.set_label("√(τxn² + τsn²), MPa", fontsize=8)
    fs.save(fig, os.path.join(out_dir, "figures", "interface_shear.png"))
    plt.close(fig)

    # 3. sandwich panel through-thickness: 2D Gauss points (dots) and their projection along
    # each element (thin line, broken at element edges); thin-walled stresses per ply
    gauss, lines, twp = ctx["panel"], ctx["panel_lines"], ctx["panel_tw"]
    names = _material_names(mesh)
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.6), sharey=True)
    for ax, k, lab in zip(axes, (0, 1), ("axial stress σxx, MPa", "in-plane shear τxs, MPa")):
        for i, (n, vals, mid) in enumerate(lines):
            ax.plot(vals[:, k] / 1e6, n * 1e3, "-", color="#0b0b0b", lw=0.6,
                    label="2D, Gauss-point projection per element" if i == 0 else None)
        for core in (False, True):
            r = [g for g in gauss if ("foam" in names.get(g[4], "")) == core]
            ax.plot([g[1 + k] / 1e6 for g in r], [g[0] * 1e3 for g in r], "o", ms=2.4,
                    color=COL["core" if core else "face"], label=f"2D Gauss points, {'core' if core else 'faces'}",
                    zorder=3)
        for i, ply in enumerate(twp):
            ax.plot(ply[:, 1 + k] / 1e6, ply[:, 0] * 1e3, "-", color=COL["tw"], lw=1.6, alpha=0.35,
                    label="thin-walled, per ply" if i == 0 else None)
        ax.set_xlabel(lab, fontsize=8)
        ax.axvline(0, color="#c3c2b7", lw=0.6)
        _style(ax)
    axes[0].set_ylabel("height through the panel from the inner face, mm", fontsize=8)
    axes[0].legend(fontsize=6.5, frameon=False)
    fig.suptitle(f"Suction-side sandwich panel at {100 * PANEL_X:.0f} % chord", fontsize=9, x=0.01, ha="left")
    fig.tight_layout()
    fs.save(fig, os.path.join(out_dir, "figures", "sandwich_panel.png"))
    plt.close(fig)


def _material_names(mesh):
    out = {}
    for mid, mat in mesh.materials.items():
        for name, p in S.DATA["materials"].items():
            if abs(mat.E1 - p["E1"]) < 1e-6 * p["E1"] and abs(mat.E2 - p["E2"]) < 1e-6 * p["E2"]:
                out[mid] = name
    return out


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=7, colors="#52514e")


def main(plot: bool = True, rows_per_ply: int = 2, element_size=None, out_dir: str = HERE) -> dict:
    cut, mesh, sa, gs, tw = build(rows_per_ply, element_size)
    m = S.station_model(INDEX)
    forces = section_forces()
    interfaces, worst, worst_te = junction_interfaces(sa, mesh, forces)
    column = panel_column(mesh, sa, m.chord, m.pitch_axis)
    panel, panel_lines = panel_profile(sa, mesh, column, forces)
    y_panel = float(np.mean([r for r in element_centres(mesh)[column, 0]]))
    _, panel_tw = thin_walled_panel(tw, gs, y_panel, forces)
    cap = cap_check(sa, mesh, tw, gs, forces)
    names = _material_names(mesh)
    core_txn = [abs(r[3]) for r in panel if "foam" in names.get(r[4], "")]
    tw_core_txn = [abs(r[3]) for ply in panel_tw for r in ply]
    summary = {
        "station": INDEX, "r": S.station(INDEX)["r"], "section_forces": forces.tolist(),
        "n_elements": len(mesh.elements), "rows_per_ply": rows_per_ply,
        "cap_sigma_xx": cap,
        "max_interface_shear": None if worst is None else worst,
        "max_interface_shear_trailing_edge": worst_te,
        "n_interface_points": len(interfaces),
        "panel": {"y": y_panel, "n_elements": len(column),
                  "core_tau_xn_max_2d": float(max(core_txn)) if core_txn else None,
                  "tau_xn_max_thin_walled": float(max(tw_core_txn)) if tw_core_txn else None},
    }
    import prism_check

    ref = prism_check.load_reference()
    if ref is not None:
        res = prism_check.compare(sa, mesh, forces, ref, te=trailing_edge(mesh))
        summary["prism_interlaminar"] = {k: v for k, v in res.items() if k != "rows"}
        if plot:
            os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
            prism_check.figure(res, os.path.join(out_dir, "figures", "prism_interlaminar.png"))
    if plot:
        figures({"mesh": mesh, "sa": sa, "forces": forces, "interfaces": interfaces, "worst": worst,
                 "panel": panel, "panel_lines": panel_lines, "panel_tw": panel_tw}, out_dir)
    record(summary, checks(summary))
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    return summary


def checks(summary: dict) -> list:
    """The example's checks against its references (V19)."""
    out = []
    pr = summary.get("prism_interlaminar")
    if pr:
        out.append(Check("Largest interlaminar shear, at the foot of the rear web beside the cap", pr["worst_2d"]["shear"],
                         pr["worst_2d"]["prism_there"], 0.12,
                         "CalculiX C3D20 prism of the same mesh", "MPa", 1e-6, 3))
        out.append(Check("Interlaminar shear τxn, RMS difference over the interfaces / largest value",
                         pr["rms_difference_over_max"][2], None, 0.02, "the same prism", "%", 100, 2))
    return out


if __name__ == "__main__":
    s = main()
    print(json.dumps(s, indent=1))
    enforce(s)
