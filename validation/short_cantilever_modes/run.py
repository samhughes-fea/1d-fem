"""Short cantilevers: 1d-fem beams with section modes against the ``C3D20`` solid.

Runs every model of ``beams.MODELS`` on every case of ``cases.CASES``, measures them with the
solid's functionals, writes ``summary.json`` and the figures, and prints the comparison
table. The solid references (``reference_<case>.json``) are committed; regenerate them
with ``make_reference.py`` (needs ``ccx``). About two minutes::

    python validation/short_cantilever_modes/run.py
"""

from __future__ import annotations

import json
import os
import sys
import tempfile
from typing import Dict, List

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import beams as B
import taper as TP  # noqa: E402
import cases as C  # noqa: E402

#: y of the flange point compared as "edge" (0.8 of the half-width, clear of the mitred corner)
Y_EDGE = 0.4 * C.WIDTH
#: x at which the twist rate near the clamp is compared (a sixteenth of the short span)
X_SLOPE = 0.0375

COLOURS = {
    "timoshenko": "#8a8f98", "benscoter": "#109b72", "gbt_m0": "#0b6fb0",
    "gbt_m4": "#e9a23b", "gbt_m8": "#d4570b", "gbt_m8_s8": "#5a5fc4",
    "gbt2d_m4": "#d98bbd", "gbt2d_m8": "#a2427e", "gbt_m8_shape": "#1f3d7a",
}


def load_reference(name: str) -> Dict:
    with open(os.path.join(HERE, f"reference_{name}.json"), encoding="utf-8") as f:
        return json.load(f)


def solid_field(ref: Dict, key: str, n_per: int = 7):
    """The solid's quantity inside each brick through its quadratic shape functions along
    ``x`` (the three node layers of the brick), and its ``x`` derivative; ``NaN`` between."""
    lay = ref["layers"]
    xs, vs, ds = [], [], []
    for j in range(ref["n_along"]):
        x0, xm, x1 = (lay[2 * j + i]["x"] for i in range(3))
        v = np.array([lay[2 * j + i][key] for i in range(3)])
        h = x1 - x0
        for z in np.linspace(-1.0, 1.0, n_per):
            N = np.array([0.5 * z * (z - 1), 1 - z * z, 0.5 * z * (z + 1)])
            dN = np.array([z - 0.5, -2 * z, z + 0.5]) * 2.0 / h
            xs.append(x0 + 0.5 * (1 + z) * h)
            vs.append(N @ v)
            ds.append(dN @ v)
        xs.append(np.nan)
        vs.append(np.nan)
        ds.append(np.nan)
    return np.array(xs), np.array(vs), np.array(ds)


def at(x_samples, values, x: float) -> float:
    """The field value at ``x`` from the samples of the element containing it (inside, not at a node)."""
    xs = np.asarray(x_samples)
    vs = np.asarray(values)
    ok = np.isfinite(xs)
    i = int(np.argmin(np.where(ok, np.abs(xs - x), np.inf)))
    return float(vs[i])


def compare(name: str, ref: Dict, results: List[Dict]) -> Dict:
    """Comparison numbers of one case: solid value, each model's value and relative error."""
    xs, th, dth = solid_field(ref, "theta")
    _, psi, _ = solid_field(ref, "psi")
    _, chi, _ = solid_field(ref, "chi")
    _, w, _ = solid_field(ref, "w")
    L = ref["length"]
    tip = ref["layers"][-1]
    quantities = {
        "tip twist": (tip["theta"], lambda r: r["nodes"]["theta"][-1]),
        f"twist rate at x = {X_SLOPE} m": (at(xs, dth, X_SLOPE), lambda r: at(r["span"]["x"], r["span"]["dtheta"], X_SLOPE)),
        "warping amplitude at L/4": (at(xs, psi, L / 4), lambda r: at(r["span"]["x"], r["span"]["psi"], L / 4)),
        "tip warping amplitude": (tip["psi"], lambda r: r["nodes"]["psi"][-1]),
        "tip distortion": (tip["chi"], lambda r: r["nodes"]["chi"][-1]),
        "distortion at L/4": (at(xs, chi, L / 4), lambda r: at(r["span"]["x"], r["span"]["chi"], L / 4)),
        "tip deflection": (tip["w"], lambda r: at(r["span"]["x"], r["span"]["w"], L)),
    }
    case = C.CASES.get(name)
    rows = sorted({q["row"] for q in ref["flange_gauss"]})
    rows_cmp = rows[:2] + (rows[-1:] if case is not None and case.tip_kind == "rigid" else [])
    for row_i in rows_cmp:
        xm, P = flange_profile(ref, row_i)

        def beam_point(r, edge, xm=xm):
            f = r["flange"]
            x, y, s = (np.array(f[k]) for k in ("x", "y", "sigma_xx"))
            sel = np.abs(x - x[np.argmin(np.abs(x - xm))]) < 1e-9
            y, s = y[sel], s[sel]
            y_edge = case.edge_y if case is not None else Y_EDGE
            i = int(np.argmin(np.abs(y - y_edge))) if edge else int(np.argmin(np.abs(y)))
            return float(s[i]), float(y[i])

        some = next((r for r in results if r["flange"]["x"]), None)
        if some is None:
            break
        pairs = ((False, "centre"), (True, "edge")) if not name.startswith("torque") else ((True, "edge"),)
        for edge, lab in pairs:
            yv = beam_point(some, edge)[1]
            sv = float(P[np.argmin(np.abs(P[:, 0] - yv)), 2])
            quantities[f"flange sigma_xx at x = {1e3 * xm:.1f} mm, {lab} (y = {yv:.3f} m)"] = (
                sv, lambda r, e=edge, bp=beam_point: bp(r, e)[0] if r["flange"]["x"] else float("nan"))
    out: Dict = {}
    for q, (ref_v, get) in quantities.items():
        if abs(ref_v) < 1e-9:                         # nothing to compare (e.g. twist under flap shear)
            continue
        row = {"solid": ref_v}
        for r in results:
            v = get(r)
            if not np.isfinite(v):
                continue
            row[r["model"]] = {"value": v, "error": (v - ref_v) / abs(ref_v)}
        out[q] = row
    return out


COLUMN_GAP = 1.5e-3


def flange_profile(ref: Dict, row: int):
    """Solid Gauss points of the top flange at one brick row, at the brick's middle ``x``
    Gauss plane and the wall's mid-thickness Gauss row: ``(y, z, sigma_xx)``."""
    g = [q for q in ref["flange_gauss"] if q["row"] == row]
    xs = sorted({round(q["x"], 9) for q in g})
    xm = xs[len(xs) // 2]
    sel = [q for q in g if abs(q["x"] - xm) < 1e-9]
    # through-thickness mean at each in-plane Gauss column: the flange's N_xx / t, from the
    # Gauss points and their weights (the beams' wall stresses are averaged over the plies alike)
    # The plies of a mitred laminate are meshed along their own lengths, so a column's points
    # sit up to about a ply offset apart in y; a column is the run of points closer than
    # COLUMN_GAP (the Gauss points of one element are about 5 mm apart along the wall).
    sel.sort(key=lambda q: q["y"])
    cols: List[list] = []
    for q in sel:
        if cols and q["y"] - cols[-1][-1]["y"] < COLUMN_GAP:
            cols[-1].append(q)
        else:
            cols.append([q])
    out = []
    for qs in cols:
        w = np.array([q["w"] for q in qs])
        out.append([float(w @ [q["y"] for q in qs] / w.sum()), C.DEPTH / 2,
                    float(w @ [q["sigma_xx"] for q in qs] / w.sum())])
    return xm, np.array(out)


def main(work: str = "") -> Dict:
    work = work or tempfile.mkdtemp(prefix="short_cantilever_")
    measures: Dict[str, tuple] = {}
    summary: Dict = {}
    allres: Dict = {}
    for name, case in C.CASES.items():
        if case.section not in measures:
            m = C.box_mesh(case.section)
            pts = C.midline_points(m, C.box_section(case.section))
            om = C.torsional_warping(m, pts)
            measures[case.section] = (C.Functionals(pts, om), pts, om)
        fun, pts, om = measures[case.section]
        ref = load_reference(name)
        if case.taper != 1.0:
            res = [r for r in (TP.run_model(case, mdl, work) for mdl in [*B.MODELS, *B.TAPERED_MODELS]) if r is not None]
        else:
            res = [r for r in (B.run_model(case, mdl, work, fun, pts, om) for mdl in B.MODELS) if r is not None]
        allres[name] = (ref, res)
        summary[name] = {"title": case.title, "comparison": compare(name, ref, res)}
    summary["frequencies"] = frequencies(work)
    summary["rotating_frequencies"] = rotating_frequencies(work)
    with open(os.path.join(HERE, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    figures(allres)
    frequency_figure(summary["frequencies"])
    rotating_figure(summary["rotating_frequencies"])
    print_table(summary)
    return summary


FREQ_MODELS = ("timoshenko", "gbt_m4", "gbt_m8", "gbt2d_m4", "gbt2d_m8")
#: a beam holds up to the highest solid frequency below which every solid mode is matched this well
FREQ_TOL = 0.02


def frequencies(work: str) -> Dict:
    """Natural frequencies of the 0.6 m box, the k-th beam frequency against the k-th solid one."""
    ref = load_reference("frequencies")
    fs_ = np.array(ref["frequencies_hz"])
    out: Dict = {"solid": fs_.tolist(), "tolerance": FREQ_TOL, "models": {}}
    for key in FREQ_MODELS:
        mdl = next(m for m in B.MODELS if m.key == key)
        f = np.array(B.run_eigen(mdl, ref["length"], ref["n_along"], work, n_modes=len(fs_)))[:len(fs_)]
        err = (f - fs_) / fs_
        bad = np.nonzero(np.abs(err) > FREQ_TOL)[0]
        k = int(bad[0]) if bad.size else len(fs_)
        out["models"][key] = {"frequencies_hz": f.tolist(), "errors": err.tolist(), "modes_matched": k,
                              "holds_to_hz": float(fs_[k - 1]) if k else 0.0}
    return out


def frequency_figure(freq: Dict) -> None:
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    labels = {m.key: m.label for m in B.MODELS}
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    k = np.arange(1, len(freq["solid"]) + 1)
    fs.reference(ax[0], k, freq["solid"], label="C3D20 solid")
    for key in FREQ_MODELS:
        r = freq["models"][key]
        fs.solves(ax[0], k, r["frequencies_hz"], color=COLOURS[key], label=labels[key], ms=4.0)
        if key != "timoshenko":
            fs.solves(ax[1], k, 100 * np.array(r["errors"]), color=COLOURS[key], label=labels[key], ms=4.0)
    ax[0].set_ylim(0, 1.1 * max(freq["solid"]))
    ax[0].set_xlabel("mode number")
    ax[0].set_ylabel("frequency (Hz)")
    fs.panel_title(ax[0], "Natural frequencies, box cantilever L = 0.6 m",
                   "Timoshenko's first mode (337 Hz) sits above ten local modes")
    ax[1].axhspan(-100 * freq["tolerance"], 100 * freq["tolerance"], color=fs.GRID, alpha=0.5, lw=0)
    ax[1].set_ylim(-15, 15)
    ax[1].set_xlabel("mode number")
    ax[1].set_ylabel("(beam - solid) / solid (%)")
    fs.panel_title(ax[1], "k-th beam frequency against the k-th solid one", "band: +/- 2 %")
    ax[0].legend(loc="lower right", fontsize=6.5)
    fig.tight_layout()
    fs.save(fig, os.path.join(HERE, "frequencies.png"))


#: models of the rotating check; the last runs without the centrifugal K_sigma
ROT_MODELS = (("gbt_m8", True), ("gbt2d_m4", True), ("gbt2d_m8", True), ("gbt2d_m8", False))


def rotating_frequencies(work: str) -> Dict:
    """Rotating-frame frequencies at each spin rate, k-th beam mode against the k-th solid one.

    ``shift_captured`` is the beam's frequency change from rest over the solid's, per mode:
    how much of the solid's centrifugal stiffening the beam's section modes reproduce."""
    ref = load_reference("frequencies_rotating")
    omegas = ref["omegas"]
    fs_ = np.array(ref["frequencies_hz"])
    out: Dict = {"omegas": omegas, "hub": ref["hub"], "solid": fs_.tolist(), "tolerance": FREQ_TOL, "models": {}}
    for key, pre in ROT_MODELS:
        mdl = next(m for m in B.MODELS if m.key == key)
        f = np.array([B.run_eigen(mdl, ref["length"], ref["n_along"], work, n_modes=fs_.shape[1], omega=w,
                                  hub=ref["hub"], prestress=pre)[:fs_.shape[1]] for w in omegas])
        err = (f - fs_) / fs_
        held = []
        for e in err:
            bad = np.nonzero(np.abs(e) > FREQ_TOL)[0]
            held.append(int(bad[0]) if bad.size else fs_.shape[1])
        d_solid, d_beam = fs_ - fs_[0], f - f[0]
        with np.errstate(divide="ignore", invalid="ignore"):
            cap = np.where(np.abs(d_solid) > 1e-6 * fs_, d_beam / d_solid, np.nan)
        out["models"][key + ("" if pre else "_no_prestress")] = {
            "frequencies_hz": f.tolist(), "errors": err.tolist(), "modes_matched": held,
            "holds_to_hz": [float(fs_[i, k - 1]) if k else 0.0 for i, k in enumerate(held)],
            "shift_captured": cap.tolist()}
    return out


def rotating_figure(rot: Dict) -> None:
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    labels = {m.key: m.label for m in B.MODELS}
    omegas = np.array(rot["omegas"])
    solid = np.array(rot["solid"])
    n_show = 10
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    for k in range(n_show):
        fs.reference(ax[0], omegas, solid[:, k], label="C3D20 solid" if k == 0 else None)
    r = rot["models"]["gbt2d_m8"]
    f = np.array(r["frequencies_hz"])
    for k in range(n_show):
        fs.solves(ax[0], omegas, f[:, k], color=COLOURS["gbt2d_m8"], ms=4.0,
                  label=labels["gbt2d_m8"] if k == 0 else None)
    ax[0].set_xlabel("spin rate (rad/s)")
    ax[0].set_ylabel("frequency (Hz)")
    fs.panel_title(ax[0], f"First {n_show} modes in the rotating frame",
                   f"spin about z through a hub {rot['hub']:g} m inboard of the clamp")
    kk = np.arange(1, solid.shape[1] + 1)
    for key, colour in (("gbt_m8", COLOURS["gbt_m8"]), ("gbt2d_m4", COLOURS["gbt2d_m4"]),
                        ("gbt2d_m8", COLOURS["gbt2d_m8"]), ("gbt2d_m8_no_prestress", "#8a8f98")):
        e = 100 * np.array(rot["models"][key]["errors"][-1])
        lab = labels.get(key, labels["gbt2d_m8"] + ", no K_sigma")
        fs.solves(ax[1], kk, e, color=colour, label=lab, ms=4.0)
    ax[1].axhspan(-100 * rot["tolerance"], 100 * rot["tolerance"], color=fs.GRID, alpha=0.5, lw=0)
    ax[1].set_ylim(-35, 15)
    ax[1].set_xlabel("mode number")
    ax[1].set_ylabel("(beam - solid) / solid (%)")
    fs.panel_title(ax[1], f"At {omegas[-1]:g} rad/s", "band: +/- 2 %")
    ax[0].legend(loc="upper left", fontsize=6.5)
    ax[1].legend(loc="lower left", fontsize=6.5)
    fig.tight_layout()
    fs.save(fig, os.path.join(HERE, "rotating.png"))


def print_table(summary: Dict) -> None:
    keys = [m.key for m in [*B.MODELS, *B.TAPERED_MODELS]]
    for name, s in summary.items():
        if name == "frequencies":
            print("\nNatural frequencies: modes matched within 2 % (and up to which solid frequency)")
            for key, r in s["models"].items():
                print(f"  {key:12s} {r['modes_matched']:3d} modes, to {r['holds_to_hz']:.0f} Hz")
            continue
        if name == "rotating_frequencies":
            print("\nRotating frame: modes matched within 2 % at each spin rate; shift captured (median)")
            for key, r in s["models"].items():
                cap = np.nanmedian(np.array(r["shift_captured"][1:], dtype=float), axis=1)
                print(f"  {key:24s} " + "  ".join(f"{w:g} rad/s: {k} to {h:.0f} Hz ({c:.2f})" for w, k, h, c in
                                                   zip(s["omegas"][1:], r["modes_matched"][1:], r["holds_to_hz"][1:], cap)))
            continue
        print(f"\n{s['title']}")
        print(f"{'quantity':38s} {'solid':>11s} " + " ".join(f"{k:>12s}" for k in keys))
        for q, row in s["comparison"].items():
            cells = [f"{100 * row[k]['error']:+11.1f}%" if k in row else f"{'':>12s}" for k in keys]
            print(f"{q:38s} {row['solid']:11.4e} " + " ".join(cells))


def figures(allres: Dict) -> None:
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    labels = {m.key: m.label for m in [*B.MODELS, *B.TAPERED_MODELS]}
    shown = ("timoshenko", "benscoter", "gbt_m0", "gbt_m8", "gbt2d_m8")

    def span_panel(ax, ref, res, key, d=False, scale=1.0, xmax=None, models=shown):
        xs, v, dv = solid_field(ref, key)
        y = dv if d else v
        fs.field(ax, xs, scale * y, color=fs.INK, lw=0.9, label="C3D20 solid (brick shape functions)")
        if not d:
            lay = ref["layers"][::4]
            fs.reference(ax, [q["x"] for q in lay], [scale * q[key] for q in lay], label=None, ms=3.4)
        for r in res:
            if r["model"] not in models:
                continue
            sp = r["span"]
            yy = np.array(sp["dtheta" if d else key]) * scale
            fs.field(ax, sp["x"], yy, color=COLOURS[r["model"]], label=labels[r["model"]], lw=1.1)
        if xmax:
            ax.set_xlim(0, xmax)
        ax.set_xlabel("x (m)")

    # 1. torque
    ref, res = allres["torque"]
    fig, axs = plt.subplots(2, 2, figsize=(9.2, 6.4))
    span_panel(axs[0, 0], ref, res, "theta", scale=1e3)
    fs.panel_title(axs[0, 0], "Twist", "circulation twist (mrad)")
    span_panel(axs[0, 1], ref, res, "theta", d=True, scale=1e3, xmax=0.2)
    fs.panel_title(axs[0, 1], "Twist rate near the clamp", "d theta / dx (mrad/m), first third of the span")
    span_panel(axs[1, 0], ref, res, "psi", scale=1e3)
    fs.panel_title(axs[1, 0], "Torsional warping amplitude", "axial displacement projected on omega (mrad/m)")
    span_panel(axs[1, 1], ref, res, "chi", scale=1e6)
    fs.panel_title(axs[1, 1], "Distortion", "(d13 - d24) / 2 of the box diagonals (um)")
    axs[0, 0].legend(loc="upper left")
    fs.marks_legend(axs[1, 1], ["field", "reference"], loc="lower left",
                    labels={"reference": "solid node layers (every 2nd brick)"})
    fig.suptitle("Box cantilever (0.3 x 0.12 m, 2 mm walls, L = 0.6 m) under a tip torque", x=0.01, ha="left")
    fig.tight_layout()
    fs.save(fig, os.path.join(HERE, "torque.png"))

    # 2. shear lag: flange stress profiles (flap shear) and root axial stress (torque)
    fig, axs = plt.subplots(1, 4, figsize=(12.5, 3.4), sharey=False)
    for ax, (case, row_i) in zip(axs, (("flap_shear", 0), ("flap_shear", 1), ("flap_shear", 2), ("torque", 0))):
        ref, res = allres[case]
        rows = sorted({q["row"] for q in ref["flange_gauss"]})
        row = rows[row_i]
        xm, P = flange_profile(ref, row)
        fs.gauss(ax, P[:, 0], P[:, 2] / 1e6, color=fs.INK, label="C3D20 Gauss points (mid-thickness)", ms=2.0)
        for r in res:
            if r["model"] not in ("timoshenko", "benscoter", "gbt_m0", "gbt_m8", "gbt_m8_s8"):
                continue
            f = r["flange"]
            if not f["x"]:
                continue
            x = np.array(f["x"])
            xb = x[np.argmin(np.abs(x - xm))]
            sel = np.abs(x - xb) < 1e-9
            fs.gauss(ax, np.array(f["y"])[sel], np.array(f["sigma_xx"])[sel] / 1e6, color=COLOURS[r["model"]],
                     label=labels[r["model"]], ms=3.0)
        what = "flap shear 5 kN" if case == "flap_shear" else "torque 1 kN m"
        fs.panel_title(ax, f"Top flange, x = {xm * 1e3:.1f} mm", f"{what}; beams at x = {xb * 1e3:.1f} mm")
        ax.set_xlabel("y (m)")
    axs[0].set_ylabel("sigma_xx (MPa)")
    axs[0].legend(loc="lower center", fontsize=6.5)
    fig.tight_layout()
    fs.save(fig, os.path.join(HERE, "shear_lag.png"))

    # 3. eccentric web load with and without a rib
    fig, axs = plt.subplots(2, 2, figsize=(9.2, 6.2))
    web_models = ("timoshenko", "benscoter", "gbt_m4", "gbt_m8", "gbt_m8_s8")
    for i, case in enumerate(("web_load", "web_load_rib")):
        ref, res = allres[case]
        span_panel(axs[i, 0], ref, res, "chi", scale=1e3, models=web_models)
        span_panel(axs[i, 1], ref, res, "theta", scale=1e3, models=web_models)
        tag = "no rib" if case == "web_load" else "rib at L/2"
        fs.panel_title(axs[i, 0], f"Distortion, {tag}", "(d13 - d24) / 2 (mm)")
        fs.panel_title(axs[i, 1], f"Twist, {tag}", "circulation twist (mrad)")
        if case == "web_load_rib":
            for ax in axs[i]:
                ax.axvline(0.6, color=fs.MUTED, lw=0.6, ls=":")
    axs[0, 1].legend(loc="lower left", fontsize=6.5)
    fig.suptitle("Box cantilever, L = 1.2 m, uniform vertical load 10 kPa on the right web", x=0.01, ha="left")
    fig.tight_layout()
    fs.save(fig, os.path.join(HERE, "distortion.png"))

    # 4. tip end effects, the clamp's Poisson restraint and laminated walls
    if not all(k in allres for k in ("torque_rigid_tip", "flap_shear_rigid_tip", "flap_shear_nu0", "torque_cfrp")):
        return
    fig, axs = plt.subplots(2, 2, figsize=(9.2, 6.4))
    ax = axs[0, 0]
    for case, ls in (("torque", "-"), ("torque_rigid_tip", "--")):
        ref, res = allres[case]
        xs, _, dv = solid_field(ref, "theta")
        tag = "free tip" if case == "torque" else "rigid tip"
        fs.field(ax, xs, 1e3 * dv, color=fs.INK, lw=0.9, ls=ls, label=f"C3D20 solid, {tag}")
        for r in res:
            if r["model"] in ("gbt_m8", "gbt2d_m8"):
                sp = r["span"]
                fs.field(ax, sp["x"], 1e3 * np.array(sp["dtheta"]), color=COLOURS[r["model"]], lw=1.1, ls=ls,
                         label=f"{labels[r['model']]}, {tag}")
    ax.set_xlabel("x (m)")
    fs.panel_title(ax, "Twist rate, free and rigid tip", "d theta / dx (mrad/m), tip torque 1 kN m")
    ax.legend(loc="lower center", fontsize=6.0)

    def flange_panel(ax, case, row_pick, title):
        ref, res = allres[case]
        rows = sorted({q["row"] for q in ref["flange_gauss"]})
        xm, P = flange_profile(ref, rows[row_pick])
        fs.gauss(ax, P[:, 0], P[:, 2] / 1e6, color=fs.INK, label="C3D20, through-thickness mean", ms=2.0)
        xb = xm
        for r in res:
            if r["model"] not in ("timoshenko", "gbt_m8", "gbt_m8_s8") or not r["flange"]["x"]:
                continue
            f = r["flange"]
            x = np.array(f["x"])
            xb = x[np.argmin(np.abs(x - xm))]
            sel = np.abs(x - xb) < 1e-9
            fs.gauss(ax, np.array(f["y"])[sel], np.array(f["sigma_xx"])[sel] / 1e6, color=COLOURS[r["model"]],
                     label=labels[r["model"]], ms=3.0)
        fs.panel_title(ax, title, f"top flange, solid x = {xm * 1e3:.1f} mm, beams x = {xb * 1e3:.1f} mm")
        ax.set_xlabel("y (m)")
        ax.set_ylabel("sigma_xx (MPa)")

    flange_panel(axs[0, 1], "flap_shear_rigid_tip", -1, "Flange stress at a rigid tip")
    axs[0, 1].legend(loc="lower center", fontsize=6.0)
    flange_panel(axs[1, 0], "flap_shear_nu0", 0, "Flange stress at the clamp, nu = 0")
    ref, res = allres["torque_cfrp"]
    span_panel(axs[1, 1], ref, res, "theta", d=True, scale=1e3, xmax=0.2,
               models=("timoshenko", "benscoter", "gbt_m8", "gbt2d_m8"))
    fs.panel_title(axs[1, 1], "Twist rate near the clamp, CFRP walls", "[45/-45/0]s, d theta / dx (mrad/m)")
    axs[1, 1].legend(loc="lower right", fontsize=6.0)
    fig.tight_layout()
    fs.save(fig, os.path.join(HERE, "variants.png"))

    # 5. open channel and tapered box
    if not all(k in allres for k in ("torque_channel", "torque_channel_rigid_tip", "torque_tapered")):
        return
    fig, axs = plt.subplots(2, 2, figsize=(9.2, 6.4))
    ch_models = ("benscoter", "gbt_m8", "gbt2d_m8")
    ax = axs[0, 0]
    for case, ls in (("torque_channel", "-"), ("torque_channel_rigid_tip", "--")):
        ref, res = allres[case]
        xs, v, _ = solid_field(ref, "theta")
        tag = "Saint-Venant traction" if case == "torque_channel" else "rigid tip"
        fs.field(ax, xs, 1e3 * v, color=fs.INK, lw=0.9, ls=ls, label=f"C3D20 solid, {tag}")
        for r in res:
            if r["model"] in ("gbt_m8", "gbt2d_m8"):
                sp = r["span"]
                fs.field(ax, sp["x"], 1e3 * np.array(sp["theta"]), color=COLOURS[r["model"]], lw=1.1, ls=ls,
                         label=f"{labels[r['model']]}, {tag}")
    ax.set_xlabel("x (m)")
    fs.panel_title(ax, "Channel twist, two tip loadings", "rigid fit twist (mrad), tip torque 20 N m")
    ax.legend(loc="upper left", fontsize=6.0)
    ref, res = allres["torque_channel_rigid_tip"]
    span_panel(axs[0, 1], ref, res, "theta", d=True, scale=1e3, xmax=0.2, models=ch_models)
    fs.panel_title(axs[0, 1], "Channel twist rate near the clamp", "rigid tip, d theta / dx (mrad/m)")
    axs[0, 1].legend(loc="lower right", fontsize=6.0)
    ref, res = allres["torque_tapered"]
    span_panel(axs[1, 0], ref, res, "theta", scale=1e3,
               models=("timoshenko", "benscoter", "gbt_m8", "gbt_m8_shape"))
    fs.panel_title(axs[1, 0], "Tapered box twist", "depth 0.12 to 0.06 m, circulation twist (mrad)")
    axs[1, 0].legend(loc="upper left", fontsize=6.0)
    span_panel(axs[1, 1], ref, res, "chi", scale=1e3,
               models=("timoshenko", "benscoter", "gbt_m8", "gbt_m8_shape"))
    fs.panel_title(axs[1, 1], "Tapered box distortion", "(d13 - d24) / 2 (mm), tip torque 1 kN m")
    fig.tight_layout()
    fs.save(fig, os.path.join(HERE, "channel_taper.png"))


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["rotating"]:
        rot = rotating_frequencies(tempfile.mkdtemp(prefix="short_cantilever_rot_"))
        with open(os.path.join(HERE, "summary_rotating.json"), "w", encoding="utf-8") as f:
            json.dump(rot, f, indent=1)
        rotating_figure(rot)
        print_table({"rotating_frequencies": rot})
    else:
        main()
