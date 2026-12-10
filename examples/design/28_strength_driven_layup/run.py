"""Sizing ply thicknesses to a first-ply-failure target from strength sensitivities.

Run from the repository root::

    python examples/design/28_strength_driven_layup/run.py

A ``strength`` response in ``layup_sensitivity.txt`` is a KS aggregate of the ply exposures of
a static job (``docs/r/R21_layup_sensitivity.md``): a smooth stand-in for the largest
exposure, ``f_max + ln(sum exp(rho (f_i - f_max))) / rho``, which lies above it by at most
``ln(n) / rho``. Its derivatives to the ply angles and thicknesses come from one adjoint
solve. That is what a sizing loop needs.

The beam is example 03's 6 m CFRP box: caps ``[45/−45/0₈/−45/45]``, webs ``[45/−45/−45/45]``,
on 8 Timoshenko elements. Two load cases at the tip size it: a flapwise force of 40 kN
(the caps' 0° plies carry it) and a torque of 40 kN m (the webs carry it). The design
variables are the thickness ``t_0`` of every 0° cap ply and the thickness ``t_w`` of every
web ply, both 0.5 mm to start. The target is first-ply failure at twice each load, that
is a KS exposure of 0.5 in each case.

1. **Derivatives.** The 2 x 2 matrix ``d KS_case / d (t_0, t_w)`` at the start (sums of the
   per-ply derivatives) against central differences.
2. **Sizing.** Newton's method on the two equations ``KS_flap = KS_torsion = 0.5``, one flap
   and one torsion job per iteration. An exposure falls roughly as ``1 / t``, so the steps
   are taken in ``u = 1 / t``, where the equations are nearly linear (a step in ``t`` itself
   would make the webs negative in the first iteration). The residual should fall
   quadratically.
3. **The sized design.** Its largest exposure in ``ply_failure.csv`` against the KS value:
   ``0 <= KS − f_max <= ln(n) / rho``, so first-ply failure lies at or beyond twice each load.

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
from thin_walled_jobs import CantileverSpec, Material, SectionSpec, results_dir, write_job, write_supports  # noqa: E402

CFRP = Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
B, H, T45 = 0.6, 0.3, 0.5e-3
L, N_EL = 6.0, 8
CASES = {"flap": [0, 0, 40e3, 0, 0, 0], "torsion": [0, 0, 0, 40e3, 0, 0]}   # N, N m
TARGET, RHO = 0.5, 500.0
START = np.array([0.5e-3, 0.5e-3])        # t_0, t_w (m)
FD_STEP = 1e-7
CAP_ZEROS, WEB_PLIES = range(3, 11), range(1, 5)


def section(t0: float, tw: float) -> SectionSpec:
    cap = [(1, 45, T45), (1, -45, T45)] + [(1, 0, t0)] * 8 + [(1, -45, T45), (1, 45, T45)]
    web = [(1, a, tw) for a in (45, -45, -45, 45)]
    return SectionSpec(
        points={1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
        walls=[(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 1), (4, 4, 1, 2)],
        materials={1: CFRP}, laminates={1: cap, 2: web}, n_sub=4)


def mass_per_length(t0: float, tw: float) -> float:
    return CFRP.rho * (2 * B * (4 * T45 + 8 * t0) + 2 * H * 4 * tw)


def run(work: str, name: str, t, case: str) -> dict:
    """One static job: the KS response, its gradient in ``(t_0, t_w)`` and the largest exposure."""
    from anisotropic_section_model.ply_failure import material_strength
    from onedfem.pre_processing.parsing.ply_strength_parser import format_ply_strength_file
    from onedfem.workflow_orchestrator.run_job import process_job

    spec = CantileverSpec(L, N_EL, "LinearTimoshenkoBeamElement3D", section(*t), CASES[case])
    job = os.path.join(work, "jobs", name)
    write_job(job, spec)
    write_supports(job, spec)
    st = material_strength(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6, p_TL_t=0.35, p_TL_c=0.30, p_TT=0.25)
    params = "".join(f"1 {p} thickness\n" for p in CAP_ZEROS) + "".join(f"2 {p} thickness\n" for p in WEB_PLIES)
    files = {"ply_strength.txt": format_ply_strength_file({1: st}),
             "layup_sensitivity.txt": "[Layup_Parameter]\n[laminate_id] [ply] [kind]\n" + params
             + f"[Response]\n[type] [node_id] [dof] [mode]\nstrength - exposure {RHO:g}\n"}
    for fname, text in files.items():
        with open(os.path.join(job, fname), "w", encoding="utf-8") as f:
            f.write(text)
    res = results_dir(os.path.join(work, "results", name))
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "secondary_results", "sensitivity", "layup_sensitivity.csv"), newline="",
              encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    d = np.array([float(r["derivative"]) for r in rows])
    with open(os.path.join(res, "secondary_results", "ply_failure", "ply_failure.csv"), newline="",
              encoding="utf-8") as f:
        pf = list(csv.DictReader(f))
    worst = max(pf, key=lambda r: float(r["exposure"]))
    n_ex = len(pf) * 2    # the KS sums both criteria of ``exposure`` at every point
    return {"ks": float(rows[0]["response_value"]), "grad": [float(d[:len(CAP_ZEROS)].sum()),
                                                             float(d[len(CAP_ZEROS):].sum())],
            "f_max": float(worst["exposure"]), "n": n_ex, "where": {k: worst[k] for k in ("element_id", "wall_id", "ply")}}


def study(work: str) -> dict:
    # 1. Derivatives at the start against central differences
    fd = np.zeros((2, 2))
    start = {c: run(work, f"start_{c}", START, c) for c in CASES}
    for i, c in enumerate(CASES):
        for j in range(2):
            e = np.zeros(2)
            e[j] = FD_STEP
            fd[i, j] = (run(work, "fd", START + e, c)["ks"] - run(work, "fd", START - e, c)["ks"]) / (2 * FD_STEP)
    adj = np.array([start[c]["grad"] for c in CASES])

    # 2. Newton on KS_case(t) = TARGET
    t, hist = START.copy(), []
    for it in range(8):
        r = start if it == 0 else {c: run(work, f"it{it}_{c}", t, c) for c in CASES}
        R = np.array([r[c]["ks"] for c in CASES]) - TARGET
        hist.append({"t0": float(t[0]), "tw": float(t[1]), "ks": [r[c]["ks"] for c in CASES],
                     "f_max": [r[c]["f_max"] for c in CASES], "residual": float(np.abs(R).max()),
                     "mass": mass_per_length(*t)})
        if np.abs(R).max() < 1e-7:   # laminate.txt holds thicknesses to 9 digits
            break
        # Exposure falls roughly as 1 / t, so the step is taken in u = 1 / t (dKS/du = -t^2 dKS/dt)
        J = np.array([r[c]["grad"] for c in CASES]) * -(t ** 2)
        t = 1.0 / (1.0 / t - np.linalg.solve(J, R))
    final = r
    return {
        "target": TARGET, "rho": RHO, "start": START.tolist(),
        "jacobian_adjoint": adj.tolist(), "jacobian_fd": fd.tolist(),
        "history": hist,
        "final": {c: {"ks": final[c]["ks"], "f_max": final[c]["f_max"], "n": final[c]["n"], "where": final[c]["where"],
                      "ks_bound": float(np.log(final[c]["n"]) / RHO)} for c in CASES},
    }


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Iterations are markers; the target is a labelled line."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    h = s["history"]
    it = np.arange(len(h))
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    for k, c in enumerate(CASES):
        fs.solves(ax, it, [q["ks"][k] for q in h], color=fs.colour("", k), label=f"KS exposure, {c}")
        fs.solves(ax, it, [q["f_max"][k] for q in h], color=fs.colour("", k), marker="^",
                  label=f"largest exposure (ply_failure.csv), {c}")
    ax.axhline(s["target"], color=fs.INK, ls="--", lw=0.8, label="target 0.5: first-ply failure at twice the load")
    ax.set(xlabel="Newton iteration", ylabel="exposure", xticks=it)
    fs.panel_title(ax, "Exposures along the sizing", f"KS with rho = {s['rho']:g}")
    ax.legend(loc="lower right", fontsize=6.5)

    ax = axes[1]
    fs.solves(ax, it, [1e3 * q["t0"] for q in h], color=fs.colour("", 2), ms=9, label="t_0, every 0° cap ply")
    fs.solves(ax, it, [1e3 * q["tw"] for q in h], color=fs.colour("", 3), marker="s", label="t_w, every web ply")
    ax.set(xlabel="Newton iteration", ylabel="ply thickness (mm)", xticks=it, ylim=(0, 0.55))
    fs.panel_title(ax, "Design variables", f"mass per length {h[0]['mass']:.2f} → {h[-1]['mass']:.2f} kg/m")
    ax.legend(loc="lower left", fontsize=7)

    ax = axes[2]
    res = [q["residual"] for q in h]
    fs.solves(ax, it, res, color=fs.colour("", 0), label="max |KS − 0.5| over the cases")
    ax.set(xlabel="Newton iteration", ylabel="residual", yscale="log", xticks=it)
    fs.panel_title(ax, "Convergence", "one flap and one torsion job per iteration")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "strength_driven_layup.png"))


def checks(s: dict) -> list:
    """The example's checks against their references (V19)."""
    adj, fd = np.array(s["jacobian_adjoint"]), np.array(s["jacobian_fd"])
    rel = float(np.abs(adj - fd).max() / np.abs(fd).max())
    out = [Check("KS derivatives at the start, 2 x 2, worst difference / largest entry", rel, None, 1e-6,
                 "central differences", "", 1, 3),
           Check("Newton residual at the sized design, max |KS − 0.5|", s["history"][-1]["residual"], None, 1e-7,
                 "the target", "", 1, 3)]
    for c, f in s["final"].items():
        out.append(Check(f"{c}: KS − f_max − ln(n) / 2ρ at the sized design, so KS − f_max lies in [0, {f['ks_bound']:.4f}]",
                         f["ks"] - f["f_max"] - 0.5 * f["ks_bound"], None, 0.5 * f["ks_bound"],
                         "the KS bound", "", 1, 4))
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
    print("adjoint", np.array(s["jacobian_adjoint"]), "\nfd", np.array(s["jacobian_fd"]))
    for k, q in enumerate(s["history"]):
        print(f"it {k}: t0 {1e3 * q['t0']:.5f} mm, tw {1e3 * q['tw']:.5f} mm, KS {np.round(q['ks'], 6)}, "
              f"f_max {np.round(q['f_max'], 5)}, residual {q['residual']:.2e}, mass {q['mass']:.4f} kg/m")
    for c, f in s["final"].items():
        print(c, f)
    enforce(s)
