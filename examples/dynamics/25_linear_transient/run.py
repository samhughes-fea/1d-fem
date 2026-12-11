"""Linear transient response of a damped cantilever, against the exact modal solution.

Run from the repository root::

    python examples/dynamics/25_linear_transient/run.py

The strip cantilever of example 24 (``examples/_shared/strip_cantilever.py``) with Rayleigh
damping, integrated by 1d-fem's linear transient job (``[Type] transient``, Newmark average
acceleration, ``docs/u/U4_analysis_settings.md``) from rest:

1. **Step load**: a unit tip force switched on at ``t = 0``.
2. **Resonant forcing**: ``F(t) = F_ref (1 + sin(2 pi f2 t))`` at the second natural
   frequency (``force_analytic = sin``), which builds up over the run.

The reference is exact: every mode of the continuous beam answers as a damped oscillator
with the Rayleigh ratio ``zeta_n = alpha / (2 w_n) + beta w_n / 2``, from rest, summed over
300 modes. Each case is run at four time steps to show Newmark's second-order accuracy.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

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
from strip_cantilever import (  # noqa: E402
    ALPHA, BETA, ELEMENT, L, N_EL, natural_frequencies, rayleigh_ratios, run_job, tip_participation, write_job,
)

N_MODES = 300
CASES = {
    "step": {"end": 2.5, "steps": (4e-3, 2e-3, 1e-3, 5e-4), "dt": 1e-3, "forcing": ""},
    "resonant": {"end": 4.0, "steps": (4e-3, 2e-3, 1e-3, 5e-4), "dt": 5e-4, "forcing": "sin"},
}


# --------------------------------------------------------------------------- exact solution
def _free(wn, z, q0, v0, t):
    """``q'' + 2 z wn q' + wn^2 q = 0`` from ``q(0) = q0``, ``q'(0) = v0``, through the two
    roots (complex for light damping, real for the overdamped high modes)."""
    d = wn * np.sqrt(z ** 2 - 1 + 0j)
    r1, r2 = -z * wn + d, -z * wn - d
    c1 = (v0 - r2 * q0) / (r1 - r2)
    return c1 * np.exp(r1 * t) + (q0 - c1) * np.exp(r2 * t)


def exact_tip(t: np.ndarray, forcing: str, f_hz: float = 0.0) -> np.ndarray:
    """Tip deflection (m) under ``F_ref = 1 N`` from rest: the step response plus, for
    ``sin``, the response to ``sin(2 pi f t)``, each mode a damped oscillator."""
    wn = natural_frequencies(N_MODES)
    z = rayleigh_ratios(wn)
    p = tip_participation()
    tt = np.asarray(t, dtype=float)[:, None]
    q = p / wn ** 2 * (1 + _free(wn, z, -1.0, 0.0, tt))
    if forcing == "sin":
        W = 2 * np.pi * f_hz
        H = p / (wn ** 2 - W ** 2 + 2j * z * wn * W)
        q = q + np.imag(H * np.exp(1j * W * tt)) + _free(wn, z, -np.imag(H), -np.imag(1j * W * H), tt)
    return np.real(q).sum(axis=1)


# --------------------------------------------------------------------------- the 1d-fem jobs
def settings(dt: float, end: float, forcing: str, f_hz: float) -> str:
    text = ("[Simulation]\n[Type]\ntransient\n\n[Transient]\nenabled = true\nscheme = newmark\n"
            f"time_step = {dt:g}\nend_time = {end:g}\nrayleigh_alpha = {ALPHA:g}\nrayleigh_beta = {BETA:g}\n")
    if forcing == "sin":
        text += (f"force_analytic = sin\nforce_analytic_amplitude = 1\nforce_analytic_frequency_hz = {f_hz:.12g}\n"
                 "force_analytic_phase_rad = 0\n")
    return text


def run(job_dir: str, work: str):
    """Run a transient job; return the times and the nodal displacements ``(n_t, n_nodes, 6)``."""
    name = os.path.basename(job_dir)
    out = os.path.join(run_job(job_dir, work), "primary_results", "dynamic_results")
    t = np.loadtxt(os.path.join(out, f"{name}_time.txt"))
    U = np.loadtxt(os.path.join(out, f"{name}_displacements.txt"))
    return t, U.reshape(t.size, -1, 6)


def study(work: str) -> dict:
    f2 = natural_frequencies(2)[1] / (2 * np.pi)
    out = {"f2_hz": float(f2), "zeta": rayleigh_ratios(natural_frequencies(4)).tolist(), "cases": {}}
    for name, case in CASES.items():
        conv = []
        for dt in case["steps"]:
            t, U = run(write_job(os.path.join(work, "jobs", f"{name}_{dt:g}"),
                                 settings(dt, case["end"], case["forcing"], f2)), work)
            w = U[:, N_EL, 2]
            ref = exact_tip(t, case["forcing"], f2)
            err = float(np.abs(w - ref).max() / np.abs(ref).max())
            conv.append({"dt": dt, "max_difference": err})
            if dt == case["dt"]:
                keep = {"t": t.tolist(), "tip": w.tolist(), "exact": ref.tolist(), "max_difference": err,
                        "peak": float(np.abs(ref).max())}
                # shapes at three times, all six DOFs per node, for the shape-function field
                idx = [int(np.argmin(np.abs(t - s))) for s in np.linspace(0, case["end"], 5)[1:4]]
                keep["snapshots"] = [{"t": float(t[k]), "U": U[k].tolist()} for k in idx]
        rates = [np.log2(a["max_difference"] / b["max_difference"]) for a, b in zip(conv, conv[1:])]
        out["cases"][name] = {**keep, "convergence": conv, "order": rates}
    return out


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Time steps are markers (every 10th shown); the exact modal solution is the line; the
    deflected beam at a few times is each element's Hermite field with its nodes."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs
    from onedfem.post_processing.graphical_visualisers.beam_field_sampling import beam_curve

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 4, figsize=(17, 4.1), gridspec_kw={"width_ratios": [1.3, 1.3, 1, 1]})
    titles = {"step": ("Step load at the tip", "unit force from t = 0"),
              "resonant": ("Resonant forcing", f"F = 1 + sin(2π f₂ t), f₂ = {s['f2_hz']:.3f} Hz")}
    for ax, (name, c) in zip(axes[:2], s["cases"].items()):
        t = np.array(c["t"])
        fs.analytic(ax, t, 1e3 * np.array(c["exact"]), label=f"exact, {N_MODES} modes")
        every = 10
        fs.solves(ax, t[::every], 1e3 * np.array(c["tip"])[::every], color=fs.colour("Timoshenko"), ms=2.2,
                  label=f"1d-fem Newmark, Δt = {CASES[name]['dt'] * 1e3:g} ms (every {every}th step)")
        ax.set(xlabel="t (s)", ylabel="tip deflection (mm)")
        fs.panel_title(ax, titles[name][0], f"{titles[name][1]}; largest difference "
                                            f"{100 * c['max_difference']:.3f} % of the peak")
        if name == "resonant":
            ax.set_ylim(top=1.35e3 * c["peak"])
        ax.legend(loc="upper left" if name == "resonant" else "upper right", fontsize=7)
    ax = axes[2]
    for j, (name, c) in enumerate(s["cases"].items()):
        dt = np.array([r["dt"] for r in c["convergence"]])
        e = np.array([r["max_difference"] for r in c["convergence"]])
        fs.solves(ax, dt * 1e3, 100 * e, color=fs.colour("", j), label=f"{name}, order {np.mean(c['order']):.2f}")
        ax.loglog(dt * 1e3, 100 * e[0] * (dt / dt[0]) ** 2, color=fs.MUTED, lw=0.7, ls=":",
                  label="slope 2" if j == 0 else None)
    ax.set(xlabel="time step Δt (ms)", ylabel="largest difference (% of peak)")
    ax.set_xticks(dt * 1e3)
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Time-step refinement", "one transient job per step")
    ax.legend(loc="upper left", fontsize=7)
    ax = axes[3]
    x = np.linspace(0, L, N_EL + 1)
    for j, sn in enumerate(s["cases"]["step"]["snapshots"]):
        U = np.array(sn["U"])
        xs, w = beam_curve(x, U, 2, ELEMENT)
        c = fs.colour("", j)
        fs.field(ax, xs, 1e3 * w, color=c, label=f"t = {sn['t']:.3f} s")
        fs.nodal(ax, x[::4], 1e3 * U[::4, 2], color=c)
    ax.set(xlabel="x (m)", ylabel="deflection w (mm)")
    fs.panel_title(ax, "Step load: the beam", "Hermite field of each element")
    ax.legend(loc="upper left", fontsize=7)
    fs.marks_legend(ax, ("field", "nodal"), loc="lower right", labels={"nodal": "nodal value (every 4th)"})
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "linear_transient.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    st, rs = s["cases"]["step"], s["cases"]["resonant"]
    src = f"exact damped modal solution, {N_MODES} modes"
    return [
        Check(f"Step load, Δt = {CASES['step']['dt'] * 1e3:g} ms, largest difference / peak", st["max_difference"],
              None, 2e-4, src, "%", 100, 3),
        Check(f"Resonant forcing, Δt = {CASES['resonant']['dt'] * 1e3:g} ms, largest difference / peak",
              rs["max_difference"], None, 1e-3, src, "%", 100, 3),
        Check("Newmark order of accuracy, step load (Δt 1 to 0.5 ms)", st["order"][-1], 2.0, 0.05,
              "average acceleration is second order", "", 1, 3),
        Check("Newmark order of accuracy, resonant forcing (Δt 1 to 0.5 ms)", rs["order"][-1], 2.0, 0.05,
              "average acceleration is second order", "", 1, 3),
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
    for name, c in s["cases"].items():
        print(name, [f"{r['dt']:g}: {100 * r['max_difference']:.4f} %" for r in c["convergence"]],
              "order", np.round(c["order"], 3))
    enforce(s)
