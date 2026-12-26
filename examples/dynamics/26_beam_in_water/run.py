"""A beam in water: added mass, rotary added inertia, and weight with buoyancy.

Run from the repository root::

    python examples/dynamics/26_beam_in_water/run.py

The strip cantilever of examples 24 and 25 (``examples/_shared/strip_cantilever.py``), as a
flat plate of 50 mm chord in sea water (1025 kg/m^3), in eigen jobs:

1. **Added mass** (``[AddedMass] model = strip_heave``, ``mass_per_length`` and ``inertia_per_length``,
   ``docs/u/U4_analysis_settings.md``). The strip-theory added mass per length
   ``rho_f pi (c/2)^2`` and pitch inertia ``rho_f pi (c/2)^4 / 8`` are uniform, so every
   flap frequency falls by exactly ``sqrt(m / (m + m_a))`` and every twist frequency by
   ``sqrt(I_p / (I_p + I_a))``.
2. **Standing in water** (``[Hydrostatic]``): the beam stands up from a clamped base, its
   weight less its buoyancy compresses it, ``N(x) = -q (L - x)`` with ``q = (rho - rho_f) A g``.
   The compression lowers the flap frequency, to zero at Greenhill's buckling load
   ``q L^3 / EI = 7.837``. The example sweeps ``g`` to load the column from 0 to 97 % of
   that. The reference solves ``EI w'''' + q ((L - x) w')' = (m + m_a) w^2 w`` exactly by
   shooting (DOP853, tolerance 1e-12) from the clamped base to the free top.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import json
import logging
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402
from strip_cantilever import A, E, I, L, RHO, run_job, write_job  # noqa: E402

RHO_F, CHORD = 1025.0, 0.05
I_X = 1e-7                       # polar moment for the twist inertia, rho I_x = 2.7e-4 kg m
N_FLAP = 4
LOADINGS = (0.0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.85, 0.92, 0.97)   # q L^3 / EI over Greenhill's
M_A = RHO_F * np.pi * (CHORD / 2) ** 2       # flat plate heave added mass, kg/m (Newman 1977)
I_A = RHO_F * np.pi * (CHORD / 2) ** 4 / 8   # its pitch added inertia about mid-chord, kg m^2/m
ADDED = (f"[AddedMass]\nmodel = strip_heave\nmass_per_length = {M_A!r}\n"
         f"inertia_per_length = {I_A!r}\nheave_local_axis = z\n")


# --------------------------------------------------------------------------- exact references
def added_mass() -> dict:
    m, ma = RHO * A, M_A
    Ip, Ia = RHO * I_X, I_A
    return {"m": m, "m_a": ma, "I_p": Ip, "I_a": Ia,
            "heave_ratio": float(np.sqrt(m / (m + ma))), "pitch_ratio": float(np.sqrt(Ip / (Ip + Ia)))}


def _tip(w: float, q: float, m: float) -> float:
    """The free-top determinant of the standing column at ``w`` (rad/s). State
    ``(w, w', w'', V)`` with ``V = EI w''' + q (L - x) w'``, ``V' = m w^2 w``."""
    EI = E * I

    def f(x, y):
        return [y[1], y[2], (y[3] - q * (L - x) * y[1]) / EI, m * w * w * y[0]]

    cols = [solve_ivp(f, (0.0, L), y0, method="DOP853", rtol=1e-12, atol=1e-14).y[[2, 3], -1]
            for y0 in ([0, 0, 1, 0], [0, 0, 0, 1])]
    return float(np.linalg.det(np.array(cols).T))


def greenhill() -> float:
    """``q L^3 / EI`` at which the standing column buckles (``w = 0`` root)."""
    EI = E * I
    return brentq(lambda q: _tip(0.0, q, 1.0), EI / L ** 3, 9 * EI / L ** 3, xtol=1e-12) * L ** 3 / EI


def standing_frequency(q: float, m: float) -> float:
    """First flap frequency (Hz) of the standing column under ``q`` (N/m)."""
    ws = np.linspace(1e-3, 12.0, 300)
    d = [_tip(w, q, m) for w in ws]
    k = next(i for i in range(len(ws) - 1) if np.sign(d[i]) != np.sign(d[i + 1]))
    return brentq(_tip, ws[k], ws[k + 1], args=(q, m), xtol=1e-13) / (2 * np.pi)


# --------------------------------------------------------------------------- the 1d-fem jobs
def eigen(work: str, name: str, extra: str, n_modes: int = 6):
    settings = f"[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = {n_modes}\n\n{extra}"
    res = run_job(write_job(os.path.join(work, "jobs", name), settings, I_x=I_X, tip_load=False), work)
    out = os.path.join(res, "primary_results", "modal_results")
    f = np.loadtxt(os.path.join(out, f"{name}_frequencies.txt"))
    modes = np.loadtxt(os.path.join(out, f"{name}_mode_shapes.txt")).reshape(-1, 6, f.size)
    twist = np.abs(modes[:, 3]).max(axis=0) > 1e3 * np.abs(modes[:, 2]).max(axis=0)
    return f, twist


def study(work: str) -> dict:
    ref = added_mass()
    dry, tw_d = eigen(work, "dry", "")
    wet, tw_w = eigen(work, "wet", ADDED)
    flap = (dry[~tw_d][:N_FLAP], wet[~tw_w][:N_FLAP])
    pitch = (dry[tw_d][0], wet[tw_w][0])
    gh = greenhill()
    m_wet = ref["m"] + ref["m_a"]
    rows = []
    for r in LOADINGS:
        q = r * gh * E * I / L ** 3
        g = q / ((RHO - RHO_F) * A)
        f, tw = eigen(work, f"standing_{r:g}", ADDED + f"\n[Hydrostatic]\ngravity = {-g:.12g}, 0, 0\n"
                      f"buoyancy_per_length = {RHO_F * A * g!r}\n", n_modes=3)
        f1 = float(f[~tw][0])
        exact = standing_frequency(q, m_wet)
        rows.append({"loading": r, "g": g, "q": q, "onedfem": f1, "exact": exact, "difference": f1 / exact - 1})
    f0 = rows[0]["exact"]
    for row in rows:
        # near buckling f -> 0, so the frequency is compared as f^2 / f0^2, the stiffness left
        row["stiffness_difference"] = (row["onedfem"] ** 2 - row["exact"] ** 2) / f0 ** 2
    return {"added_mass": ref, "greenhill": gh,
            "flap_dry": flap[0].tolist(), "flap_wet": flap[1].tolist(),
            "flap_ratio": (flap[1] / flap[0]).tolist(),
            "pitch_dry": float(pitch[0]), "pitch_wet": float(pitch[1]), "pitch_ratio": float(pitch[1] / pitch[0]),
            "standing": rows}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Every frequency is one eigen solve, so 1d-fem values are markers; the closed forms
    and the exact column solution are lines or hollow markers."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    am = s["added_mass"]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.1))
    ax = axes[0]
    k = np.arange(1, N_FLAP + 1)
    ax.axhline(am["heave_ratio"], color=fs.INK, lw=0.9, ls="--", label="√(m / (m + mₐ)), exact")
    ax.axhline(am["pitch_ratio"], color=fs.MUTED, lw=0.9, ls="--", label="√(I_p / (I_p + Iₐ)), exact")
    fs.solves(ax, k, s["flap_ratio"], color=fs.colour("Timoshenko"), label="flap modes 1-4, 1d-fem")
    fs.solves(ax, [1], [s["pitch_ratio"]], color=fs.colour("GBT"), marker="s", label="first twist mode, 1d-fem")
    ax.set(xlabel="mode", ylabel="frequency in water / in air", xticks=k, ylim=(0.7, 0.85))
    fs.panel_title(ax, "Added mass of a 50 mm plate", f"mₐ = {am['m_a']:.3f} kg/m on m = {am['m']:.2f} kg/m")
    ax.legend(loc="upper right", fontsize=7)

    st = s["standing"]
    r = np.array([row["loading"] for row in st])
    f0 = st[0]["exact"]
    ax = axes[1]
    rr = np.linspace(0, 0.99, 34)
    m_wet = am["m"] + am["m_a"]
    ff = [standing_frequency(x * s["greenhill"] * E * I / L ** 3, m_wet) for x in rr]
    fs.analytic(ax, rr * s["greenhill"], (np.array(ff) / f0) ** 2, label="exact (shooting)")
    fs.solves(ax, r * s["greenhill"], (np.array([row["onedfem"] for row in st]) / f0) ** 2,
              color=fs.colour("Timoshenko"), label="1d-fem, one eigen job per load")
    ax.axvline(s["greenhill"], color=fs.MUTED, lw=0.8, ls=":")
    ax.text(s["greenhill"], 0.9, f" Greenhill\n {s['greenhill']:.3f}", fontsize=7, color=fs.MUTED, va="top")
    ax.set(xlabel="weight in water q L³ / EI", ylabel="(f₁ / f₁ unloaded)²", xlim=(0, 8.6), ylim=(0, 1.05))
    fs.panel_title(ax, "Standing in water", "weight less buoyancy compresses the column")
    ax.legend(loc="lower left", fontsize=7)
    ax = axes[2]
    fs.solves(ax, r * s["greenhill"], [100 * row["difference"] for row in st], color=fs.colour("Timoshenko"),
              label="f₁, relative")
    fs.solves(ax, r * s["greenhill"], [100 * row["stiffness_difference"] for row in st], color=fs.colour("GBT"),
              marker="s", label="(f₁ / f₁ unloaded)²")
    ax.axhline(0, color=fs.MUTED, lw=0.6)
    ax.set(xlabel="weight in water q L³ / EI", ylabel="1d-fem − exact (%)")
    fs.panel_title(ax, "Difference from the exact column", "40 Euler-Bernoulli elements")
    ax.legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "beam_in_water.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    am = s["added_mass"]
    worst = max(s["standing"], key=lambda row: abs(row["stiffness_difference"]))
    return [
        Check("Flap frequency in water / in air, modes 1-4, largest difference",
              max(abs(v / am["heave_ratio"] - 1) for v in s["flap_ratio"]), None, 1e-5,
              "√(m / (m + mₐ)), strip theory", "%", 100, 2),
        Check("Twist frequency in water / in air", s["pitch_ratio"], am["pitch_ratio"], 1e-5,
              "√(I_p / (I_p + Iₐ)), strip theory", "", 1, 6),
        Check(f"Standing column, (f₁ / f₁ unloaded)², largest difference (at {worst['loading']:.0%} of Greenhill)",
              abs(worst["stiffness_difference"]), None, 5e-4, "exact column by shooting", "%", 100, 3),
        Check("Greenhill's load used by the reference, q L³ / EI", s["greenhill"], 7.8373, 1e-4,
              "Greenhill (1881), 7.837", "", 1, 5),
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
    print("flap ratio", np.round(s["flap_ratio"], 7), "exact", round(s["added_mass"]["heave_ratio"], 7))
    print("pitch ratio", round(s["pitch_ratio"], 7), "exact", round(s["added_mass"]["pitch_ratio"], 7))
    for row in s["standing"]:
        print(f"{row['loading']:.2f}  {row['onedfem']:.6f}  {row['exact']:.6f}  {100 * row['difference']:+.4f} %"
              f"  {100 * row['stiffness_difference']:+.4f} %")
    enforce(s)
