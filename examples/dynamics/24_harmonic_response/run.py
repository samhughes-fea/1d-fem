"""Harmonic response of a damped cantilever: direct sweep and modal superposition, against exact.

Run from the repository root::

    python examples/dynamics/24_harmonic_response/run.py

A slender cantilever is driven by a harmonic tip force. Two harmonic jobs
(``[Type] harmonic``, ``docs/u/U12_harmonic_analysis.md``):

1. **Direct frequency sweep with Rayleigh damping** ``C = alpha M + beta K``. The exact
   response of the Euler-Bernoulli beam with this damping is the undamped one with complex
   coefficients: ``EI (1 + i w beta) w'''' = rho A (w^2 - i w alpha) w``. The tip receptance
   and the deflected shape at any frequency are closed forms in the complex wavenumber.
2. **Modal superposition** with a constant modal damping ratio, truncated at 2, 4 and 8
   modes. The exact reference is the same sum over the beam's exact modes, taken to 300
   modes, so the difference is the truncation.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import sys

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402

# a slender aluminium strip: radius of gyration 0.3 mm on a 1 m span, so rotary inertia,
# which the 1d-fem element includes and the reference leaves out, moves nothing
L, E, RHO, A, I = 1.0, 70e9, 2700.0, 1e-3, 1e-10
N_EL = 40
ELEMENT = "LinearEulerBernoulliBeamElement3D"
ALPHA, BETA = 0.5, 2e-4                 # Rayleigh damping: 4.4 % at mode 1, 1.9 % at mode 4
ZETA = 0.02                             # modal damping of the superposition path
F_MIN, F_MAX, N_F = 0.1, 40.0, 400      # Hz
TRUNCATIONS = (2, 4, 8)
SHAPE_MODES = (1, 3)                    # deflected shapes at these resonances


# --------------------------------------------------------------------------- exact references
def _wavenumber(f: np.ndarray):
    w = 2 * np.pi * np.asarray(f, dtype=float)
    EIc = E * I * (1 + 1j * w * BETA)
    return EIc, (RHO * A * (w ** 2 - 1j * w * ALPHA) / EIc) ** 0.25


def exact_receptance(f: np.ndarray) -> np.ndarray:
    """Tip deflection per unit tip force (m/N), Rayleigh-damped Euler-Bernoulli cantilever."""
    EIc, b = _wavenumber(f)
    bl = b * L
    return L ** 3 / (EIc * bl ** 3) * (np.cosh(bl) * np.sin(bl) - np.sinh(bl) * np.cos(bl)) / (1 + np.cos(bl) * np.cosh(bl))


def exact_shape(f: float, x: np.ndarray) -> np.ndarray:
    """Deflection ``w(x)`` (complex, m) under a unit tip force at ``f`` Hz:
    ``w = c1 cosh bx + c2 sinh bx + c3 cos bx + c4 sin bx``, clamped root, ``EI w'' = 0`` and
    ``EI w''' = -1`` at the tip."""
    EIc, b = _wavenumber(f)
    bL = b * L
    M = np.array([[1, 0, 1, 0],
                  [0, b, 0, b],
                  [b ** 2 * np.cosh(bL), b ** 2 * np.sinh(bL), -b ** 2 * np.cos(bL), -b ** 2 * np.sin(bL)],
                  [b ** 3 * np.sinh(bL), b ** 3 * np.cosh(bL), b ** 3 * np.sin(bL), -b ** 3 * np.cos(bL)]],
                 dtype=complex)
    c = np.linalg.solve(M, np.array([0, 0, 0, -1 / EIc], dtype=complex))
    return c[0] * np.cosh(b * x) + c[1] * np.sinh(b * x) + c[2] * np.cos(b * x) + c[3] * np.sin(b * x)


def exact_natural_frequencies(n: int) -> np.ndarray:
    """rad/s, from ``1 + cos(bL) cosh(bL) = 0``, solved as ``cos(bL) + 1 / cosh(bL) = 0``."""
    roots = [brentq(lambda x: np.cos(x) + 2 * np.exp(-x) / (1 + np.exp(-2 * x)), (k - 0.5) * np.pi - 0.5, (k - 0.5) * np.pi + 0.5)
             for k in range(1, n + 1)]
    return np.array(roots) ** 2 * np.sqrt(E * I / (RHO * A * L ** 4))


def exact_modal_receptance(f: np.ndarray, n_modes: int = 300) -> np.ndarray:
    """``sum_n phi_n(L)^2 / (w_n^2 - w^2 + 2 i zeta w_n w)``; a mass-normalised cantilever
    mode has ``phi_n(L)^2 = 4 / (rho A L)``."""
    wn = exact_natural_frequencies(n_modes)
    w = 2 * np.pi * np.asarray(f, dtype=float)[:, None]
    return (4 / (RHO * A * L) / (wn ** 2 - w ** 2 + 2j * ZETA * wn * w)).sum(axis=1)


# --------------------------------------------------------------------------- the 1d-fem jobs
def write_job(job_dir: str, harmonic: str) -> str:
    """A cantilever along ``x`` clamped at ``x = 0``, a unit ``F_z`` at the tip; the lag plane
    (``v``, ``theta_z``) is held at every node, so the bending modes are the flap modes."""
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)
    n = N_EL

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {i * L / n:.12g} 0 0\n" for i in range(n + 1)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {ELEMENT} 3 4 4 0 0 3 2\n" for e in range(n)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {E / 2.6:.10g} 0.3 {RHO:g}\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]\n"
      + "".join(f"{e} {A:g} 0 {I:g} {I:g} {2 * I:g}\n" for e in range(n)))
    w("point_load.txt", f"[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n{L:g} 0 0 0 0 1 0 0 0\n")
    rows = [(0, d) for d in ("UX", "UY", "UZ", "RX", "RY", "RZ")]
    rows += [(i, d) for i in range(1, n + 1) for d in ("UY", "RZ")]
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{k} {i} {d} 0.0 displacement\n" for k, (i, d) in enumerate(rows)))
    w("simulation_settings.txt", "[Simulation]\n[Type]\nharmonic\n\n[Harmonic]\n"
      f"frequency_min_hz = {F_MIN:g}\nfrequency_max_hz = {F_MAX:g}\nnum_frequency_points = {N_F}\n" + harmonic)
    return job_dir


def run(job_dir: str, work: str):
    """Run a harmonic job; return the frequencies (Hz) and the complex displacements
    ``(n_nodes, 6, n_frequencies)``."""
    from onedfem.workflow_orchestrator.run_job import process_job

    name = os.path.basename(job_dir)
    res = os.path.join(work, "results", name)
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    out = os.path.join(res, "primary_results", "harmonic_results")
    f = np.loadtxt(os.path.join(out, f"{name}_frequencies_hz.txt"))
    U = (np.loadtxt(os.path.join(out, f"{name}_displacement_real.txt"))
         + 1j * np.loadtxt(os.path.join(out, f"{name}_displacement_imag.txt")))
    return f, U.reshape(-1, 6, f.size)


def study(work: str) -> dict:
    f, U = run(write_job(os.path.join(work, "jobs", "direct"),
                         f"modal_damping_ratio = 0\nrayleigh_alpha = {ALPHA:g}\nrayleigh_beta = {BETA:g}\n"), work)
    tip = U[-1, 2]
    ref = exact_receptance(f)
    ratio = tip / ref
    # deflected shapes at the resonances: the sample nearest each damped peak
    wn = exact_natural_frequencies(max(SHAPE_MODES)) / (2 * np.pi)
    shapes = []
    for m in SHAPE_MODES:
        k = int(np.argmin(np.abs(f - wn[m - 1])))
        Uk = U[:, :6, k]
        x = np.linspace(0, L, N_EL + 1)
        shapes.append({"mode": m, "f": float(f[k]), "real": Uk.real.tolist(), "imag": Uk.imag.tolist(),
                       "max_difference": float(np.abs(Uk[:, 2] - exact_shape(f[k], x)).max()
                                               / np.abs(exact_shape(f[k], x)).max())})
    modal = []
    ref_modal = exact_modal_receptance(f)
    for n in TRUNCATIONS:
        fm, Um = run(write_job(os.path.join(work, "jobs", f"modal_{n}"),
                               f"modal_damping_ratio = {ZETA:g}\nuse_modal_superposition = true\n"
                               f"modal_superposition_num_modes = {n}\n"), work)
        tm = Um[-1, 2]
        modal.append({"modes": n, "abs": np.abs(tm).tolist(),
                      "l2_difference": float(np.linalg.norm(tm - ref_modal) / np.linalg.norm(ref_modal)),
                      "static_difference": float(abs(tm[0] / ref_modal[0] - 1))})
    return {"f": f.tolist(), "abs": np.abs(tip).tolist(), "phase": np.angle(tip).tolist(),
            "exact_abs": np.abs(ref).tolist(), "exact_phase": np.angle(ref).tolist(),
            "amplitude_difference": float(np.abs(np.abs(ratio) - 1).max()),
            "phase_difference": float(np.abs(np.angle(ratio)).max()),
            "static_tip": float(abs(tip[0])), "static_exact": L ** 3 / (3 * E * I),
            "natural_frequencies_hz": wn.tolist(), "shapes": shapes,
            "modal_exact_abs": np.abs(ref_modal).tolist(), "modal": modal}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Every frequency sample is one solve, so 1d-fem sweeps are markers; the exact responses
    are analytic lines; deflected shapes are each element's shape-function field."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs
    from onedfem.post_processing.graphical_visualisers.beam_field_sampling import beam_curve

    fs.use()
    import matplotlib.pyplot as plt

    f = np.array(s["f"])
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.1))
    ax = axes[0]
    fs.analytic(ax, f, s["exact_abs"], label="exact (complex wavenumber)")
    fs.solves(ax, f, s["abs"], color=fs.colour("Timoshenko"), ms=2.2, label=f"1d-fem direct sweep, {N_EL} elements")
    ax.set(yscale="log", xlabel="frequency (Hz)", ylabel="|tip deflection / tip force| (m/N)")
    fs.panel_title(ax, "Tip receptance, Rayleigh damping",
                   f"α = {ALPHA:g} 1/s, β = {BETA:g} s; largest difference {100 * s['amplitude_difference']:.3f} %")
    ax.legend(loc="upper right")
    ax = axes[1]
    fs.analytic(ax, f, np.degrees(s["exact_phase"]), label="exact")
    fs.solves(ax, f, np.degrees(s["phase"]), color=fs.colour("Timoshenko"), ms=2.2, label="1d-fem")
    ax.set(xlabel="frequency (Hz)", ylabel="phase of the tip deflection (°)", yticks=[-180, -90, 0, 90, 180])
    fs.panel_title(ax, "Phase", f"largest difference {s['phase_difference']:.1e} rad")
    ax.legend(loc="upper right")
    ax = axes[2]
    fs.analytic(ax, f, s["modal_exact_abs"], label="exact, 300 modes")
    for j, m in enumerate(s["modal"]):
        fs.solves(ax, f, m["abs"], color=fs.colour("", j + 1), ms=2.2,
                  label=f"1d-fem, {m['modes']} modes: {100 * m['l2_difference']:.2g} % (L2)")
    ax.set(yscale="log", xlabel="frequency (Hz)", ylabel="|tip receptance| (m/N)")
    fs.panel_title(ax, "Modal superposition", f"ζ = {ZETA:g} on every mode; truncation shows below the resonances")
    ax.legend(loc="upper right", fontsize=6.5)
    ax = axes[3]
    x = np.linspace(0, L, N_EL + 1)
    xa = np.linspace(0, L, 201)
    for j, sh in enumerate(s["shapes"]):
        c = fs.colour("", j)
        xs, re = beam_curve(x, np.array(sh["real"]), 2, ELEMENT)
        _, im = beam_curve(x, np.array(sh["imag"]), 2, ELEMENT)
        amp = np.abs(exact_shape(sh["f"], xa)).max()
        fs.field(ax, xs, np.hypot(re, im) / amp, color=c, label=f"near mode {sh['mode']}, {sh['f']:.1f} Hz")
        fs.nodal(ax, x[::4], np.abs(np.array(sh["real"])[::4, 2] + 1j * np.array(sh["imag"])[::4, 2]) / amp, color=c)
        fs.analytic(ax, xa, np.abs(exact_shape(sh["f"], xa)) / amp, label="exact" if j == 0 else None, lw=0.6)
    ax.set(xlabel="x (m)", ylabel="|w(x)| / largest exact |w|")
    fs.panel_title(ax, "Deflected shape at resonance", "amplitude from the real and imaginary fields")
    ax.legend(loc="upper left")
    fs.marks_legend(ax, ("field", "nodal"), loc="center left", labels={"nodal": "nodal value (every 4th)"})
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "harmonic_response.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    rows = [
        Check("Direct sweep, largest tip amplitude difference", s["amplitude_difference"], None, 1e-3,
              "exact Rayleigh-damped Euler-Bernoulli cantilever", "%", 100, 3),
        Check("Direct sweep, largest phase difference", s["phase_difference"], None, 1e-3,
              "exact Rayleigh-damped Euler-Bernoulli cantilever", "rad", 1, 2),
    ]
    rows += [Check(f"Deflected shape near mode {sh['mode']}, largest difference / peak", sh["max_difference"], None,
                   1e-3, "exact Rayleigh-damped Euler-Bernoulli cantilever", "%", 100, 3) for sh in s["shapes"]]
    m8 = s["modal"][-1]
    rows.append(Check(f"Modal superposition, {m8['modes']} modes, L2 difference", m8["l2_difference"], None, 5e-4,
                      "sum over 300 exact modes", "%", 100, 2))
    return rows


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
    print(f"direct: amplitude {100 * s['amplitude_difference']:.4f} %, phase {s['phase_difference']:.2e} rad")
    for m in s["modal"]:
        print(f"modal {m['modes']}: L2 {100 * m['l2_difference']:.3f} %, static {100 * m['static_difference']:.3f} %")
    enforce(s)
