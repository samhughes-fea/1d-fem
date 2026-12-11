"""Rotating beams: centrifugal stiffening, spin softening and Coriolis terms, against exact results.

Run from the repository root::

    python examples/dynamics/09_rotating_beam/run.py

Each case is an ordinary 1d-fem eigen job with a ``[Rotation]`` block in
``simulation_settings.txt``; ``omega_sweep`` makes the job write a Campbell table
(``primary_results/rotation/campbell.csv``, rotating-frame frequencies at each speed).

1. **Flap and lag of a uniform cantilever rotating about its root** against Hodges and
   Rutkowski (1981). Flap: their tabulated first-mode frequencies. Lag: the exact relation
   ``omega_lag^2 = omega_flap^2 - Omega^2`` for the same bending stiffness.
2. **Whirl of a shaft spinning about its own axis.** In the rotating frame the Coriolis
   terms split each bending pair into ``omega_n - Omega`` and ``omega_n + Omega``.
3. **A composite box with bend-twist coupling rotating about its root.** A 30 m CFRP box
   whose caps couple flap bending and twist (the section of example 14), on Timoshenko
   elements with the thin-walled section from anisotropic-section-model. The reference is a
   Ritz solution of the same rotating beam (Legendre series on all six fields, written
   here) with the section's 6 x 6 stiffness, mass and Wagner coefficient. The same Ritz with
   the coupling term removed shows what the coupling does to the Campbell table.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and the
``summary.json`` next to this file and figures in ``figures/``.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402
from thin_walled_jobs import (CantileverSpec, Material, SectionSpec, build_analysis, results_dir,  # noqa: E402
                              write_job as write_thin_walled_job, write_supports)

L, E, RHO, A = 1.0, 1e9, 1000.0, 1e-3
N_EL = 40
ELEMENT = "LinearEulerBernoulliBeamElement3D"
# Hodges & Rutkowski (1981): first flap frequency of a uniform cantilever rotating about its
# root, nondimensionalised by sqrt(EI / (m L^4)), at nondimensional speeds Omega_bar
HODGES_FLAP = {0: 3.5160, 1: 3.6816, 2: 4.1373, 3: 4.7973, 4: 5.5850, 5: 6.4495, 6: 7.3604, 7: 8.2996,
               8: 9.2568, 9: 10.2257, 10: 11.2023, 11: 12.1843, 12: 13.1702}

# the composite box: example 14's section on a 30 m beam
CFRP = Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
BOX_B, BOX_H, BOX_L, BOX_N_EL, T_PLY, THETA = 0.6, 0.3, 30.0, 64, 0.5e-3, 20.0
BOX_SPEEDS = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0]   # Omega / omega_ref
BOX_MODES = 10
RITZ_TERMS = 16


def box_section() -> SectionSpec:
    """CFRP box 0.6 x 0.3 m: caps ``[45/-45/(+-20)_4/-45/45]`` that couple flap bending and twist."""
    def cap(sign):
        return [(1, a, T_PLY) for a in (45.0, -45.0, sign * THETA, sign * THETA, sign * THETA, sign * THETA,
                                        -45.0, 45.0)]
    return SectionSpec(
        points={1: (-BOX_B / 2, -BOX_H / 2), 2: (BOX_B / 2, -BOX_H / 2), 3: (BOX_B / 2, BOX_H / 2),
                4: (-BOX_B / 2, BOX_H / 2)},
        walls=[(1, 1, 2, 1), (2, 2, 3, 3), (3, 3, 4, 2), (4, 4, 1, 3)],
        materials={1: CFRP},
        laminates={1: cap(+1.0), 2: cap(-1.0), 3: [(1, a, T_PLY) for a in (45.0, -45.0, -45.0, 45.0)]}, n_sub=4)


def box_properties() -> dict:
    """The section terms the reference needs: 6 x 6 stiffness, mass and the Wagner coefficient of ``N``."""
    an = build_analysis(box_section())
    K = np.asarray(an.stiffness, dtype=float)
    mp = an.mass_properties
    H = np.asarray(an.geometric_terms, dtype=float)       # [N, S_y, S_z, W, V_y, V_z, Q_r] from the forces
    return {"K": K, "m": float(mp["m"]), "mu_zz": float(mp["I_yy"]), "mu_yy": float(mp["I_zz"]),
            "r_W2": float(H[3, 0]), "offsets": [float(mp["y_m"]), float(mp["z_m"]), float(mp["I_yz"])]}


def ritz(props: dict, Omega: float, coupled: bool = True, n: int = RITZ_TERMS):
    """Frequencies (rad/s) and modal kinetic-energy shares of the rotating box, by Ritz.

    Fields ``u, v, w, phi, theta_y, theta_z`` are each ``x P_k(2x/L - 1)``, ``k < n``
    (clamped root). Strains ``[u', theta_y', theta_z', v' - theta_z, w' - theta_y, phi']``
    against the section's 6 x 6 stiffness: each coupling in it pairs two strains only
    (extension with lag shear, flap bending with twist), so their signs do not change the
    frequencies. The rotor axis is ``z`` through the root, without Coriolis terms:

    - the centrifugal tension of the stretched bar, ``N = EA (cos kx / cos kL - 1)``,
      ``k^2 = m Omega^2 / EA``, acts on ``v'^2 + w'^2 + r_W^2 phi'^2``;
    - spin softening ``-Omega^2 (m u^2 + m v^2 + mu_zz theta_y^2)``;
    - the propeller moment ``Omega^2 (mu_yy - mu_zz) phi^2`` (softening and rotation load
      together; ``mu_yy = int rho y^2``, chord along ``y``).

    The mass centre is on the axis and ``I_yz = 0`` for this section.
    """
    import scipy.linalg as sl

    K = np.array(props["K"], dtype=float)
    if not coupled:
        K[1, 5] = K[5, 1] = 0.0
    m, mzz, myy, rW2, L = props["m"], props["mu_zz"], props["mu_yy"], props["r_W2"], BOX_L
    xg, wg = np.polynomial.legendre.leggauss(4 * n)
    x, wg = 0.5 * L * (xg + 1.0), 0.5 * L * wg
    leg = np.polynomial.legendre.Legendre
    P = np.array([leg.basis(k)(2 * x / L - 1) for k in range(n)])
    dP = np.array([leg.basis(k).deriv()(2 * x / L - 1) * 2 / L for k in range(n)])
    f, df = x * P, P + x * dP
    nd = 6 * n

    def F(i, g):
        A = np.zeros((nd, x.size))
        A[i * n:(i + 1) * n] = g
        return A

    def quad(A, B, c):
        return np.einsum("ag,bg,g->ab", A, B, c * wg)

    u, v, w, ph, ty, tz = range(6)
    E = np.stack([F(u, df), F(ty, df), F(tz, df), F(v, df) - F(tz, f), F(w, df) - F(ty, f), F(ph, df)])
    KK = np.einsum("iag,ij,jbg,g->ab", E, K, E, wg)
    if Omega > 0.0:
        EA = 1.0 / np.linalg.inv(np.array(props["K"]))[0, 0]          # axial stiffness, shears free
        k = np.sqrt(m * Omega ** 2 / EA)
        N = EA * (np.cos(k * x) / np.cos(k * L) - 1.0)
        KK += quad(F(v, df), F(v, df), N) + quad(F(w, df), F(w, df), N) + quad(F(ph, df), F(ph, df), rW2 * N)
        one = np.ones_like(x)
        KK -= Omega ** 2 * (quad(F(u, f), F(u, f), m * one) + quad(F(v, f), F(v, f), m * one)
                            + quad(F(ty, f), F(ty, f), mzz * one))
        KK += Omega ** 2 * (myy - mzz) * quad(F(ph, f), F(ph, f), one)
    one = np.ones_like(x)
    Ms = [quad(F(i, f), F(i, f), c * one) for i, c in ((u, m), (v, m), (w, m), (ph, myy + mzz), (ty, mzz), (tz, myy))]
    lam, vec = sl.eigh(KK, sum(Ms))
    lam, vec = lam[:BOX_MODES], vec[:, :BOX_MODES]
    # kinetic-energy share of each field family: extension, lag (v, theta_z), flap (w, theta_y), twist
    T = np.array([[vec[:, j] @ M @ vec[:, j] for M in Ms] for j in range(BOX_MODES)])
    share = np.column_stack([T[:, 0], T[:, 1] + T[:, 5], T[:, 2] + T[:, 4], T[:, 3]]) / T.sum(axis=1, keepdims=True)
    return np.sqrt(lam), share


FAMILIES = ("extension", "lag", "flap", "twist")


def composite(work: str) -> dict:
    """The coupled box rotating about its root: 1d-fem Campbell table against the Ritz reference."""
    from onedfem.workflow_orchestrator.run_job import process_job

    props = box_properties()
    K = props["K"]
    w_ref = 1.875104 ** 2 * np.sqrt(K[1, 1] / (props["m"] * BOX_L ** 4))   # uncoupled first flap, rad/s
    speeds = [r * w_ref for r in BOX_SPEEDS]
    spec = CantileverSpec(BOX_L, BOX_N_EL, "LinearTimoshenkoBeamElement3D", box_section(), [0.0] * 6)
    job = os.path.join(work, "jobs", "composite_box")
    write_thin_walled_job(job, spec)
    write_supports(job, spec)
    sweep = ", ".join(f"{o:.12g}" for o in speeds)
    with open(os.path.join(job, "simulation_settings.txt"), "w", encoding="utf-8") as f:
        f.write(f"[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = {BOX_MODES}\n\n[Rotation]\naxis = 0, 0, 1\n"
                f"origin = 0, 0, 0\ngyroscopic = false\nomega_sweep = {sweep}\n")
    res = results_dir(os.path.join(work, "results", "composite_box"))
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    if os.path.isfile(os.path.join(res, "logs", "traceback.log")):
        raise RuntimeError("the composite box job failed; see its logs/traceback.log")
    rows = np.loadtxt(os.path.join(res, "primary_results", "rotation", "campbell.csv"), delimiter=",", skiprows=1)
    fe = rows[:, 1:] * 2 * np.pi
    ref, unc, fam, ufam, fine = [], [], [], [], []
    for o in speeds:
        r, share = ritz(props, o)
        ref.append(r)
        fam.append([FAMILIES[int(np.argmax(sj))] for sj in share])
        r, share = ritz(props, o, coupled=False)
        unc.append(r)
        ufam.append([FAMILIES[int(np.argmax(sj))] for sj in share])
        fine.append(ritz(props, o, n=RITZ_TERMS + 4)[0])
    ref, unc, fine = np.array(ref), np.array(unc), np.array(fine)
    # the coupling's effect on each flap mode: the coupled reference against the uncoupled one, matched by
    # order within the flap family
    effect = []
    for i in range(len(speeds)):
        fl = [j for j in range(BOX_MODES) if fam[i][j] == "flap"]
        ufl = [j for j in range(BOX_MODES) if ufam[i][j] == "flap"]
        effect.append([float(ref[i, a] / unc[i, b] - 1.0) for a, b in zip(fl, ufl)])
    return {"omega_ref_rad_s": float(w_ref), "speed_over_ref": BOX_SPEEDS, "elements": BOX_N_EL,
            "stiffness": K.tolist(), "mass": {k: props[k] for k in ("m", "mu_yy", "mu_zz")},
            "wagner_r2": props["r_W2"],
            "coupling": float(K[1, 5] / np.sqrt(K[1, 1] * K[5, 5])),
            "fe_rad_s": fe.tolist(), "ritz_rad_s": ref.tolist(), "ritz_uncoupled_rad_s": unc.tolist(),
            "family": fam, "ritz_uncoupled_family": ufam, "difference": (fe / ref - 1.0).tolist(),
            "ritz_convergence": float(np.abs(fine / ref - 1.0).max()),
            "flap_coupling_effect": effect}


def write_job(job_dir: str, Iy: float, Iz: float, rotation: str, n: int = N_EL, num_modes: int = 4) -> str:
    """A cantilever along ``x`` clamped at ``x = 0``, with a ``[Rotation]`` block."""
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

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
      + "".join(f"{e} {A:g} 0 {Iy:g} {Iz:g} {Iy + Iz:g}\n" for e in range(n)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n")
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))))
    w("simulation_settings.txt", f"[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = {num_modes}\n\n"
      f"[Rotation]\n{rotation}")
    return job_dir


def run(job_dir: str, work: str) -> np.ndarray:
    """Run an eigen job; return its Campbell table (rows ``[omega, f_1, ...]``)."""
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    return np.loadtxt(os.path.join(res, "primary_results", "rotation", "campbell.csv"), delimiter=",", skiprows=1)


def hodges(work: str) -> dict:
    """Flap (rotor axis ``z``, flap is ``w``) and lag (``v``) against Hodges and Rutkowski.

    The reference is an inextensible beam. Here the centrifugal stretch adds
    ``Omega_bar^2 I / (A L^2)`` to the tension, so the section is slender
    (``I / (A L^2) = 1e-6``) to make that negligible.
    """
    Iy = 1e-9
    s = np.sqrt(E * Iy / (RHO * A * L ** 4))            # rad/s per unit nondimensional frequency
    speeds = sorted(HODGES_FLAP)
    sweep = ", ".join(f"{b * s:.12g}" for b in speeds)
    rot = f"axis = 0, 0, 1\norigin = 0, 0, 0\ngyroscopic = false\nomega_sweep = {sweep}\n"
    # flap: lag 10 times stiffer so the first mode is flap; lag: the same with y and z swapped
    flap = run(write_job(os.path.join(work, "jobs", "flap"), Iy, 100 * Iy, rot), work)
    lag = run(write_job(os.path.join(work, "jobs", "lag"), 100 * Iy, Iy, rot), work)
    f_flap = flap[:, 1] * 2 * np.pi / s
    f_lag = lag[:, 1] * 2 * np.pi / s
    ref_flap = np.array([HODGES_FLAP[b] for b in speeds])
    ref_lag = np.sqrt(ref_flap ** 2 - np.array(speeds, dtype=float) ** 2)
    return {"omega_bar": speeds, "flap": f_flap.tolist(), "lag": f_lag.tolist(), "hodges_flap": ref_flap.tolist(),
            "lag_exact": ref_lag.tolist(), "flap_difference": (f_flap / ref_flap - 1).tolist(),
            "lag_difference": (f_lag / ref_lag - 1).tolist()}


def whirl(work: str) -> dict:
    """A round shaft spinning about its own axis: forward and backward whirl."""
    I = 1e-8                                           # slender, little rotary inertia
    w1 = 1.875104 ** 2 * np.sqrt(E * I / (RHO * A * L ** 4))
    fracs = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
    sweep = ", ".join(f"{f * w1:.12g}" for f in fracs)
    rows = run(write_job(os.path.join(work, "jobs", "whirl"), I, I,
                         f"axis = 1, 0, 0\norigin = 0, 0, 0\ngyroscopic = true\nomega_sweep = {sweep}\n"), work)
    f = rows[:, 1:3] * 2 * np.pi / w1
    # at Omega = 0 the job solves the still beam: both bending planes at omega_1
    return {"omega_over_omega1": fracs, "backward": f[:, 0].tolist(), "forward": f[:, 1].tolist(),
            "backward_difference": (f[1:, 0] - (1 - np.array(fracs[1:]))).tolist(),
            "forward_difference": (f[1:, 1] - (1 + np.array(fracs[1:]))).tolist()}


def figures(summary: dict, out_dir: str) -> None:
    """Campbell diagrams: one marker per solved speed, references as hollow markers or exact
    lines, and the difference from the reference at every speed."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    h, wh = summary["hodges"], summary["whirl"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0), gridspec_kw={"width_ratios": [1.2, 1.2, 1]})
    ax = axes[0]
    b = np.array(h["omega_bar"], dtype=float)
    fs.reference(ax, b, h["hodges_flap"], label="flap, Hodges & Rutkowski (1981)", ms=7)
    fs.solves(ax, b, h["flap"], color=fs.colour("Timoshenko"), label="flap, 1d-fem")
    ax.plot(b, h["lag_exact"], "^", ls="none", mfc="white", mec=fs.INK, ms=7, mew=0.9, label="lag, √(flap² − Ω̄²)")
    fs.solves(ax, b, h["lag"], color=fs.colour("GBT"), label="lag, 1d-fem")
    ax.set(xlabel="rotation speed Ω̄ = Ω √(m L⁴ / EI)", ylabel="first frequency ω̄ (rotating frame)")
    fs.panel_title(ax, "Cantilever rotating about its root", f"{N_EL} Euler-Bernoulli elements, one eigen job per speed")
    ax.legend(loc="upper left")
    ax = axes[1]
    r = np.array(wh["omega_over_omega1"])
    rr = np.linspace(0, r.max(), 2)
    fs.analytic(ax, rr, 1 - rr, label="exact: ω₁ − Ω and ω₁ + Ω")
    fs.analytic(ax, rr, 1 + rr, label=None)
    fs.solves(ax, r, wh["backward"], color=fs.colour("GBT"), label="backward whirl, 1d-fem")
    fs.solves(ax, r, wh["forward"], color=fs.colour("Timoshenko"), label="forward whirl, 1d-fem")
    ax.set(xlabel="spin Ω / ω₁", ylabel="frequency / ω₁ (rotating frame)")
    fs.panel_title(ax, "Shaft spinning about its own axis", "Coriolis (gyroscopic) terms")
    ax.legend(loc="upper left")
    ax = axes[2]
    bd = b[-len(h["flap_difference"]):]
    fs.solves(ax, bd / b.max(), 100 * np.array(h["flap_difference"]), color=fs.colour("Timoshenko"),
              label="flap, against Hodges")
    fs.solves(ax, bd / b.max(), 100 * np.array(h["lag_difference"]), color=fs.colour("GBT"), label="lag, against exact")
    rd = r[-len(wh["backward_difference"]):]
    fs.solves(ax, rd / r.max(), 100 * np.array(wh["backward_difference"]), color=fs.colour("Benscoter"), marker="s",
              label="whirl, backward (of ω₁)")
    fs.solves(ax, rd / r.max(), 100 * np.array(wh["forward_difference"]), color=fs.colour("2D sections"), marker="s",
              label="whirl, forward (of ω₁)")
    ax.axhline(0, color=fs.MUTED, lw=0.6)
    ax.set(xlabel="speed / largest speed solved", ylabel="difference (%)")
    fs.panel_title(ax, "Difference from the reference", "flap within 0.005 %, lag within 0.03 %, whirl within 0.006 % of ω₁")
    ax.legend(loc="lower left")
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "campbell.png"))


def composite_figure(c: dict, out_dir: str) -> None:
    """Campbell table of the coupled box: 1d-fem solves as filled markers by mode family, the Ritz
    reference as hollow diamonds, the uncoupled Ritz flap modes as hollow squares, per-rev lines exact."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    r = np.array(c["speed_over_ref"])
    hz = 1.0 / (2 * np.pi)
    fe, ref, unc = (np.array(c[k]) * hz for k in ("fe_rad_s", "ritz_rad_s", "ritz_uncoupled_rad_s"))
    fam = np.array(c["family"])
    colours = {"flap": fs.colour("Timoshenko"), "lag": fs.colour("GBT"), "twist": fs.colour("Benscoter"),
               "extension": fs.colour("2D sections")}
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), gridspec_kw={"width_ratios": [1.25, 1, 1]})
    ax = axes[0]
    speed_hz = r * c["omega_ref_rad_s"] * hz
    for k in (1, 2, 3):
        fs.analytic(ax, [0, speed_hz[-1]], [0, k * speed_hz[-1]], label="1P, 2P, 3P" if k == 1 else None,
                    color=fs.MUTED, lw=0.7)
    fs.reference(ax, speed_hz, ref[:, 0], label="Ritz reference", ms=9)
    for j in range(1, 4):
        fs.reference(ax, speed_hz, ref[:, j], label=None, ms=9)
    shown = set()
    for j in range(4):
        for family in colours:
            sel = fam[:, j] == family
            if sel.any():
                fs.solves(ax, speed_hz[sel], fe[sel, j], color=colours[family], zorder=4,
                          label=f"{family}, 1d-fem" if family not in shown else None)
                shown.add(family)
    ufam = np.array(c["ritz_uncoupled_family"])
    first_flap = [unc[i, list(ufam[i]).index("flap")] for i in range(len(r))]
    ax.plot(speed_hz, first_flap, "s", ls="none", mfc="white", mec=fs.MUTED, ms=5, mew=0.9,
            label="first flap without the coupling (Ritz)")
    ax.set(xlabel="rotor speed Ω (Hz)", ylabel="frequency (Hz, rotating frame)", ylim=(0, 1.08 * fe[:, 3].max()))
    fs.panel_title(ax, "Campbell table, modes 1 to 4",
                   f"30 m CFRP box, flap-twist coupling {c['coupling']:.2f}, {c['elements']} Timoshenko elements")
    ax.legend(loc="upper left", fontsize=7)
    ax = axes[1]
    eff = c["flap_coupling_effect"]
    for j in range(min(len(e) for e in eff)):
        fs.solves(ax, r, [100 * e[j] for e in eff], color=fs.colour("", j), label=f"flap mode {j + 1}")
    ax.axhline(0, color=fs.MUTED, lw=0.6)
    ax.set(xlabel="Ω / ω_ref (ω_ref: first flap, uncoupled, at rest)", ylabel="coupled / uncoupled − 1 (%)")
    fs.panel_title(ax, "What the coupling does to each flap mode", "Ritz with and without the coupling term")
    ax.legend(loc="upper left", fontsize=7)
    ax = axes[2]
    d = 100 * np.array(c["difference"])
    shown = set()
    for j in range(d.shape[1]):
        for family in colours:
            sel = fam[:, j] == family
            if sel.any():
                fs.solves(ax, r[sel], d[sel, j], color=colours[family], ms=4,
                          label=f"{family} modes" if family not in shown else None)
                shown.add(family)
    ax.axhline(0, color=fs.MUTED, lw=0.6)
    ax.set(xlabel="Ω / ω_ref", ylabel="1d-fem / Ritz − 1 (%)")
    fs.panel_title(ax, "Difference from the Ritz reference",
                   f"modes 1 to 4 within {np.abs(d[:, :4]).max():.2f} %, all ten within {np.abs(d).max():.2f} %")
    ax.legend(loc="center right", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "campbell_composite.png"))


def checks(summary: dict) -> list:
    """The example's checks against its references (V19)."""
    h, w = summary["hodges"], summary["whirl"]
    whirl = max(abs(v) for v in w["backward_difference"] + w["forward_difference"])
    return [
        Check("Flap frequency, Ω̄ = 0 to 12, largest difference", max(abs(v) for v in h["flap_difference"]), None,
              2e-4, "Hodges and Rutkowski (1981)", "%", 100, 2),
        Check("Lag frequency, largest difference", max(abs(v) for v in h["lag_difference"]), None, 3e-4,
              "ω_lag² = ω_flap² − Ω², exact", "%", 100, 2),
        Check("Whirl of a spinning shaft, largest difference / ω₁", whirl, None, 5e-4, "ω₁ ∓ Ω, exact", "%", 100, 2),
    ] + composite_checks(summary["composite"])


def composite_checks(c: dict) -> list:
    d = np.abs(np.array(c["difference"]))
    ritz = "Ritz, Legendre series on six fields, with the section's 6 × 6 stiffness, mass and Wagner term"
    return [
        Check("Coupled box, modes 1 to 4, Ω / ω_ref = 0 to 3, largest difference", float(d[:, :4].max()), None, 1e-3,
              ritz, "%", 100, 2),
        Check("Coupled box, all ten modes (to the first twist mode), largest difference", float(d.max()), None, 1e-2,
              ritz, "%", 100, 2),
        Check("Ritz reference converged: 20 against 16 terms per field, largest change", c["ritz_convergence"], None,
              1e-6, "the reference itself", "%", 100, 2),
    ]


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    logging.disable(logging.WARNING)
    try:
        summary = {"hodges": hodges(work_dir), "whirl": whirl(work_dir), "composite": composite(work_dir)}
    finally:
        logging.disable(logging.NOTSET)
    record(summary, checks(summary))
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    if plot:
        figures(summary, out_dir)
        composite_figure(summary["composite"], out_dir)
    return summary


if __name__ == "__main__":
    s = main()
    print("flap", np.round(np.array(s["hodges"]["flap_difference"]) * 100, 3))
    print("lag", np.round(np.array(s["hodges"]["lag_difference"]) * 100, 3))
    print("whirl", np.round(s["whirl"]["backward_difference"], 5), np.round(s["whirl"]["forward_difference"], 5))
    enforce(s)
