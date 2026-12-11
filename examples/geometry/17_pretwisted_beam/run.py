"""A pretwisted beam: the twisted strip of MacNeal and Harder, statics and vibration.

Run from the repository root::

    python examples/geometry/17_pretwisted_beam/run.py

The strip (MacNeal and Harder 1985) is 12 long, 1.1 wide and 0.32 thick, E = 29e6,
nu = 0.22, clamped at one end and twisted through 90 degrees along its length. Each
element carries the twist rate ``k_x0 = (pi/2) / L`` in ``precurvature.txt`` and its section
angle at mid-length in the ``[twist]`` column of ``element.txt``
(``docs/r/R6_element_frames.md``).

1. **Tip loads.** A unit force at the tip along the root's width (``Y``) and along its
   thickness (``Z``). The bending flexibility turns with the section, so the exact
   beam-theory deflection is the unit-load integral

       delta = int_0^L (L - x)^2  e^T S(x)^-1 e  dx  (+ L / (kappa G A) for Timoshenko)

   with ``S(x)`` the section's bending stiffness turned through ``theta(x)``. MacNeal and
   Harder's published values are shown as well.
2. **Natural frequencies against the total twist** (0 to 90 degrees). Axial and torsion
   DOFs are held, so the modes are the coupled bending modes. The reference is a
   Rayleigh-Ritz solution of the same twisted Euler-Bernoulli beam (with rotary inertia),
   on 24 Legendre polynomials per direction, converged to round-off.
3. **Untwisting under tension.** A tip tension makes the strip untwist through the
   extension-twist coupling the twist rate puts in the section (Rosen 1980,
   ``SectionAnalysis.with_pretwist``).

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import csv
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

L, B, T = 12.0, 1.1, 0.32
E, NU, RHO = 29.0e6, 0.22, 7.3e-4             # lbf, inch, s (rho in lbf s^2 / in^4)
G = E / (2 * (1 + NU))
A = B * T
I_Y, I_Z = B * T ** 3 / 12, T * B ** 3 / 12   # about the width (flap) and about the thickness (in-plane)
J_T = B * T ** 3 / 3 * (1 - 0.63 * T / B)
KAPPA = 5 / 6
TWIST = 90.0                                   # degrees over the length
EB, TS = "LinearEulerBernoulliBeamElement3D", "LinearTimoshenkoBeamElement3D"
N_EL = 24
MESHES = (2, 4, 8, 16, 32)
ANGLES = (0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0)
N_MODES = 5
TENSION = 1.0e4
# MacNeal and Harder (1985): "out-of-plane" and "in-plane" load, named for the tip section, whose width lies along Z
MACNEAL_HARDER = {"Y": 1.754e-3, "Z": 5.424e-3}


def rate(twist_deg: float) -> float:
    return np.deg2rad(twist_deg) / L


def stiffness(theta: float) -> np.ndarray:
    """Bending stiffness of the section turned by ``theta``, acting on ``(v'', w'')``."""
    c, s = np.cos(theta), np.sin(theta)
    Q = np.array([[c, -s], [s, c]])            # columns: the section's y (width) and z (thickness)
    return Q @ np.diag([E * I_Z, E * I_Y]) @ Q.T


def unit_load_deflection(direction: str, twist_deg: float = TWIST, shear: bool = False) -> float:
    """Tip deflection along a unit tip force (``direction`` ``"Y"`` or ``"Z"``), exact beam theory."""
    e = np.array([1.0, 0.0]) if direction == "Y" else np.array([0.0, 1.0])
    x, w = np.polynomial.legendre.leggauss(200)
    x = 0.5 * L * (x + 1)
    k = rate(twist_deg)
    d = 0.5 * L * sum(wi * (L - xi) ** 2 * e @ np.linalg.solve(stiffness(k * xi), e) for xi, wi in zip(x, w))
    return float(d + (L / (KAPPA * G * A) if shear else 0.0))


def ritz_frequencies(twist_deg: float, n: int = N_MODES, terms: int = 24) -> np.ndarray:
    """Bending frequencies (Hz) of the twisted cantilever by Rayleigh-Ritz on
    ``xi^2 P_m(2 xi - 1)`` in both directions, with rotary inertia."""
    from numpy.polynomial import Legendre
    from scipy.linalg import eigh

    xg, wg = np.polynomial.legendre.leggauss(120)
    xg, wg = 0.5 * (xg + 1), 0.5 * wg
    # xi^2 p(xi) and its derivatives, with p evaluated as a Legendre series (well conditioned)
    P = [Legendre.basis(m, domain=[0, 1]) for m in range(terms)]
    p0 = np.array([p(xg) for p in P])
    p1 = np.array([p.deriv(1)(xg) for p in P])
    p2 = np.array([p.deriv(2)(xg) for p in P])
    phi = xg ** 2 * p0
    d1 = (2 * xg * p0 + xg ** 2 * p1) / L
    d2 = (2 * p0 + 4 * xg * p1 + xg ** 2 * p2) / L ** 2
    k = rate(twist_deg)
    K = np.zeros((2 * terms, 2 * terms))
    M = np.zeros_like(K)
    for q, (xi, wi) in enumerate(zip(xg, wg)):
        S = stiffness(k * xi * L)
        Jr = S * RHO / E                       # rotary inertia turns with the section like EI
        for a in range(2):
            for b in range(2):
                blk = (slice(a * terms, (a + 1) * terms), slice(b * terms, (b + 1) * terms))
                K[blk] += wi * L * S[a, b] * np.outer(d2[:, q], d2[:, q])
                M[blk] += wi * L * (Jr[a, b] * np.outer(d1[:, q], d1[:, q])
                                    + (RHO * A if a == b else 0.0) * np.outer(phi[:, q], phi[:, q]))
    lam = eigh(K, M, eigvals_only=True, subset_by_index=[0, n - 1])
    return np.sqrt(lam) / (2 * np.pi)


def rosen_untwist(N: float = TENSION, twist_deg: float = TWIST) -> tuple:
    """Axial strain and change of twist rate of the strip under tension ``N`` (Rosen 1980):
    ``[EA, E k I_p; E k I_p, GJ + E k^2 I_rr] [eps, phi'] = [N, 0]``, with the rectangle's
    ``I_p = int r^2 dA`` and ``I_rr = int r^4 dA``."""
    k = rate(twist_deg)
    I_p = I_Y + I_Z
    I_rr = (B ** 5 * T / 80 + B ** 3 * T ** 3 / 72 + B * T ** 5 / 80)
    K = np.array([[E * A, E * k * I_p], [E * k * I_p, G * J_T + E * k * k * I_rr]])
    eps, dphi = np.linalg.solve(K, [N, 0.0])
    return float(eps), float(dphi)


# --------------------------------------------------------------------------- jobs
def write_job(job_dir: str, n: int, element: str, twist_deg: float, settings: str, load: tuple = (0, 0, 0),
              bending_only: bool = False) -> str:
    """Strip of ``n`` elements along ``x``; ``load`` is the tip force ``(F_x, F_y, F_z)``;
    ``bending_only`` holds the axial and twist DOFs at every node."""
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    k = rate(twist_deg)
    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {i * L / n:.15g} 0 0\n" for i in range(n + 1)))
    # the section angle at each element's middle, in degrees
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order] [twist]\n"
      + "".join(f"{e} {e} {e + 1} {element} 3 3 3 2 2 3 2 {np.rad2deg(k * (e + 0.5) * L / n):.15g}\n"
                for e in range(n)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {G:.15g} {NU:g} {RHO:g}\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} {A:.15g} {I_Y + I_Z:.15g} {I_Y:.15g} {I_Z:.15g} {J_T:.15g} {KAPPA:.15g} 0\n" for e in range(n)))
    w("precurvature.txt", "[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n"
      + "".join(f"{e} {k:.15g} 0 0\n" for e in range(n)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      + (f"{L:g} 0 0 {load[0]:g} {load[1]:g} {load[2]:g} 0 0 0\n" if any(load) else ""))
    rows = [(0, d) for d in ("UX", "UY", "UZ", "RX", "RY", "RZ")]
    if bending_only:
        rows += [(i, d) for i in range(1, n + 1) for d in ("UX", "RX")]
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{j} {i} {d} 0.0 displacement\n" for j, (i, d) in enumerate(rows)))
    w("simulation_settings.txt", settings)
    return job_dir


STATIC = "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n"
EIGEN = f"[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = {N_MODES}\n"


def run(job_dir: str, work: str) -> str:
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    return res


def displacements(res: str) -> np.ndarray:
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(-1, 6)


def frequencies(res: str) -> np.ndarray:
    name = os.path.basename(res)
    return np.loadtxt(os.path.join(res, "primary_results", "modal_results", f"{name}_frequencies.txt"))


def study(work: str) -> dict:
    jobs = os.path.join(work, "jobs")
    statics = {}
    for d, load in (("Y", (0, 1, 0)), ("Z", (0, 0, 1))):
        comp = 1 if d == "Y" else 2
        entry = {"exact_eb": unit_load_deflection(d), "exact_timoshenko": unit_load_deflection(d, shear=True),
                 "macneal_harder": MACNEAL_HARDER[d]}
        for label, el in (("eb", EB), ("timoshenko", TS)):
            U = displacements(run(write_job(os.path.join(jobs, f"static_{label}_{d}"), N_EL, el, TWIST, STATIC, load),
                                  work))
            entry[label] = {"tip": float(U[-1, comp]), "U": U.tolist()}
        entry["convergence"] = []
        for n in MESHES:
            U = displacements(run(write_job(os.path.join(jobs, f"mesh{n}_{d}"), n, EB, TWIST, STATIC, load), work))
            entry["convergence"].append({"n_el": n, "tip": float(U[-1, comp])})
        statics[d] = entry
    modal = []
    for ang in ANGLES:
        f = frequencies(run(write_job(os.path.join(jobs, f"eigen_{ang:g}"), N_EL, EB, ang, EIGEN, bending_only=True),
                            work))
        modal.append({"twist_deg": ang, "fe_hz": np.sort(f)[:N_MODES].tolist(),
                      "ritz_hz": ritz_frequencies(ang).tolist()})
    U = displacements(run(write_job(os.path.join(jobs, "tension"), N_EL, EB, TWIST, STATIC, (TENSION, 0, 0)), work))
    eps, dphi = rosen_untwist()
    tension = {"N": TENSION, "tip_rx": float(U[-1, 3]), "tip_ux": float(U[-1, 0]),
               "rosen_rx": dphi * L, "rosen_ux": eps * L}
    return {"n_el": N_EL, "statics": statics, "modal": modal, "tension": tension}


def deflection_line(load: str, comp: str, x: np.ndarray) -> np.ndarray:
    """Exact Euler-Bernoulli deflection ``comp`` along the span under a unit tip force
    ``load``: ``int_0^x (x - s)(L - s) e_comp^T S(s)^-1 e_load ds``."""
    e = {"Y": np.array([1.0, 0.0]), "Z": np.array([0.0, 1.0])}
    g, wg = np.polynomial.legendre.leggauss(60)
    out = []
    for xi in x:
        s = 0.5 * xi * (g + 1)
        out.append(0.5 * xi * sum(w * (xi - si) * (L - si) * e[comp] @ np.linalg.solve(stiffness(rate(TWIST) * si),
                                                                                     e[load]) for si, w in zip(s, wg)))
    return np.array(out)


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Deflections are the elements' shape functions; frequencies and meshes are markers;
    the exact beam-theory lines and the Ritz frequencies are references."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs
    from onedfem.post_processing.graphical_visualisers.beam_field_sampling import beam_curve

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    xn = np.linspace(0.0, L, s["n_el"] + 1)
    xr = np.linspace(0.0, L, 121)
    for j, (load, comp, k) in enumerate((("Z", "Z", 2), ("Z", "Y", 1), ("Y", "Y", 1), ("Y", "Z", 2))):
        U = np.array(s["statics"][load]["eb"]["U"])
        c = fs.colour("", j)
        xs, vs = beam_curve(xn, U, k, EB)
        if (load, comp) == ("Z", "Y"):         # equal to w under F_y (reciprocity): drawn dashed on top
            ax.plot(xs, 1e3 * vs, color=c, lw=1.4, ls="--", zorder=5, label="v under F_z, 1d-fem (= w under F_y)")
            continue
        ax.plot(xs, 1e3 * vs, color=c, lw=1.4, label=f"{'vw'[k - 1]} under F_{load.lower()}, 1d-fem")
        ax.plot(xn, 1e3 * U[:, k], "^", ls="none", color=c, ms=3.5)
        ax.plot(xr, 1e3 * deflection_line(load, comp, xr), color=fs.INK, ls=":", lw=1.0,
                label="exact beam theory (analytic)" if j == 0 else None)
    ax.set(xlabel="x", ylabel="deflection (10⁻³) per unit tip force")
    fs.panel_title(ax, "Deflection along the span", f"{s['n_el']} Euler-Bernoulli elements, 90° of pretwist")
    ax.legend(loc="upper left", fontsize=7)

    ax = axes[1]
    ang = np.array([m["twist_deg"] for m in s["modal"]])
    fe = np.array([m["fe_hz"] for m in s["modal"]])
    rz = np.array([m["ritz_hz"] for m in s["modal"]])
    for k in range(fe.shape[1]):
        c = fs.colour("", k)
        fs.solves(ax, ang, fe[:, k], color=c, label=f"mode {k + 1}, 1d-fem")
        ax.plot(ang, rz[:, k], "o", mfc="none", mec=fs.INK, ms=9, mew=0.7,
                label="Rayleigh-Ritz, 24 + 24 terms" if k == 0 else None)
    ax.set(xlabel="total pretwist (degrees)", ylabel="frequency (Hz)", yscale="log", xticks=ang)
    fs.panel_title(ax, "Bending frequencies against pretwist", "flap and in-plane modes couple as the section turns")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.08), ncol=3, fontsize=6.5)

    ax = axes[2]
    for j, load in enumerate(("Y", "Z")):
        st = s["statics"][load]
        n = np.array([c["n_el"] for c in st["convergence"]], dtype=float)
        err = [abs(c["tip"] / st["exact_eb"] - 1) for c in st["convergence"]]
        fs.solves(ax, n, err, color=fs.colour("", j), label=f"tip deflection under F_{load.lower()}")
    ax.set(xscale="log", yscale="log", xticks=n, xlabel="elements", ylabel="|relative error| against exact")
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Mesh refinement", "Euler-Bernoulli, one static job per mesh")
    ax.legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "pretwisted_beam.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    exact = "unit-load integral of the twisted section (this example)"
    out = []
    for d in ("Y", "Z"):
        st = s["statics"][d]
        out.append(Check(f"Tip deflection under F_{d.lower()}, Euler-Bernoulli", st["eb"]["tip"], st["exact_eb"], 1e-4,
                         exact, "in", 1, 6))
        out.append(Check(f"Tip deflection under F_{d.lower()}, Timoshenko", st["timoshenko"]["tip"],
                         st["exact_timoshenko"], 1e-4, exact + ", with shear", "in", 1, 6))
        out.append(Check(f"Tip deflection under F_{d.lower()}, Timoshenko, published", st["timoshenko"]["tip"],
                         st["macneal_harder"], 5e-3, "MacNeal and Harder (1985), twisted beam", "in", 1, 6))
    worst = max(abs(f / r - 1) for m in s["modal"] for f, r in zip(m["fe_hz"], m["ritz_hz"]))
    out.append(Check(f"Bending frequencies, {len(s['modal'])} pretwists × {N_MODES} modes, worst |relative error|",
                     worst, None, 1e-4, "Rayleigh-Ritz of the twisted beam (this example)", "%", 100, 3))
    t = s["tension"]
    out.append(Check("Tip untwist under tension", t["tip_rx"], t["rosen_rx"], 1e-6,
                     "Rosen (1980), extension-twist coupling of a pretwisted strip", "rad", 1, 6))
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
    for d, st in s["statics"].items():
        print(f"F_{d.lower()}: EB {st['eb']['tip']:.6e} (exact {st['exact_eb']:.6e}), Timoshenko "
              f"{st['timoshenko']['tip']:.6e} (exact {st['exact_timoshenko']:.6e}, MacNeal-Harder {st['macneal_harder']:.3e})")
    for m in s["modal"]:
        print(f"{m['twist_deg']:4.0f} deg: 1d-fem {np.round(m['fe_hz'], 2)}  Ritz {np.round(m['ritz_hz'], 2)}")
    print(f"tension: tip rotation {s['tension']['tip_rx']:.6e} (Rosen {s['tension']['rosen_rx']:.6e})")
    enforce(s)
