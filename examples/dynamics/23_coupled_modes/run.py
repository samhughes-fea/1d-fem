"""Coupled bending-torsion vibration of a wing whose mass axis is off its elastic axis.

Run from the repository root::

    python examples/dynamics/23_coupled_modes/run.py

A uniform cantilever wing, with the data of Banerjee (1989), has its mass centre 0.18 m
behind the shear centre, so flap bending and torsion vibrate together. In 1d-fem the beam
nodes sit on the mass centre and ``section.txt`` puts the shear centre at ``y_sc``: the
Timoshenko element couples shear and twist through it (``docs/u/U5_beam_warping_input.md``),
which, with a stiff shear term, is the Euler-Bernoulli beam bending about the shear centre.

The reference is exact: the two coupled equations of motion, a sixth-order system with
constant coefficients, solved with the matrix exponential (Banerjee's dynamic stiffness
method gives the same roots). Six frequencies and the first three mode shapes are compared,
with the uncoupled wing (mass centre on the shear centre) and a mesh refinement study.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import sys
from typing import Dict, List

import numpy as np
from scipy.linalg import expm, null_space
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402

# Banerjee (1989), Int. J. Numer. Meth. Eng. 28: the uniform cantilever wing of its example
WING = {"L": 6.0, "EI": 9.75e6, "GJ": 9.88e5, "m": 35.75, "I_alpha": 8.64, "x_alpha": 0.18}
N_EL = 80
MESHES = (5, 10, 20, 40, 80)
N_MODES = 6
ELEMENT = "LinearTimoshenkoBeamElement3D"
# Material and section values that give the wing's stiffness and mass. E A is large so that
# the bending rotary inertia rho I_y = m EI / (E A) is negligible (Banerjee leaves it out);
# kappa G A L^2 / EI = 1e5, so shear flexibility changes the frequencies by less than 1e-4.
E_MOD, AREA, SHEAR_RATIO, LAG_RATIO = 7e12, 1.0, 1e5, 1e4


# --------------------------------------------------------------------------- the exact reference
def _system(w: float, wing: Dict[str, float]) -> np.ndarray:
    """``y' = A y`` with ``y = (h, h', h'', h''', psi, psi')``, ``h`` the shear-centre deflection.

    ``EI h'''' = m w^2 (h + x_a psi)`` and ``GJ psi'' = -w^2 (I_a psi + m x_a h)``,
    ``I_a`` the mass moment of inertia about the shear centre.
    """
    EI, GJ, m, Ia, xa = (wing[k] for k in ("EI", "GJ", "m", "I_alpha", "x_alpha"))
    A = np.zeros((6, 6))
    A[0, 1] = A[1, 2] = A[2, 3] = A[4, 5] = 1.0
    A[3, 0], A[3, 4] = m * w * w / EI, m * xa * w * w / EI
    A[5, 4], A[5, 0] = -Ia * w * w / GJ, -m * xa * w * w / GJ
    return A


def _tip_matrix(w: float, wing: Dict[str, float]) -> np.ndarray:
    """Clamped root (``h = h' = psi = 0``); the free tip's ``h''``, ``h'''`` and ``psi'`` from the
    root's three free values."""
    T = expm(_system(w, wing) * wing["L"])
    return T[np.ix_([2, 3, 5], [2, 3, 5])]


def exact_frequencies(wing: Dict[str, float], n: int = N_MODES) -> List[float]:
    """The first ``n`` roots (rad/s) of ``det(tip matrix) = 0``, bracketed on a fine scan."""
    det = lambda w: np.linalg.det(_tip_matrix(w, wing))  # noqa: E731
    roots, w0, d0 = [], 1.0, det(1.0)
    while len(roots) < n:
        w1 = w0 + 0.5
        d1 = det(w1)
        if np.sign(d1) != np.sign(d0):
            roots.append(brentq(det, w0, w1, xtol=1e-12))
        w0, d0 = w1, d1
    return roots


def exact_mode(w: float, wing: Dict[str, float], x: np.ndarray) -> np.ndarray:
    """``(h, psi)`` at ``x`` for the mode at ``w``: root values from the tip matrix's null vector."""
    c = null_space(_tip_matrix(w, wing), rcond=1e-9)[:, 0]
    y0 = np.zeros(6)
    y0[[2, 3, 5]] = c
    A = _system(w, wing)
    Y = np.array([expm(A * xi) @ y0 for xi in x])
    return Y[:, [0, 4]]


# --------------------------------------------------------------------------- the 1d-fem model
def write_job(job_dir: str, wing: Dict[str, float], n: int) -> str:
    """The wing along ``x``, clamped at ``x = 0``; nodes on the mass centre, shear centre at
    ``y_sc = -x_alpha``, so the mass centre is ``x_alpha`` from the shear centre towards ``+y``."""
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)
    L, EI, GJ, m, Ia, xa = (wing[k] for k in ("L", "EI", "GJ", "m", "I_alpha", "x_alpha"))
    G = E_MOD / 2.6
    rho = m / AREA
    Iy = EI / E_MOD                                  # flap: w, bending about y
    Iz = LAG_RATIO * Iy                              # lag far stiffer, out of the way
    J = GJ / G
    Ip = (Ia - m * xa ** 2) / rho                    # polar moment about the mass centre
    kappa = SHEAR_RATIO * EI / L ** 2 / (G * AREA)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {i * L / n:.12g} 0 0\n" for i in range(n + 1)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {ELEMENT} 2 2 2 2 2 2 2\n" for e in range(n)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E_MOD:g} {G:.12g} 0.3 {rho:.12g}\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha] [y_sc] [z_sc]\n"
      + "".join(f"{e} {AREA:g} {Ip:.12g} {Iy:.12g} {Iz:.12g} {J:.12g} {kappa:.12g} 0 {-xa:.12g} 0\n"
                for e in range(n)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n")
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))))
    w("simulation_settings.txt", f"[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = {N_MODES + 2}\n")
    return job_dir


def run(job_dir: str, work: str):
    """Run an eigen job; return the frequencies (rad/s) and mode shapes ``(n_nodes, 6, n_modes)``."""
    from onedfem.workflow_orchestrator.run_job import process_job

    name = os.path.basename(job_dir)
    res = os.path.join(work, "results", name)
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    out = os.path.join(res, "primary_results", "modal_results")
    f = np.loadtxt(os.path.join(out, f"{name}_frequencies.txt")) * 2 * np.pi
    modes = np.loadtxt(os.path.join(out, f"{name}_mode_shapes.txt"))
    return f, modes.reshape(-1, 6, modes.shape[1])


def flap_torsion(f: np.ndarray, modes: np.ndarray, n: int = N_MODES):
    """The first ``n`` modes with flap or twist in them (the stiff lag modes are dropped)."""
    keep = [k for k in range(f.size) if np.abs(modes[:, [2, 3], k]).max() > np.abs(modes[:, 1, k]).max()]
    return f[keep[:n]], modes[:, :, keep[:n]]


def mac(a: np.ndarray, b: np.ndarray) -> float:
    return float((a @ b) ** 2 / ((a @ a) * (b @ b)))


def study(work: str) -> dict:
    wing = dict(WING)
    ref = np.array(exact_frequencies(wing))
    ref_uncoupled = np.array(exact_frequencies({**wing, "I_alpha": wing["I_alpha"] - wing["m"] * wing["x_alpha"] ** 2,
                                                "x_alpha": 0.0}))
    f, modes = flap_torsion(*run(write_job(os.path.join(work, "jobs", f"wing_{N_EL}"), wing, N_EL), work))
    x = np.linspace(0.0, wing["L"], N_EL + 1)
    shapes, macs = [], []
    for k in range(3):
        w_c, psi = modes[:, 2, k], modes[:, 3, k]
        h = w_c - wing["x_alpha"] * psi              # deflection of the shear centre (at y = -x_alpha)
        ex = exact_mode(ref[k], wing, x)
        b = wing["L"]                                 # twist weighted by a length so both count
        fe_vec, ex_vec = np.concatenate([h, b * psi]), np.concatenate([ex[:, 0], b * ex[:, 1]])
        s = (fe_vec @ ex_vec) / (fe_vec @ fe_vec)
        macs.append(mac(fe_vec, ex_vec))
        shapes.append({"U": (modes[:, :6, k] * s).tolist(), "h": (h * s).tolist(), "psi": (psi * s).tolist()})
    convergence = []
    for n in MESHES:
        fn = f if n == N_EL else flap_torsion(*run(write_job(os.path.join(work, "jobs", f"wing_{n}"), wing, n), work))[0]
        convergence.append({"n_el": n, "difference": (fn / ref - 1).tolist()})
    fu, _ = flap_torsion(*run(write_job(os.path.join(work, "jobs", "uncoupled"), {**wing, "x_alpha": 0.0,
                                         "I_alpha": wing["I_alpha"] - wing["m"] * wing["x_alpha"] ** 2}, N_EL), work))
    return {"wing": wing, "n_el": N_EL, "exact": ref.tolist(), "onedfem": f.tolist(),
            "difference": (f / ref - 1).tolist(), "exact_uncoupled": ref_uncoupled.tolist(),
            "onedfem_uncoupled": fu.tolist(), "mac": macs, "shapes": shapes, "convergence": convergence}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Frequencies (markers), mode shapes (each element's shape-function field, nodal values
    as markers, the exact solution as an analytic line) and the mesh study (markers)."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs
    from onedfem.post_processing.graphical_visualisers.beam_field_sampling import beam_curve

    fs.use()
    import matplotlib.pyplot as plt

    wing = s["wing"]
    k = np.arange(1, N_MODES + 1)
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.1))
    ax = axes[0]
    fs.reference(ax, k, s["exact"], label="coupled, exact", ms=8)
    fs.solves(ax, k, s["onedfem"], color=fs.colour("Timoshenko"), label=f"coupled, 1d-fem ({s['n_el']} elements)")
    ax.plot(k, s["exact_uncoupled"], "s", ls="none", mfc="white", mec=fs.INK, ms=8, mew=0.9,
            label="uncoupled (x_α = 0), exact")
    fs.solves(ax, k, s["onedfem_uncoupled"], color=fs.colour("GBT"), marker="s", label="uncoupled, 1d-fem")
    ax.set(xlabel="mode", ylabel="ω (rad/s)", xticks=k)
    fs.panel_title(ax, "Natural frequencies", f"mass centre {wing['x_alpha']} m behind the shear centre")
    ax.legend(loc="upper left")

    x = np.linspace(0.0, wing["L"], s["n_el"] + 1)
    xa = np.linspace(0.0, wing["L"], 121)
    for j, sh in enumerate(s["shapes"]):
        c = fs.colour("", j)
        U = np.array(sh["U"])
        # shear-centre deflection h = w - x_alpha psi, each part on the element's own interpolation
        xs, wv = beam_curve(x, U, 2, ELEMENT)
        _, pv = beam_curve(x, U, 3, ELEMENT)
        ex = exact_mode(s["exact"][j], wing, xa)
        for ax, fe, nod, ref in ((axes[1], wv - wing["x_alpha"] * pv, sh["h"], ex[:, 0]),
                                 (axes[2], pv, sh["psi"], ex[:, 1])):
            fs.field(ax, xs, fe, color=c, label=f"mode {j + 1}, {s['onedfem'][j]:.1f} rad/s")
            fs.nodal(ax, x[::8], np.array(nod)[::8], color=c)
            fs.analytic(ax, xa, ref, label="exact" if j == 0 else None, lw=0.6)
    axes[1].set(xlabel="x (m)", ylabel="flap deflection of the shear centre h")
    fs.panel_title(axes[1], "First three modes: flap", "scaled to the exact modes; MAC "
                   + ", ".join(f"{1 - m:.0e} from 1" for m in s["mac"]))
    axes[1].legend(loc="lower left")
    axes[2].set(xlabel="x (m)", ylabel="twist ψ (rad)")
    fs.panel_title(axes[2], "First three modes: twist", "same scaling as the flap")
    fs.marks_legend(axes[2], ("field", "nodal"), loc="lower left", labels={"nodal": "nodal value (every 8th)"})

    ax = axes[3]
    n = np.array([c["n_el"] for c in s["convergence"]], dtype=float)
    for j in range(N_MODES):
        d = np.abs([c["difference"][j] for c in s["convergence"]])
        fs.solves(ax, n, 100 * d, color=fs.colour("", j), label=f"mode {j + 1}")
    ax.loglog(n, 100 * 0.5 * (n / n[0]) ** -2.0, color=fs.MUTED, lw=0.8, ls=":", label="slope −2")
    ax.set(xlabel="elements", ylabel="|difference| from exact (%)", xticks=n)
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Mesh refinement", "one eigen job per mesh")
    ax.legend(loc="lower left", fontsize=6.5, ncol=2)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "coupled_modes.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    rows = [Check(f"Coupled frequency {k + 1}", s["onedfem"][k], s["exact"][k], 1e-3,
                  "exact coupled bending-torsion solution (Banerjee 1989 data)", "rad/s", 1, 5)
            for k in range(N_MODES)]
    rows.append(Check("Modes 1-3, smallest MAC with the exact mode shape", 1 - min(s["mac"]), None, 1e-4,
                      "exact coupled bending-torsion solution", "", 1, 2))
    return rows


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    logging.disable(logging.WARNING)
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
    print("exact   ", np.round(s["exact"], 2))
    print("1d-fem  ", np.round(s["onedfem"], 2))
    print("diff (%)", np.round(100 * np.array(s["difference"]), 3))
    print("MAC     ", np.round(s["mac"], 7))
    enforce(s)
