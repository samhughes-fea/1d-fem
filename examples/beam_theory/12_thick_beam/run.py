"""A thick orthotropic beam: Euler-Bernoulli, Timoshenko, Levinson and Reddy against Pagano.

Run from the repository root::

    python examples/beam_theory/12_thick_beam/run.py

A simply supported beam of one orthotropic layer (Pagano 1969: ``E_1 / E_3 = 25``,
``E_1 / G_13 = 50``, ``nu_13 = 0.25``), unit width and depth, carries a sinusoidal load
``q0 sin(pi x / L)`` for span-to-depth ratios ``S = L / h`` from 4 to 100. The fibres run
along the span, so the beam is fifty times stiffer in extension than in transverse shear,
and shear deflection is large even at ``S = 10``.

The reference is the exact plane-stress elasticity solution of the strip (Pagano 1969,
cylindrical bending; plane stress across the width here, for a beam). With ``u = U(z)
cos(px)``, ``w = W(z) sin(px)`` the equilibrium equations are a linear system in ``z``,
solved through the depth by a matrix exponential, with the load on the top face and the
bottom face free. The beam deflection is compared with ``W`` at mid-depth.

Each beam theory runs as a static job with 32 elements, the load sampled along the span in
``distributed_load.txt``.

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

E1, E3, G13, NU13 = 25e6, 1e6, 0.5e6, 0.25     # Pagano's ratios (psi in the original)
H, B, Q0 = 1.0, 1.0, 1.0
KAPPA = 5 / 6
RATIOS = (4, 6, 10, 20, 50, 100)
N_EL = 64
EB, TS, LV, RD = ("LinearEulerBernoulliBeamElement3D", "LinearTimoshenkoBeamElement3D",
                  "LinearLevinsonBeamElement3D", "LinearReddyBeamElement3D")
ELEMENTS = (EB, TS, LV, RD)
SHORT = {EB: "Euler-Bernoulli", TS: "Timoshenko, κ = 5/6", LV: "Levinson", RD: "Reddy"}


def pagano(S: float, n_z: int = 41) -> dict:
    """Exact plane-stress solution of the simply supported strip: mid-depth deflection and
    the through-depth profiles ``U(z)``, ``W(z)`` (amplitudes of ``cos(px)``, ``sin(px)``)."""
    from scipy.linalg import expm

    L = S * H
    p = np.pi / L
    C = np.linalg.inv(np.array([[1 / E1, -NU13 / E1], [-NU13 / E1, 1 / E3]]))
    C11, C13, C33, C55 = C[0, 0], C[0, 1], C[1, 1], G13
    # y = [U, U', W, W'];  C55 U'' - p^2 C11 U + p (C13 + C55) W' = 0;  C33 W'' - p^2 C55 W - p (C13 + C55) U' = 0
    Amat = np.zeros((4, 4))
    Amat[0, 1] = Amat[2, 3] = 1.0
    Amat[1, 0], Amat[1, 3] = p * p * C11 / C55, -p * (C13 + C55) / C55
    Amat[3, 2], Amat[3, 1] = p * p * C55 / C33, p * (C13 + C55) / C33
    traction = np.array([[-p * C13, 0.0, 0.0, C33], [0.0, C55, p * C55, 0.0]])  # sigma_z, tau_xz amplitudes
    free = np.linalg.svd(traction)[2][2:].T                                      # bottom face traction-free
    c = np.linalg.solve(traction @ expm(Amat * H) @ free, np.array([-Q0, 0.0]))  # top face: sigma_z = -q0
    y0 = free @ c
    z = np.linspace(-H / 2, H / 2, n_z)
    Y = np.array([expm(Amat * (zi + H / 2)) @ y0 for zi in z])
    return {"w_mid": float(expm(Amat * H / 2) @ y0 @ [0, 0, 1, 0]), "z": z.tolist(), "U": Y[:, 0].tolist(),
            "W": Y[:, 2].tolist()}


def reddy_navier(S: float) -> float:
    """Midspan deflection of Reddy's third-order beam (Reddy 1984), simply supported, by Navier.

    With ``u = z phi - alpha z^3 (phi + w')``, ``alpha = 4 / (3 h^2)``, ``phi = P cos(px)`` and
    ``w = W sin(px)``, the energy is quadratic in ``(P, W)``; its minimum under the load gives
    ``W``."""
    L = S * H
    p = np.pi / L
    alpha, beta = 4 / (3 * H ** 2), 4 / H ** 2
    I2, I4, I6 = B * H ** 3 / 12, B * H ** 5 / 80, B * H ** 7 / 448
    K = B * H * (1 - 2 * beta * H ** 2 / 12 + beta ** 2 * H ** 4 / 80)
    # a = phi' = a_P P, c = phi' + w'' = c_P P + c_W W (amplitudes of sin px); s = phi + w' = P + p W (of cos px)
    a = np.array([-p, 0.0])
    c = np.array([-p, -p * p])
    sh = np.array([1.0, p])
    Kq = E1 * (I2 * np.outer(a, a) - alpha * I4 * (np.outer(a, c) + np.outer(c, a)) + alpha ** 2 * I6 * np.outer(c, c))
    Kq += G13 * K * np.outer(sh, sh)
    P_, W = np.linalg.solve(Kq, [0.0, -Q0 * B])
    return float(W)


def normalised(w: float, S: float) -> float:
    """Pagano's ``100 E_3 h^3 w / (q0 L^4)``, positive downwards."""
    return float(-100 * E3 * H ** 3 * w / (Q0 * (S * H) ** 4))


def write_job(job_dir: str, element: str, S: float) -> str:
    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def w(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    L, n = S * H, N_EL
    A, I = B * H, B * H ** 3 / 12
    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {i * L / n:.15g} 0 0\n" for i in range(n + 1)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
      + "".join(f"{e} {e} {e + 1} {element} 3 3 3 2 2 3 3\n" for e in range(n)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E1:g} {G13:g} {NU13:g} 1\n" for e in range(n)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} {A:g} {I + H * B ** 3 / 12:.12g} {I:.12g} {H * B ** 3 / 12:.12g} {0.1406 * B ** 4:.12g} "
                f"{KAPPA:.12g} 0\n" for e in range(n)))
    xs = np.linspace(0.0, L, 16 * n + 1)
    w("distributed_load.txt", "[Distributed load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      + "".join(f"{x:.15g} 0 0 0 0 {-Q0 * B * np.sin(np.pi * x / L):.15g} 0 0 0\n" for x in xs))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n")
    rows = [(0, d) for d in ("UX", "UY", "UZ", "RX")] + [(n, d) for d in ("UY", "UZ")]
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{k} {i} {d} 0.0 displacement\n" for k, (i, d) in enumerate(rows)))
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n")
    return job_dir


def run(job_dir: str, work: str) -> np.ndarray:
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(N_EL + 1, -1)


def study(work: str) -> dict:
    out = []
    for S in RATIOS:
        ref = pagano(S)
        row = {"S": S, "pagano": normalised(ref["w_mid"], S), "profile": ref}
        for el in ELEMENTS:
            U = run(write_job(os.path.join(work, "jobs", f"{el}_S{S}"), el, S), work)
            row[el] = normalised(U[N_EL // 2, 2], S)
            row.setdefault("support_dofs", {})[el] = U[0].tolist()
        L = S * H
        I, A = B * H ** 3 / 12, B * H
        timoshenko = normalised(-Q0 * B * L ** 4 / (np.pi ** 4 * E1 * I) - Q0 * B * L ** 2 / (np.pi ** 2 * KAPPA * G13 * A), S)
        row["closed_form"] = {EB: normalised(-Q0 * B * L ** 4 / (np.pi ** 4 * E1 * I), S), TS: timoshenko,
                              LV: timoshenko, RD: normalised(reddy_navier(S), S)}
        out.append(row)
    return {"n_el": N_EL, "rows": out}


def axial_profile(el: str, dofs, z: np.ndarray) -> np.ndarray:
    """Axial displacement ``u(z)`` through the depth at a node, from the element's kinematics
    and its nodal DOFs (``theta_y`` right-handed). The third-order elements' ``theta_y`` is the
    mean rotation and their eighth DOF is ``w'``: ``u = z theta + Psi(z) (theta + w')``, with
    Reddy's warping ``Psi = -5 / (3 h^2) (z^3 - 3 h^2 z / 20)`` (``docs/r/R2_higher_order_shear.md``)."""
    th = dofs[4]
    if el in (EB, TS):
        return z * th
    return z * th - 5 / (3 * H ** 2) * (z ** 3 - 3 * H ** 2 * z / 20) * (th + dofs[7])


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Deflections are explicit nodal values (markers, one job each); the through-depth
    profiles are each theory's kinematics evaluated with its nodal DOFs; Pagano is the
    exact solution (lines and hollow circles)."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    S = np.array([r["S"] for r in s["rows"]], dtype=float)
    ax = axes[0]
    ax.plot(S, [r["pagano"] for r in s["rows"]], "o", mfc="none", mec=fs.INK, ms=10, mew=0.8,
            label="Pagano, exact elasticity")
    for j, el in enumerate(ELEMENTS):
        fs.solves(ax, S * (1 + 0.025 * (j - 1.5)), [r[el] for r in s["rows"]], color=fs.colour("", j), label=SHORT[el])
    ax.set(xscale="log", xticks=S, xlabel="span / depth, S", ylabel="100 E₃ h³ w / (q₀ L⁴)")
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Midspan deflection", f"{s['n_el']} elements per job")
    ax.legend(loc="upper right", fontsize=7)

    ax = axes[1]
    for j, el in enumerate(ELEMENTS):
        fs.solves(ax, S * (1 + 0.025 * (j - 1.5)), [abs(r[el] / r["pagano"] - 1) for r in s["rows"]],
                  color=fs.colour("", j), label=SHORT[el])
    ax.set(xscale="log", yscale="log", xticks=S, xlabel="span / depth, S", ylabel="|w / w_Pagano − 1|")
    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fs.panel_title(ax, "Against the elasticity solution", "below S = 20 the theories set these errors; above it, the meshes")
    ax.legend(loc="lower left", fontsize=7)

    ax = axes[2]
    row = s["rows"][0]
    prof = row["profile"]
    z = np.array(prof["z"])
    scale = 1.0 / max(abs(np.array(prof["U"])))
    ax.plot(scale * np.array(prof["U"]), z, color=fs.INK, lw=1.0, ls=":", label="Pagano, exact (analytic)")
    for j, el in enumerate((TS, RD)):
        u = axial_profile(el, row["support_dofs"][el], z)
        ax.plot(scale * u, z, color=fs.colour("", (1, 3)[j]), lw=1.4, label=f"{SHORT[el]}, from its nodal DOFs")
    ax.set(xlabel="u(z) / max |u_Pagano|", ylabel="z / h")
    fs.panel_title(ax, f"Axial displacement through the depth at a support, S = {row['S']}",
                   "the section warps; Reddy's cubic follows it")
    ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "thick_beam.png"))


def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    out = []
    for el in ELEMENTS:
        worst = max(abs(r[el] / r["closed_form"][el] - 1) for r in s["rows"])
        theory = {EB: "Euler-Bernoulli", TS: "Timoshenko", LV: "Timoshenko (Levinson's beam, simply supported)",
                  RD: "Reddy, Navier solution (this example)"}[el]
        out.append(Check(f"{SHORT[el]}, {s['n_el']} elements, against its own theory, worst over S", worst, None, 5e-4,
                         theory, "%", 100, 3))
    out.append(Check("Reddy against Pagano, worst over S = 4 to 100",
                     max(abs(r[RD] / r["pagano"] - 1) for r in s["rows"]), None, 5e-3,
                     "Pagano (1969), exact plane-stress elasticity", "%", 100, 3))
    slender = [r for r in s["rows"] if r["S"] >= 20]
    out.append(Check("Timoshenko, Levinson and Reddy against Pagano, S ≥ 20",
                     max(abs(r[el] / r["pagano"] - 1) for r in slender for el in (TS, LV, RD)), None, 1e-3,
                     "Pagano (1969), exact plane-stress elasticity", "%", 100, 3))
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
    for r in s["rows"]:
        print(f"S = {r['S']:>3}: Pagano {r['pagano']:.5f}  " + "  ".join(f"{SHORT[el].split(',')[0]} {r[el]:.5f}"
                                                                   for el in ELEMENTS))
    enforce(s)
