"""Ply checks over a set of load cases, their envelope and its layup sensitivities.

Run from the repository root::

    python examples/design/27_load_case_envelopes/run.py

A design is checked against many load cases, whose section forces often come from another
tool (an aeroelastic run, a certification load set). ``section_forces.txt`` takes them as
rows of six section forces per load case and station, and with ``ply_strength.txt`` the job
checks the plies under every row and writes the envelope over the cases
(``docs/r/R20_ply_failure.md``). With ``layup_sensitivity.txt`` it adds the derivatives of
the critical exposures to the ply angles and thicknesses.

The beam is a 6 m CFRP box (0.6 x 0.3 m) clamped at one end, as in example 03. Five load
cases at its tip (flap up, flap down, edgewise, torsion and flap with torsion) are solved as
ordinary static jobs. Their Gauss-point section forces at every element are then handed to a
sixth job as ``section_forces.txt``:

1. **Reproduction.** Each row's exposures equal the case job's own ``ply_failure.csv`` at the
   same Gauss point: the section-force check is the job's ply check with the forces given.
2. **Envelope.** ``section_force_envelope.csv`` against the largest exposure over the cases
   taken by hand from ``section_force_checks.csv``, with the case that sets it.
3. **Sensitivities.** ``section_force_envelope_sensitivity.csv`` against central differences
   of the envelope (the laminate changed by a small step and the checks run again). Where
   the envelope has a kink (its governing point switches, so the forward and backward
   differences disagree) the derivative is one-sided and is checked against the closer
   one-sided difference.

Writes the job inputs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import csv
import json
import logging
import os
import sys


HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checks import Check, enforce, record  # noqa: E402
from thin_walled_jobs import CantileverSpec, Material, SectionSpec, results_dir, write_job, write_supports  # noqa: E402

CFRP = Material(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
B, H, T_PLY = 0.6, 0.3, 0.5e-3
L, N_EL = 6.0, 12
ELEMENT = "LinearTimoshenkoBeamElement3D"
# Tip loads [F_x, F_y, F_z, M_x, M_y, M_z] (N, N m)
CASES = {"flap_up": [0, 0, 25e3, 0, 0, 0], "flap_down": [0, 0, -20e3, 0, 0, 0], "edge": [0, 30e3, 0, 0, 0, 0],
         "torsion": [0, 0, 0, 25e3, 0, 0], "flap_torsion": [0, 0, 10e3, 10e3, 0, 0]}
CRITERIA = ("max_stress", "tsai_wu", "hashin", "puck", "exposure")
# (laminate, ply from 1, kind, step): a 0-degree ply and the outer +45 of the bottom cap, the
# rear web's outer +45
PARAMS = ((1, 3, "thickness", 2e-7), (1, 1, "angle", 0.01), (2, 1, "angle", 0.01), (2, 1, "thickness", 2e-7))
WALLS = {"1": "bottom cap", "2": "rear web", "3": "top cap", "4": "front web"}


def strength():
    from anisotropic_section_model.ply_failure import material_strength

    # carbon-epoxy strengths (T300/914-like) and Puck's carbon parameters, as example 03
    return material_strength(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6, p_TL_t=0.35, p_TL_c=0.30, p_TT=0.25)


def section() -> SectionSpec:
    """Neither symmetric top to bottom nor front to rear, so a maximum seldom sits on a tie."""
    bottom = [(1, a, T_PLY) for a in (45, -45, 0, 0, 0, 0, 0, 0, 0, 0, -45, 45)]   # 6 mm
    top = [(1, a, T_PLY) for a in (45, -45, 0, 0, 0, 0, 0, 0, -45, 45)]            # 5 mm
    rear = [(1, a, 0.6e-3) for a in (45, -45, -45, 45)]                            # 2.4 mm
    front = [(1, a, T_PLY) for a in (45, -45, -45, 45)]                            # 2 mm
    return SectionSpec(
        points={1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)},
        walls=[(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 3), (4, 4, 1, 4)],
        materials={1: CFRP}, laminates={1: bottom, 2: rear, 3: top, 4: front}, n_sub=4)


def job(work: str, name: str, load, files: "dict | None" = None) -> str:
    """One static job of the box with ``ply_strength.txt`` (and ``files``); its results folder."""
    from onedfem.pre_processing.parsing.ply_strength_parser import format_ply_strength_file
    from onedfem.workflow_orchestrator.run_job import process_job

    spec = CantileverSpec(L, N_EL, ELEMENT, section(), load)
    job_dir = os.path.join(work, "jobs", name)
    write_job(job_dir, spec)
    write_supports(job_dir, spec)
    files = {"ply_strength.txt": format_ply_strength_file({1: strength()}), **(files or {})}
    for fname, text in files.items():
        with open(os.path.join(job_dir, fname), "w", encoding="utf-8") as f:
            f.write(text)
    res = results_dir(os.path.join(work, "results", name))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    return res


def read(path: str) -> list:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def case_rows(res: str, case: str):
    """The case job's section forces at each element's first Gauss point (engine frame,
    ``M_y`` with the opposite sign to the element's, as R20 asks) and its own worst exposures there."""
    pf = read(os.path.join(res, "secondary_results", "ply_failure", "ply_failure.csv"))
    rows, own = [], {}
    for e in range(N_EL):
        g = read(os.path.join(res, "tertiary_results", "gaussian", "section_forces", f"section_forces_elem_{e:06d}.csv"))[0]
        pts = [r for r in pf if int(r["element_id"]) == e and int(r["gauss_point"]) == 0]
        x = float(pts[0]["x"])
        f = {k: float(v) for k, v in g.items()}
        rows.append((case, e, x, "engine", [f["N"], -f["My"], f["Mz"], f["Vy"], f["Vz"], f["T"]]))
        for c in CRITERIA:
            own[(case, e, c)] = max(float(r[c]) for r in pts)
    return rows, own


def laminate_text(base: str, lid: int, ply: int, kind: str, h: float) -> str:
    """``laminate.txt`` with ply ``ply`` of laminate ``lid`` moved by ``h`` (degrees or metres)."""
    out, in_lam = [], False
    for line in base.splitlines():
        if line.startswith("["):
            in_lam = line.startswith("[Laminate]") or (in_lam and line.startswith("[laminate_id]"))
        t = line.split()
        if in_lam and len(t) == 5 and t[0] == str(lid) and t[1] == str(ply):
            a, th = float(t[3]), float(t[4])
            a, th = (a + h, th) if kind == "angle" else (a, th + h)
            line = f"{t[0]} {t[1]} {t[2]} {a:.12g} {th:.12g}"
        out.append(line)
    return "\n".join(out) + "\n"


def envelope(res: str) -> dict:
    rows = read(os.path.join(res, "secondary_results", "section_force_checks", "section_force_envelope.csv"))
    return {(int(r["element_id"]), r["criterion"]): r for r in rows}


def study(work: str) -> dict:
    from onedfem.pre_processing.parsing.section_forces_parser import format_section_forces_file

    forces, own = [], {}
    for case, load in CASES.items():
        rows, o = case_rows(job(work, case, load), case)
        forces += rows
        own.update(o)
    sens = ("[Layup_Parameter]\n[laminate_id] [ply] [kind]\n" + "".join(f"{lid} {p} {k}\n" for lid, p, k, _ in PARAMS)
            + "[Response]\n[type] [node_id] [dof] [mode]\ncompliance - - -\n")
    sf_text = format_section_forces_file(forces)
    res = job(work, "checks", [0, 0, 0, 0, 0, 0], {"section_forces.txt": sf_text, "layup_sensitivity.txt": sens})
    out_dir = os.path.join(res, "secondary_results", "section_force_checks")
    checks_rows = read(os.path.join(out_dir, "section_force_checks.csv"))
    env = envelope(res)

    reproduce = max(abs(float(r["exposure"]) / own[(r["load_case"], int(r["element_id"]), r["criterion"])] - 1.0)
                    for r in checks_rows)
    by_hand, hand_case_ok = 0.0, True
    for (e, c), r in env.items():
        cand = [(float(q["exposure"]), q["load_case"]) for q in checks_rows
                if int(q["element_id"]) == e and q["criterion"] == c]
        f, case = max(cand)
        by_hand = max(by_hand, abs(float(r["exposure"]) - f))
        hand_case_ok &= case == r["load_case"]

    # Central differences of the envelope, with the section forces held
    with open(os.path.join(work, "jobs", "checks", "laminate.txt"), encoding="utf-8") as f:
        base = f.read()
    sens_rows = read(os.path.join(out_dir, "section_force_envelope_sensitivity.csv"))
    deriv = []
    for k, (lid, ply, kind, h) in enumerate(PARAMS):
        side = {}
        for sgn in (1, -1):
            r = job(work, f"fd_{k}_{'p' if sgn > 0 else 'm'}", [0, 0, 0, 0, 0, 0],
                    {"section_forces.txt": sf_text, "laminate.txt": laminate_text(base, lid, ply, kind, sgn * h)})
            side[sgn] = envelope(r)
        label = f"L{lid}.p{ply}.{kind}"
        for e in range(N_EL):
            f0 = float(env[(e, "exposure")]["exposure"])
            fp, fm = float(side[1][(e, "exposure")]["exposure"]), float(side[-1][(e, "exposure")]["exposure"])
            row = next(q for q in sens_rows if int(q["element_id"]) == e and q["criterion"] == "exposure"
                       and q["parameter"] == label)
            deriv.append({"parameter": label, "element_id": e, "x": float(row["x"]), "derivative": float(row["derivative"]),
                          "central": (fp - fm) / (2 * h), "forward": (fp - f0) / h, "backward": (f0 - fm) / h,
                          "near_tie": row["near_tie"] == "True", "load_case": row["load_case"]})
    return {
        "cases": CASES, "n_el": N_EL,
        "rows": [{"load_case": r["load_case"], "element_id": int(r["element_id"]), "x": float(r["x"]),
                  "criterion": r["criterion"], "exposure": float(r["exposure"]), "wall": r["wall_id"],
                  "y": float(r["y"]), "z": float(r["z"])} for r in checks_rows],
        "envelope": [{"element_id": e, "x": float(r["x"]), "criterion": c, "exposure": float(r["exposure"]),
                      "load_case": r["load_case"], "wall": r["wall_id"], "ply": r["ply"],
                      "y": float(r["y"]), "z": float(r["z"])} for (e, c), r in sorted(env.items())],
        "reproduce": reproduce, "envelope_by_hand": by_hand, "envelope_case_by_hand": bool(hand_case_ok),
        "derivatives": deriv,
    }


def is_kink(d: dict) -> bool:
    """The envelope has a kink at this parameter value: its forward and backward differences
    disagree by more than 1 % (the governing point or case switches)."""
    return abs(d["forward"] - d["backward"]) > 1e-2 * max(abs(d["central"]), 1e-12)


def derivative_errors(s: dict) -> dict:
    """Relative error of each derivative: against the central difference where the envelope
    is smooth, and against the closer one-sided difference at a kink."""
    smooth, kinks = [], []
    for d in s["derivatives"]:
        if is_kink(d):
            kinks.append(min(abs(d["derivative"] - d["forward"]), abs(d["derivative"] - d["backward"]))
                         / max(abs(d["derivative"]), 1e-12))
        else:
            smooth.append(abs(d["derivative"] - d["central"]) / max(abs(d["central"]), 1e-12))
    flagged = sum(d["near_tie"] for d in s["derivatives"])
    return {"smooth": max(smooth) if smooth else 0.0, "n_smooth": len(smooth),
            "kink": max(kinks) if kinks else 0.0, "n_kink": len(kinks), "n_near_tie": int(flagged)}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Every check row is a marker at its station; the envelope is a hollow circle around the
    governing case's marker; derivatives are markers against their finite differences."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    cases = list(s["cases"])
    col = {c: fs.colour("", k) for k, c in enumerate(cases)}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    for c in cases:
        r = [q for q in s["rows"] if q["load_case"] == c and q["criterion"] == "exposure"]
        fs.solves(ax, [q["x"] for q in r], [q["exposure"] for q in r], color=col[c], label=c.replace("_", " "))
    env = [q for q in s["envelope"] if q["criterion"] == "exposure"]
    ax.plot([q["x"] for q in env], [q["exposure"] for q in env], "o", mfc="none", mec=fs.INK, ms=10, mew=0.8,
            label="envelope (section_force_envelope.csv)")
    ax.set(xlabel="x (m)", ylabel="largest exposure f (maximum stress, Tsai-Wu)")
    fs.panel_title(ax, "Exposure along the span, per load case", "first Gauss point of each element")
    ax.legend(loc="upper right", fontsize=6.5)

    ax = axes[1]
    ax.plot([-B / 2, B / 2, B / 2, -B / 2, -B / 2], [-H / 2, -H / 2, H / 2, H / 2, -H / 2], color=fs.MUTED, lw=0.8,
            label="wall mid-lines (geometry)")
    for c in cases:
        pts = [q for q in env if q["load_case"] == c]
        if pts:
            ax.plot([q["y"] for q in pts], [q["z"] for q in pts], "o", ls="none", color=col[c], ms=7,
                    label=f"{c.replace('_', ' ')}: x = " + ", ".join(f"{q['x']:.1f}" for q in pts[:3])
                    + (" …" if len(pts) > 3 else "") + " m")
    ax.set(xlabel="y (m)", ylabel="z (m)", aspect="equal", ylim=(-0.32, 0.4))
    fs.panel_title(ax, "Where the envelope is set", "critical point of each station, by governing case")
    ax.legend(loc="upper center", fontsize=6.5)

    ax = axes[2]
    labels = {"L1.p3.thickness": "bottom cap 0° ply, thickness", "L1.p1.angle": "bottom cap outer +45°, angle",
              "L2.p1.angle": "rear web outer +45°, angle", "L2.p1.thickness": "rear web outer +45°, thickness"}
    for k, (lab, name) in enumerate(labels.items()):
        d = [q for q in s["derivatives"] if q["parameter"] == lab]
        c = fs.colour("", k)
        smooth = [q for q in d if not is_kink(q)]
        kink = [q for q in d if is_kink(q)]
        fs.solves(ax, [q["x"] for q in smooth],
                  [abs(q["derivative"] / q["central"] - 1.0) for q in smooth], color=c, label=name)
        ax.plot([q["x"] for q in kink],
                [min(abs(q["derivative"] - q["forward"]), abs(q["derivative"] - q["backward"])) / abs(q["derivative"])
                 for q in kink], "x", color=c, ms=7, mew=1.2)
    ax.plot([], [], "o", color=fs.MUTED, ms=5, label="smooth: against the central difference")
    ax.plot([], [], "x", color=fs.MUTED, ms=7, mew=1.2, label="kink: against the closer one-sided difference")
    ax.set(xlabel="x (m)", ylabel="relative difference of d f_envelope / d parameter", yscale="log")
    fs.panel_title(ax, "Layup sensitivities of the envelope", "against finite differences, section forces held")
    ax.legend(loc="upper left", fontsize=6.5)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "load_case_envelopes.png"))


def checks(s: dict) -> list:
    """The example's checks against their references (V19)."""
    de = derivative_errors(s)
    return [
        Check("Each row's exposures against the case job's own ply_failure.csv, worst relative difference",
              s["reproduce"], None, 1e-10, "the five case jobs", "", 1, 3),
        Check("Envelope against the largest exposure over the cases by hand, worst |difference|",
              s["envelope_by_hand"], None, 1e-14, "section_force_checks.csv by hand", "", 1, 3),
        Check(f"Envelope derivatives where it is smooth ({de['n_smooth']}), worst relative difference",
              de["smooth"], None, 1e-4, "central differences", "%", 100, 3),
        Check(f"Envelope derivatives at kinks ({de['n_kink']}), worst against the closer one-sided difference",
              de["kink"], None, 1e-2, "one-sided differences", "%", 100, 3),
    ]


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    logging.disable(logging.ERROR)
    try:
        summary = study(work_dir)
    finally:
        logging.disable(logging.NOTSET)
    summary["derivative_errors"] = derivative_errors(summary)
    record(summary, checks(summary))
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    if plot:
        figures(summary, out_dir)
    return summary


if __name__ == "__main__":
    s = main()
    for q in s["envelope"]:
        if q["criterion"] == "exposure":
            print(f"x = {q['x']:.3f}: f = {q['exposure']:.4f} ({q['load_case']}, {WALLS.get(q['wall'], q['wall'])}, ply {q['ply']})")
    print("derivative errors", s["derivative_errors"], "envelope case by hand", s["envelope_case_by_hand"])
    enforce(s)
