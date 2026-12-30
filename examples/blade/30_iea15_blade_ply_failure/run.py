"""Ply failure along the IEA Wind 15 MW blade at rated wind, at every Gauss point.

Run from the repository root::

    python examples/blade/30_iea15_blade_ply_failure/run.py

The blade is built as worked example 29 builds it: the windIO file (blade database,
catalogue key ``iea15``) through implicit-geometry-kernel and plybook into one layered
thin-walled section per element (``_shared/windio_blade.py``). The load is the steady
rated-wind operating point of the turbine's published rotor performance table: per blade,
a third of the rotor thrust and of the aerodynamic torque, and the published blade root
moment. The flapwise load per length is ``c r^n`` along the blade (``r`` from the root),
with ``n`` and ``c`` set so its resultant is a third of the thrust and its root moment the
published blade moment; the edgewise load has the same shape, scaled so that its moment
about the rotor axis is a third of the torque. Gravity and rotation are left out: this is
the aerodynamic load case alone.

With ``ply_strength.txt`` in the job, 1d-fem checks every ply of every wall at every Gauss
point by the four criteria (maximum stress, Tsai-Wu, Hashin, Puck) and writes
``ply_failure.csv``. Strengths come from the windIO materials. The file gives the carbon
spar-cap material fibre strengths only, so its transverse and shear strengths are stand-ins
taken from the glass unidirectional material (the matrix is the same epoxy).

The checks are the beam's statics and a hand calculation:

- the Gauss-point section forces near the root and at mid-span against the integrals of the
  applied load;
- the fibre stress of the most-stressed carbon ply against classical laminated-beam theory
  worked by hand from the section's walls and plies (each wall a laminate on its reference
  line, ``A``, ``B`` and ``D`` from its plies, plane sections) under the beam's own Gauss-point
  section forces.

There is no independent reference for the exposures themselves: they are what the windIO
layup gives under this load, and they are reported, not checked.

Writes the job to ``jobs/`` and results to ``results/`` (not tracked), and ``summary.json``
next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import csv
import glob
import json
import logging
import os
import shutil
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from private_data import PrivateDataUnavailable, catalogue_input  # noqa: E402
from checks import Check, enforce, record  # noqa: E402
import windio_blade  # noqa: E402

BLADE = "iea15"     # the reference design's key in the blade database's catalogue
try:
    WINDIO = catalogue_input(BLADE, "windio")
except PrivateDataUnavailable as exc:  # the blade lives in the blade database
    if __name__ != "__main__":
        raise
    print(f"Skipped: {exc}")
    sys.exit(0)

N_EL = 20
ELEMENT = "LinearTimoshenkoBeamElement3D"
N_SAMPLES = 401          # span samples of the line load (linear between them)
CRITERIA = ("max_stress", "tsai_wu", "hashin", "puck")
NAMES = {"max_stress": "maximum stress", "tsai_wu": "Tsai-Wu", "hashin": "Hashin", "puck": "Puck"}
# the ply failure check needs no wall-stress tables
NO_STRESSES = "# no stress stations: the example reads the ply checks and the Gauss-point forces\n[Stress_Station]\n[x]\n"
STAND_IN_STRENGTH = {"CarbonUD": "glass_uni"}   # transverse and shear strengths taken from


# --------------------------------------------------------------------------- the load
def rated_point(perf: Path) -> Dict[str, float]:
    """The row of the published rotor performance table with the largest blade moment."""
    with open(perf, encoding="utf-8") as f:
        rows = [r for r in csv.reader(f) if r and not r[0].startswith(("#", "NOTE"))]
    head, body = rows[0], []
    for r in rows[1:]:
        try:
            body.append([float(v) for v in r[:len(head)]])
        except ValueError:
            continue
    col = {h: i for i, h in enumerate(head)}
    best = max(body, key=lambda r: r[col["Blade Moment [MNm]"]])
    return {"wind": best[col["Wind [m/s]"]], "pitch": best[col["Pitch [deg]"]],
            "rotor_speed": best[col["Rotor Speed [rpm]"]], "thrust": best[col["Thrust [MN]"]] * 1e6,
            "torque": best[col["Torque [MNm]"]] * 1e6, "blade_moment": best[col["Blade Moment [MNm]"]] * 1e6}


def line_load(point: Dict[str, float], z0: float, z1: float, hub_radius: float) -> dict:
    """The fitted flap and edge loads per length, ``c r^n`` with ``r = z - z0``.

    Flap: resultant ``T / 3`` and root moment the blade moment give ``L (n + 1) / (n + 2) = M / F``.
    Edge: the same ``n``, with ``int q (r + R_hub) dr = Q / 3`` about the rotor axis. Flap is
    job ``+Z`` (towards the suction side, blade frame ``Y``); edge is job ``-Y`` (towards the
    leading edge, the way the blade turns).
    """
    from scipy.optimize import brentq

    L = z1 - z0
    F, M, Q = point["thrust"] / 3.0, point["blade_moment"], point["torque"] / 3.0
    n = brentq(lambda k: L * (k + 1) / (k + 2) - M / F, 0.0, 10.0)
    c_flap = F * (n + 1) / L ** (n + 1)
    c_edge = Q / (L ** (n + 2) / (n + 2) + hub_radius * L ** (n + 1) / (n + 1))
    z = np.linspace(z0, z1, N_SAMPLES)
    r = z - z0
    return {"n": float(n), "c_flap": float(c_flap), "c_edge": float(c_edge), "flap_force": F, "root_moment": M,
            "edge_torque": Q, "hub_radius": hub_radius, "z": z.tolist(),
            "q_z": (c_flap * r ** n).tolist(), "q_y": (-c_edge * r ** n).tolist()}


def statics(load: dict, axis: np.ndarray, k_twist: np.ndarray, element: int, x: float) -> Dict[str, float]:
    """Section forces at span ``x`` of ``element`` from the load beyond it, by statics in 3D.

    The load samples (linear between them) act on the beam axis, the straight elements between
    the prebent nodes ``axis``; their resultant and moment about the section's point are resolved
    in the section frame: ``x`` along the element, ``y`` and ``z`` turned about it by the element's
    pretwist ``k_twist`` from its mid-span cut to the centre of the sub-element that holds ``x``.
    The signs are 1d-fem's: ``My`` is minus the moment about the section's ``y``.
    """
    from onedfem.pre_processing.element_library.framed_element import DEFAULT_SUB_ELEMENTS as m

    z = np.asarray(load["z"])
    q = np.c_[np.zeros(z.size), load["q_y"], load["q_z"]]
    a, b = axis[element], axis[element + 1]
    L = float(np.linalg.norm(b - a))
    e1 = (b - a) / L
    e2 = np.array([0.0, 1.0, 0.0]) - e1[1] * e1
    e2 /= np.linalg.norm(e2)
    e3 = np.cross(e1, e2)
    t = (x - a[0]) / (b[0] - a[0])
    angle = k_twist[element] * ((min(int(t * m), m - 1) + 0.5) / m - 0.5) * L
    y_ax, z_ax = np.cos(angle) * e2 + np.sin(angle) * e3, -np.sin(angle) * e2 + np.cos(angle) * e3
    zz = np.r_[x, z[z > x]]
    qq = np.vstack([[np.interp(x, z, q[:, j]) for j in range(3)], q[z > x]])
    on_axis = np.c_[zz, np.interp(zz, axis[:, 0], axis[:, 1]), np.interp(zz, axis[:, 0], axis[:, 2])]
    w = np.zeros(zz.size)
    w[:-1] += 0.5 * np.diff(zz)
    w[1:] += 0.5 * np.diff(zz)
    R = (qq * w[:, None]).sum(axis=0)
    M = (np.cross(on_axis - (a + t * (b - a)), qq) * w[:, None]).sum(axis=0)
    return {"N": float(R @ e1), "Vy": float(R @ y_ax), "Vz": float(R @ z_ax), "T": float(M @ e1),
            "My": float(-M @ y_ax), "Mz": float(M @ z_ax)}


# --------------------------------------------------------------------------- strengths
def strengths(doc, job_dir: str) -> Tuple[Dict[int, object], Dict[int, str]]:
    """``{material_id: strength}`` for the job's ply materials, from the windIO materials.

    Each ply material of ``laminate.txt`` is the windIO material with the same ``E1`` and
    density. Orthotropic windIO strengths are ``[1, 2, 3]`` lists (``S``: 12, 13, 23);
    isotropic ones are numbers. ``STAND_IN_STRENGTH`` fills the transverse and shear strengths
    a material leaves at zero.
    """
    from onedfem.pre_processing.parsing.laminate_parser import parse_ply_material_file
    from onedfem.sections import section_import

    material_strength = section_import("ply_failure", "material_strength")
    mats = {m["name"]: m for m in doc["materials"] if "E" in m and "rho" in m}

    def first(v):
        return float(v[0]) if isinstance(v, (list, tuple)) else float(v)

    def columns(m) -> Dict[str, float]:
        if not isinstance(m["Xt"], (list, tuple)):
            return {"Xt": float(m["Xt"]), "Xc": float(m["Xc"]), "Yt": float(m["Xt"]), "Yc": float(m["Xc"]),
                    "S12": float(m["S"])}
        return {"Xt": float(m["Xt"][0]), "Xc": float(m["Xc"][0]), "Yt": float(m["Xt"][1]), "Yc": float(m["Xc"][1]),
                "S12": float(m["S"][0])}

    out, names = {}, {}
    for mid, card in parse_ply_material_file(os.path.join(job_dir, "laminate.txt")).items():
        E1, rho = card.elastic.E1, card.density
        m = min(mats.values(), key=lambda m: abs(first(m["E"]) - E1) / E1 + abs(float(m["rho"]) - rho) / rho)
        if abs(first(m["E"]) / E1 - 1.0) > 1e-6:
            raise ValueError(f"ply material {mid} (E1 = {E1:g}) matches no windIO material")
        c = columns(m)
        if m["name"] in STAND_IN_STRENGTH:
            donor = columns(mats[STAND_IN_STRENGTH[m["name"]]])
            c.update(Yt=donor["Yt"], Yc=donor["Yc"], S12=donor["S12"])
        out[mid] = material_strength(**c)
        names[mid] = m["name"]
    return out, names


# --------------------------------------------------------------------------- the job
def build_job(job_dir: str):
    from onedfem.interfaces.blade.blade_beam_job import blade_beam_job
    from onedfem.pre_processing.parsing.ply_strength_parser import format_ply_strength_file

    doc, geo, extents, book = windio_blade.blade(WINDIO)
    laminate_for = windio_blade.binder(book)
    z0, z1 = geo.stations[0].z, geo.stations[-1].z
    point = rated_point(Path(WINDIO).parent / "reference_results" / "performance.csv")
    load = line_load(point, z0, z1, float(doc["components"]["hub"]["diameter"]) / 2.0)
    line = {float(z): [0.0, qy, qz, 0.0, 0.0, 0.0] for z, qy, qz in zip(load["z"], load["q_y"], load["q_z"])}
    job = blade_beam_job(job_dir, geo, {}, N_EL, element_type=ELEMENT, taper=False, laminate_for=laminate_for,
                         layers_for=windio_blade.layers_for(geo, extents), line_loads=line)
    with open(os.path.join(job_dir, "stress_stations.txt"), "w", encoding="utf-8") as f:
        f.write(NO_STRESSES)
    st, names = strengths(doc, job_dir)
    with open(os.path.join(job_dir, "ply_strength.txt"), "w", encoding="utf-8") as f:
        f.write(format_ply_strength_file(st))
    return job, point, load, names


def solve(job_dir: str, work: str) -> str:
    from onedfem.workflow_orchestrator.run_job import process_job

    res = os.path.join(work, "results", os.path.basename(job_dir))
    if os.path.isdir(res):
        shutil.rmtree(res)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    return res


# --------------------------------------------------------------------------- reading the results
def gauss_forces(res: str) -> Dict[int, np.ndarray]:
    """``{element: (n_gauss, 6)}`` section forces ``[N, Vy, Vz, T, My, Mz]`` at the Gauss points."""
    out = {}
    for path in sorted(glob.glob(os.path.join(res, "tertiary_results", "gaussian", "section_forces", "*.csv"))):
        e = int(os.path.basename(path).rsplit("_", 1)[1].split(".")[0])
        with open(path, encoding="utf-8") as f:
            rows = [ln for ln in f if ln.strip() and not ln.startswith("#") and not ln.startswith("N,")]
        out[e] = np.array([[float(v) for v in ln.split(",")] for ln in rows])
    return out


def read_ply_failure(res: str, names: Dict[int, str]) -> dict:
    """One pass over ``ply_failure.csv``: per Gauss point the worst exposure of each criterion
    and of each material, the worst point of the blade per criterion, and the carbon ply with
    the largest fibre stress."""
    path = os.path.join(res, "secondary_results", "ply_failure", "ply_failure.csv")
    gp: Dict[Tuple[int, int], dict] = {}
    worst: Dict[str, dict] = {}
    carbon = None
    keep = ("element_id", "gauss_point", "xi", "x", "wall_id", "s", "ply", "n", "y", "z", "material_id",
            "sigma_11", "sigma_22", "tau_12", "max_stress_mode", "hashin_mode", "puck_mode")
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            key = (int(r["element_id"]), int(r["gauss_point"]))
            g = gp.get(key)
            if g is None:
                g = gp[key] = {"x": float(r["x"]), **{c: 0.0 for c in CRITERIA}, "material": {}}
            mat = names[int(r["material_id"])]
            for c in CRITERIA:
                v = float(r[c])
                if v > g[c]:
                    g[c] = v
                if c not in worst or v > worst[c]["exposure"]:
                    worst[c] = {"exposure": v, **{k: r[k] for k in keep}, "material": mat}
            e = float(r["exposure"])
            if e > g["material"].get(mat, 0.0):
                g["material"][mat] = e
            if names[int(r["material_id"])] == "CarbonUD" and (carbon is None or abs(float(r["sigma_11"])) >
                                                               abs(float(carbon["sigma_11"]))):
                carbon = {k: r[k] for k in keep}
    for w in worst.values():
        for k in ("element_id", "gauss_point", "wall_id", "ply", "material_id"):
            w[k] = int(w[k])
        for k in ("xi", "x", "s", "n", "y", "z", "sigma_11", "sigma_22", "tau_12"):
            w[k] = float(w[k])
    for k in ("element_id", "gauss_point", "wall_id", "ply", "material_id"):
        carbon[k] = int(carbon[k])
    for k in ("xi", "x", "s", "n", "y", "z", "sigma_11", "sigma_22", "tau_12"):
        carbon[k] = float(carbon[k])
    points = [{"element": e, "gauss_point": g, **v} for (e, g), v in sorted(gp.items(), key=lambda kv: kv[1]["x"])]
    return {"points": points, "worst": worst, "carbon": carbon}


def section_points(res: str, element: int, gauss_point: int) -> List[list]:
    """``[y, z, exposure]`` of every ply point of one Gauss point (second pass over the file)."""
    path = os.path.join(res, "secondary_results", "ply_failure", "ply_failure.csv")
    out = []
    e, g = str(element), str(gauss_point)
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["element_id"] == e and r["gauss_point"] == g:
                out.append([float(r["y"]), float(r["z"]), float(r["exposure"])])
    return out


# --------------------------------------------------------------------------- the hand calculation
def hand_fibre_stress(job_dir: str, row: dict, F: np.ndarray) -> dict:
    """The fibre stress of the ply at ``row`` by classical laminated-beam theory, by hand.

    Each wall of the element's section is a laminate on its reference line (the section's
    midline geometry, the plies at their offsets ``n`` along the wall's normal), with its
    ``A``, ``B`` and ``D`` from its plies. Plane sections, no hoop strain and no shear: the
    axial strain is ``e0 - k1 z - k2 y`` across the section, and ``(N, M_y, M_z)`` of the
    Gauss point (with the signs 1d-fem writes them) are ``int sigma (1, -z, -y)``. The 3 x 3
    stiffness integrates each wall's ``A11``, ``B11`` and ``D11`` with two Gauss points along it.
    The ply's fibre stress is ``Q T [e, 0, 0]`` at its own position.
    """
    from onedfem.pre_processing.parsing.laminate_parser import parse_laminate_file
    from onedfem.pre_processing.parsing.section_geometry_parser import parse_section_geometry_file

    sec = parse_section_geometry_file(os.path.join(job_dir, "section_geometry.txt"))[row["element_id"] + 1]
    lams = parse_laminate_file(os.path.join(job_dir, "laminate.txt"))
    g, w = np.polynomial.legendre.leggauss(2)
    K = np.zeros((3, 3))

    def frame(wall):
        p0, p1 = np.array(sec.points[wall.start]), np.array(sec.points[wall.end])
        t = (p1 - p0) / np.linalg.norm(p1 - p0)
        return p0, p1, np.array([-t[1], t[0]])

    for wall in sec.walls:
        p0, p1, nu = frame(wall)
        lam = lams[wall.laminate_id]
        A11, B11, D11 = lam.A()[0, 0], lam.B()[0, 0], lam.D()[0, 0]
        h = np.linalg.norm(p1 - p0)
        for t, wt in zip(g, w):
            y, z = p0 + (p1 - p0) * (t + 1) / 2
            v, vn = np.array([1.0, -z, -y]), np.array([0.0, -nu[1], -nu[0]])
            K += (A11 * np.outer(v, v) + B11 * (np.outer(v, vn) + np.outer(vn, v)) + D11 * np.outer(vn, vn)) * wt * h / 2
    e0, k1, k2 = np.linalg.solve(K, [F[0], F[4], F[5]])
    wall = next(wl for wl in sec.walls if wl.wall_id == row["wall_id"])
    _, _, nu = frame(wall)
    y, z = np.array([row["y"], row["z"]]) + row["n"] * nu
    eps = e0 - k1 * z - k2 * y
    ply = lams[wall.laminate_id].lcm_plies[row["ply"]]
    el = ply.material.elastic
    v21 = el.v12 * el.E2 / el.E1
    d = 1.0 - el.v12 * v21
    Q = np.array([[el.E1 / d, el.v12 * el.E2 / d, 0.0], [el.v12 * el.E2 / d, el.E2 / d, 0.0], [0.0, 0.0, el.G12]])
    c, s = np.cos(np.radians(ply.angle)), np.sin(np.radians(ply.angle))
    T = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])
    return {"sigma_11": float((Q @ T @ np.array([eps, 0.0, 0.0]))[0]), "strain": float(eps)}


# --------------------------------------------------------------------------- the study
def sampled(gauss: List[dict], load: dict, axis: np.ndarray, k_twist: np.ndarray, element: int) -> dict:
    """An element's section forces where the beam's fields are exact for its load.

    A linear Timoshenko element's shear is constant along it in fixed axes, but the two Gauss
    points either side of mid-span lie in two sub-elements whose frames the pretwist turns apart,
    so their mean is set beside the mean of the statics at the same two points, each in its own
    sub-element's frame (EX-010). Its sub-elements' moments are constant along each, so the first
    sub-element's two Gauss points give the moment at that sub-element's centre, set beside the
    statics there.
    """
    from onedfem.pre_processing.element_library.framed_element import DEFAULT_SUB_ELEMENTS as m

    g = sorted((r for r in gauss if r["element"] == element), key=lambda r: r["x"])
    a, b = axis[element, 0], axis[element + 1, 0]
    centre, sub = 0.5 * (a + b), a + 0.5 * (b - a) / m
    shear, moment = g[len(g) // 2 - 1:len(g) // 2 + 1], g[:2]
    out = {"element": element, "x_shear": centre, "x_moment": sub}
    for q, at, pair in (("Vz", centre, shear), ("Vy", centre, shear), ("N", centre, shear), ("T", sub, moment),
                        ("My", sub, moment), ("Mz", sub, moment)):
        out[q] = 0.5 * (pair[0][q] + pair[1][q])
        if at == centre:      # the statics at the same two points, each in its own frame (EX-010)
            out[f"hand_{q}"] = 0.5 * sum(statics(load, axis, k_twist, element, p["x"])[q] for p in pair)
        else:
            out[f"hand_{q}"] = statics(load, axis, k_twist, element, at)[q]
    return out


def study(work: str) -> dict:
    job_dir = os.path.join(work, "jobs", "rated")
    job, point, load, names = build_job(job_dir)
    res = solve(job_dir, work)
    forces = gauss_forces(res)
    plies = read_ply_failure(res, names)
    x_of = {(p["element"], p["gauss_point"]): p["x"] for p in plies["points"]}
    axis = np.asarray(job.nodes, dtype=float)[:, :3]
    k_twist = np.loadtxt(os.path.join(job_dir, "precurvature.txt"), skiprows=2, ndmin=2)[:, 1]
    gauss = []
    for (e, k), x in sorted(x_of.items(), key=lambda kv: kv[1]):
        N, Vy, Vz, T, My, Mz = forces[e][k]
        gauss.append({"element": e, "gauss_point": k, "x": x, "N": N, "Vy": Vy, "Vz": Vz, "T": T, "My": My, "Mz": Mz,
                      **{f"hand_{q}": v for q, v in statics(load, axis, k_twist, e, x).items()}})
    root, mid = sampled(gauss, load, axis, k_twist, 0), sampled(gauss, load, axis, k_twist, N_EL // 2)
    carbon = plies["carbon"]
    hand = hand_fibre_stress(job_dir, carbon, forces[carbon["element_id"]][carbon["gauss_point"]])
    w = max(plies["worst"].values(), key=lambda r: r["exposure"])
    return {"n_el": N_EL, "element": ELEMENT, "rated": point, "load": {k: v for k, v in load.items()
                                                                       if k not in ("z", "q_y", "q_z")},
            "load_samples": {k: load[k][::10] for k in ("z", "q_y", "q_z")}, "gauss": gauss,
            "root": root, "mid": mid, "points": plies["points"], "worst": plies["worst"],
            "carbon": {**carbon, "hand_sigma_11": hand["sigma_11"], "hand_strain": hand["strain"]},
            "section": {"element": w["element_id"], "gauss_point": w["gauss_point"], "x": w["x"],
                        "points": section_points(res, w["element_id"], w["gauss_point"])},
            "materials": {str(k): v for k, v in names.items()}, "strength_stand_ins": STAND_IN_STRENGTH,
            "nodes": job.nodes[:, 0].tolist()}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """The load and the Gauss-point section forces against statics; the worst exposure at each
    Gauss point, per criterion and per material; the ply points of the worst Gauss point."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs

    fs.use()
    import matplotlib.pyplot as plt

    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    g = s["gauss"]
    x = np.array([r["x"] for r in g])
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    ls = s["load_samples"]
    ax = axes[0]
    fs.reference(ax, ls["z"], np.array(ls["q_z"]) / 1e3, color=fs.colour("", 0), label="flap, q_Z")
    fs.reference(ax, ls["z"], -np.array(ls["q_y"]) / 1e3, color=fs.colour("", 1), label="edge, -q_Y")
    ax.set(xlabel="span z (m)", ylabel="load per length (kN/m)")
    fs.panel_title(ax, "Rated-wind load", f"c r^{s['load']['n']:.3f}, fitted to the published thrust and blade moment")
    ax.legend(loc="upper left")
    for ax, keys, unit, scale, title in ((axes[1], (("Vz", "flap shear V_z"), ("Vy", "edge shear V_y")), "kN", 1e-3,
                                          "Shear forces"),
                                         (axes[2], (("My", "flap moment M_y"), ("Mz", "edge moment M_z")), "MN m", 1e-6,
                                          "Bending moments")):
        for j, (k, label) in enumerate(keys):
            c = fs.colour("", j)
            fs.gauss(ax, x, np.array([r[k] for r in g]) * scale, color=c, label=f"{label}, Gauss point")
            fs.analytic(ax, x, np.array([r[f"hand_{k}"] for r in g]) * scale, color=c,
                        label=f"{label}, statics of the load")
        ax.set(xlabel="span z (m)", ylabel=unit)
        fs.panel_title(ax, title, f"{s['n_el']} curved Timoshenko elements, 16 Gauss points each")
        ax.legend(loc="upper right", fontsize=6.5)
    fig.tight_layout()
    fs.save(fig, os.path.join(out_dir, "figures", "forces.png"))

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    pts = s["points"]
    xp = np.array([p["x"] for p in pts])
    ax = axes[0]
    for j, c in enumerate(CRITERIA):
        fs.gauss(ax, xp, [p[c] for p in pts], color=fs.colour("", j), label=NAMES[c])
    ax.axhline(1.0, color=fs.INK, lw=0.8, ls=":")
    ax.set(xlabel="span z (m)", ylabel="largest exposure over the section")
    fs.panel_title(ax, "Per criterion", "every ply of every wall, at each Gauss point")
    ax.legend(loc="upper left")
    ax = axes[1]
    mats = sorted({m for p in pts for m in p["material"]})
    for j, m in enumerate(mats):
        fs.gauss(ax, xp, [p["material"].get(m, np.nan) for p in pts], color=fs.colour("", j), label=m)
    ax.axhline(1.0, color=fs.INK, lw=0.8, ls=":")
    ax.set(xlabel="span z (m)", ylabel="largest exposure, any criterion")
    fs.panel_title(ax, "Per material", "the windIO materials")
    ax.legend(loc="upper left", fontsize=6.5)
    ax = axes[2]
    sp = np.array(s["section"]["points"])
    sc = ax.scatter(sp[:, 0], sp[:, 1], c=sp[:, 2], s=4, cmap="viridis")
    fig.colorbar(sc, ax=ax, label="exposure, any criterion")
    ax.set_aspect("equal")
    ax.set(xlabel="y (m), edgewise", ylabel="z (m), flapwise")
    fs.panel_title(ax, f"Ply points at z = {s['section']['x']:.1f} m", "the Gauss point with the largest exposure")
    fig.tight_layout()
    fs.save(fig, os.path.join(out_dir, "figures", "exposure.png"))


# --------------------------------------------------------------------------- checks
def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    r, m, c = s["root"], s["mid"], s["carbon"]
    st = "statics of the applied load, in the section frame"
    return [
        Check(f"Flap shear at the root element's centre (z = {r['x_shear']:.2f} m)", r["Vz"], r["hand_Vz"], 0.005, st,
              "kN", 1e-3, 4),
        Check(f"Edge shear at the root element's centre (z = {r['x_shear']:.2f} m)", r["Vy"], r["hand_Vy"], 0.005, st,
              "kN", 1e-3, 4),
        Check(f"Flap moment near the root (z = {r['x_moment']:.2f} m)", r["My"], r["hand_My"], 0.005, st, "MN m",
              1e-6, 4),
        Check(f"Edge moment near the root (z = {r['x_moment']:.2f} m)", r["Mz"], r["hand_Mz"], 0.005, st, "MN m",
              1e-6, 4),
        Check(f"Torsion near the root, from the prebent axis (z = {r['x_moment']:.2f} m)", r["T"], r["hand_T"], 0.01,
              st, "kN m", 1e-3, 4),
        Check(f"Flap moment at mid-span (z = {m['x_moment']:.2f} m)", m["My"], m["hand_My"], 0.005, st, "MN m", 1e-6,
              4),
        Check(f"Fibre stress of the most-stressed carbon ply (z = {c['x']:.2f} m)", c["sigma_11"], c["hand_sigma_11"],
              0.02, "hand calculation: classical laminated-beam theory", "MPa", 1e-6, 4),
    ]


def main(plot: bool = True, work_dir: str = HERE, out_dir: str = HERE) -> dict:
    logging.disable(logging.WARNING)
    try:
        summary = study(work_dir)
    finally:
        logging.disable(logging.NOTSET)
    record(summary, checks(summary))
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        # the section's ply points feed the figure only
        json.dump({**summary, "section": {k: v for k, v in summary["section"].items() if k != "points"}}, f, indent=1)
    if plot:
        figures(summary, out_dir)
    return summary


if __name__ == "__main__":
    s = main()
    for c, w in s["worst"].items():
        print(f"{NAMES[c]:>15}: largest exposure {w['exposure']:.3f} at z = {w['x']:.1f} m, {w['material']}, "
              f"wall {w['wall_id']}, ply {w['ply']}")
    enforce(s)
