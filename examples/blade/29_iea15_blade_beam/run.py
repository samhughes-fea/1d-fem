"""The IEA Wind 15 MW blade as a beam, built ply by ply from its windIO file.

Run from the repository root::

    python examples/blade/29_iea15_blade_beam/run.py

The blade's windIO file (blade database, catalogue key ``iea15``) goes through the suite:
implicit-geometry-kernel lofts the blade and places every windIO layer on it as a layer
extent, plybook turns the windIO materials and layers into a ply book, and
``blade_beam_job(..., laminate_for=book.laminate, layers_for=...)`` cuts one thin-walled
section per element, each wall segment with the stack of the layers that reach it
(anisotropic-section-model's ``segment_laminates``). The eigen job gives the blade's modes.

The reference is the same file's own beam properties, ``structure.elastic_properties``:
the 6 x 6 stiffness and the inertia tables that the windIO file publishes at 26 stations
(chord frame, about the pitch axis). The example compares

- the sections, element by element, with those tables (mass per length, the two principal
  bending stiffnesses and the torsional stiffness, each independent of the reference
  point and frame);
- the blade's mass and its first flap and edge frequencies with a 1d-fem beam on the
  published tables themselves (``section_matrix.txt``, turned by the twist), on the same
  nodes, so the difference is the sections alone.

The definition report's Table 2-1 (65,250 kg, 0.555 and 0.642 Hz) is shown for context
only: the published tables of this windIO file add up to 66.9 t, so they describe a later
blade than the report's.

Writes the jobs to ``jobs/`` and results to ``results/`` (not tracked), and
``summary.json`` next to this file, with the figures in ``figures/``.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import sys
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from private_data import PrivateDataUnavailable, catalogue_input  # noqa: E402
from checks import Check, enforce, record  # noqa: E402

BLADE = "iea15"     # the reference design's key in the blade database's catalogue
try:
    WINDIO = catalogue_input(BLADE, "windio")
except PrivateDataUnavailable as exc:  # the blade lives in the blade database
    if __name__ != "__main__":
        raise
    print(f"Skipped: {exc}")
    sys.exit(0)

N_EL = 80
MESHES = (10, 20, 40, 80)
N_MODES = 6
ELEMENT = "LinearTimoshenkoBeamElement3D"
EIGEN = "[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = {n}\n"
# An eigen job writes every mode's ply stresses at every element by default; this example
# needs only the modes, so an empty station list switches the stress files off.
NO_STRESSES = "# no stress stations: the example reads only the modes\n[Stress_Station]\n[x]\n"


# --------------------------------------------------------------------------- the blade
def blade():
    """``(doc, geometry, extents, book)`` of the windIO file."""
    from implicit_geometry_kernel.blade.windio_blade import (blade_from_windio, layer_extents_from_windio,
                                                             read_windio_document)
    from plybook.windio import book_from_windio

    doc = read_windio_document(str(WINDIO))
    geo = blade_from_windio(doc)
    extents, skipped = layer_extents_from_windio(doc, geo)
    if skipped:
        raise RuntimeError(f"the kernel placed no extent for windIO layers {skipped}")
    book = book_from_windio(doc["materials"], doc["components"]["blade"]["structure"]["layers"])
    return doc, geo, extents, book


def binder(book) -> Tuple[Callable, Dict[str, list]]:
    """``laminate_for(keys, thicknesses, z)`` for ``blade_beam_job``, and a log of the stand-ins.

    In three short span ranges the kernel builds walls that no windIO layer reaches
    (implicit-geometry-kernel#281): the shear webs and the skin bays between them from
    11.65 m to 11.94 m (the web layers start at 11.94 m), the suction-side skin bay
    between the webs from 23.88 m to about 24.7 m, and the webs from 109.84 m (where the
    web layers end) to 114.2 m. Such a segment keeps its wall label and the kernel's wall
    thickness, and takes a stand-in ply at that thickness: a web the web's skin ply
    (``web0_skinLE``), a skin the outer skin ply (``Shell_skin``). Any other key the book
    lacks is an error.
    """
    stand_ins: Dict[str, list] = {}

    def laminate_for(keys, thicknesses, z):
        out = []
        for k in keys:
            if k in book:
                out.append(k)
            elif k.startswith("shear_web_") and k[-1].isdigit():
                out.append(f"web{k[-1]}_skinLE")
                stand_ins.setdefault(k, []).append(round(float(z), 3))
            elif k.startswith("skin_"):
                out.append("Shell_skin")
                stand_ins.setdefault(k, []).append(round(float(z), 3))
            else:
                raise KeyError(f"segment layer {k!r} at z = {z:g} m is not in the ply book")
        return book.laminate(out, thicknesses, z)

    return laminate_for, stand_ins


def layered_job(job_dir: str, geo, extents, laminate_for, n: int):
    from implicit_geometry_kernel.blade import cut_layer_assignment
    from onedfem.interfaces.blade.blade_beam_job import blade_beam_job

    job = blade_beam_job(job_dir, geo, {}, n, element_type=ELEMENT, taper=False, laminate_for=laminate_for,
                         layers_for=lambda cut: cut_layer_assignment(cut, geo, extents),
                         settings=EIGEN.format(n=N_MODES))
    with open(os.path.join(job_dir, "stress_stations.txt"), "w", encoding="utf-8") as f:
        f.write(NO_STRESSES)
    return job


# --------------------------------------------------------------------------- the published tables
def published(doc) -> dict:
    """The windIO file's beam properties, by span fraction (BeamDyn frame, chord axes)."""
    ep = doc["components"]["blade"]["structure"]["elastic_properties"]
    k, m = ep["stiffness_matrix"], ep["inertia_matrix"]
    return {"grid_K": np.asarray(k["grid"], float), "grid_M": np.asarray(m["grid"], float),
            "K": {f"K{i}{j}": np.asarray(k[f"K{i}{j}"], float) for i in range(1, 7) for j in range(i, 7)},
            "M": {q: np.asarray(m[q], float) for q in ("mass", "cm_x", "cm_y", "i_edge", "i_flap", "i_plr", "i_cp")}}


def table_K(pub: dict, s: float) -> np.ndarray:
    K = np.zeros((6, 6))
    for i in range(6):
        for j in range(i, 6):
            K[i, j] = K[j, i] = np.interp(s, pub["grid_K"], pub["K"][f"K{i + 1}{j + 1}"])
    return K


def table_M(pub: dict, s: float) -> np.ndarray:
    """BeamDyn's 6 x 6 mass from the windIO inertia table (``i_edge`` = int rho Y^2, chordwise)."""
    v = {q: float(np.interp(s, pub["grid_M"], a)) for q, a in pub["M"].items()}
    m, xc, yc = v["mass"], v["cm_x"], v["cm_y"]
    return np.array([[m, 0, 0, 0, 0, -m * yc], [0, m, 0, 0, 0, m * xc], [0, 0, m, m * yc, -m * xc, 0],
                     [0, 0, m * yc, v["i_edge"], -v["i_cp"], 0], [0, 0, -m * xc, -v["i_cp"], v["i_flap"], 0],
                     [-m * yc, m * xc, 0, 0, 0, v["i_plr"]]])


def turn(theta: float) -> np.ndarray:
    """Rotation of a BeamDyn 6 x 6 about the span by ``theta`` (shear and bending pairs)."""
    c, s = np.cos(theta), np.sin(theta)
    R = np.eye(6)
    R[np.ix_([0, 1], [0, 1])] = R[np.ix_([3, 4], [3, 4])] = [[c, -s], [s, c]]
    return R


def table_job(job_dir: str, layered, geo, pub: dict, length: float) -> None:
    """The layered job with each element's section replaced by the published tables at its mid-span.

    The tables are in the chord frame; the job's cuts are turned by the twist, so each table
    is turned by the cut's twist into the blade frame B (BeamDyn's X flapwise, Y edgewise).
    """
    from onedfem.pre_processing.parsing.section_matrix_parser import format_section_matrix_file

    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    shutil.copytree(layered.job_dir, job_dir)
    for name in ("section_geometry.txt", "laminate.txt", "section_taper.txt"):
        p = os.path.join(job_dir, name)
        if os.path.exists(p):
            os.remove(p)
    secs = {}
    for e, z in enumerate(layered.z_cut):
        s = z / length
        T = turn(np.radians(geo.section_at(float(z)).twist))   # the cut's own turn (minus the nose-up twist)
        secs[e + 1] = ("beamdyn", T @ table_K(pub, s) @ T.T, T @ table_M(pub, s) @ T.T)
    with open(os.path.join(job_dir, "section_matrix.txt"), "w", encoding="utf-8") as f:
        f.write(format_section_matrix_file(secs))


# --------------------------------------------------------------------------- solving
def run(job_dir: str, work: str) -> Tuple[np.ndarray, np.ndarray]:
    """Run an eigen job; return the frequencies (Hz) and mode shapes ``(n_nodes, 6, n_modes)``."""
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
    f = np.loadtxt(os.path.join(out, f"{name}_frequencies.txt"))
    modes = np.loadtxt(os.path.join(out, f"{name}_mode_shapes.txt"))
    return f, modes.reshape(-1, 6, modes.shape[1])


def first_flap_edge(f: np.ndarray, modes: np.ndarray) -> Dict[str, int]:
    """Indices of the first flap and first edge mode: the larger tip motion, job ``Z`` (flap) or ``Y`` (edge)."""
    flap = [k for k in range(f.size) if abs(modes[-1, 2, k]) > abs(modes[-1, 1, k])]
    edge = [k for k in range(f.size) if abs(modes[-1, 1, k]) > abs(modes[-1, 2, k])]
    return {"flap": flap[0], "edge": edge[0]}


# --------------------------------------------------------------------------- section properties
def invariants(K: np.ndarray, bending: List[int], torsion: int) -> Tuple[float, float, float]:
    """Smaller and larger principal bending stiffness and the torsional stiffness under pure moments.

    From the compliance, so they do not depend on the reference point or the frame.
    """
    C = np.linalg.inv(K)
    ei = np.sort(1.0 / np.linalg.eigvalsh(C[np.ix_(bending, bending)]))
    return float(ei[0]), float(ei[1]), float(1.0 / C[torsion, torsion])


def section_rows(layered, pub: dict, length: float) -> List[dict]:
    """Per element: the layered section's mass and stiffnesses, and the published tables' at its cut."""
    from onedfem.pre_processing.parsing.laminate_parser import parse_laminate_file
    from onedfem.pre_processing.parsing.section_geometry_parser import parse_section_geometry_file
    from onedfem.sections import section_import

    ThinWalledSectionAnalysis = section_import("thin_walled.section_analysis", "ThinWalledSectionAnalysis")
    lams = parse_laminate_file(os.path.join(layered.job_dir, "laminate.txt"))
    secs = parse_section_geometry_file(os.path.join(layered.job_dir, "section_geometry.txt"), lams.keys())
    rows = []
    for e, z in enumerate(layered.z_cut):
        a = ThinWalledSectionAnalysis(secs[e + 1], lams)
        lo, hi, gj = invariants(a.stiffness, [1, 2], 5)          # engine order [eps, k_y, k_z, g_xy, g_xz, phi]
        s = float(z / length)
        plo, phi, pgj = invariants(table_K(pub, s), [3, 4], 5)   # BeamDyn order [g_x, g_y, eps, k_x, k_y, k_z]
        rows.append({"z": float(z), "m": float(a.mass_properties["m"]), "EI_min": lo, "EI_max": hi, "GJ": gj,
                     "m_pub": float(np.interp(s, pub["grid_M"], pub["M"]["mass"])),
                     "EI_min_pub": plo, "EI_max_pub": phi, "GJ_pub": pgj})
    return rows


def published_stations(pub: dict, length: float) -> List[dict]:
    out = []
    for k, s in enumerate(pub["grid_K"]):
        lo, hi, gj = invariants(table_K(pub, s), [3, 4], 5)
        out.append({"z": float(s * length), "m": float(np.interp(s, pub["grid_M"], pub["M"]["mass"])),
                    "EI_min": lo, "EI_max": hi, "GJ": gj})
    return out


def report_values() -> Dict[str, float]:
    """The definition report's Table 2-1, as the blade database records it (context only)."""
    import yaml

    path = Path(WINDIO).parent / "reference_results" / "reference_results.yaml"
    rows = yaml.safe_load(path.read_text(encoding="utf-8"))["results"]
    want = ("blade_mass", "frequency_1st_flap", "frequency_1st_edge")
    return {r["quantity"]: float(r["value"]) for r in rows if r.get("quantity") in want}


# --------------------------------------------------------------------------- the study
def study(work: str) -> dict:
    doc, geo, extents, book = blade()
    length = float(geo.stations[-1].z - geo.stations[0].z)
    pub = published(doc)
    laminate_for, stand_ins = binder(book)
    jobs = os.path.join(work, "jobs")
    results = {}
    layered40 = None
    for n in MESHES:
        job = layered_job(os.path.join(jobs, f"layered_{n}"), geo, extents, laminate_for, n)
        table_job(os.path.join(jobs, f"tables_{n}"), job, geo, pub, length)
        f_l, m_l = run(job.job_dir, work)
        f_t, m_t = run(os.path.join(jobs, f"tables_{n}"), work)
        il, it = first_flap_edge(f_l, m_l), first_flap_edge(f_t, m_t)
        results[n] = {"layered": f_l.tolist(), "tables": f_t.tolist(), "index_layered": il, "index_tables": it,
                      "flap": [float(f_l[il["flap"]]), float(f_t[it["flap"]])],
                      "edge": [float(f_l[il["edge"]]), float(f_t[it["edge"]])]}
        if n == N_EL:
            layered40, modes = job, {"layered": m_l, "tables": m_t, "il": il, "it": it}
    rows = section_rows(layered40, pub, length)
    dz = np.diff(layered40.z)
    mass = float(sum(r["m"] * L for r, L in zip(rows, dz)))
    mass_tables = float(sum(r["m_pub"] * L for r, L in zip(rows, dz)))
    st = published_stations(pub, length)
    mass_stations = float(np.trapezoid([p["m"] for p in st], [p["z"] for p in st]))
    shapes = {}
    for key, k_l, k_t in (("flap", modes["il"]["flap"], modes["it"]["flap"]),
                          ("edge", modes["il"]["edge"], modes["it"]["edge"])):
        comp = 2 if key == "flap" else 1
        a, b = modes["layered"][:, :, k_l], modes["tables"][:, :, k_t]
        a, b = a / a[-1, comp], b / b[-1, comp]       # unit tip motion in the mode's own direction
        shapes[key] = {"layered": a.tolist(), "tables": b.tolist(), "component": comp}
    return {"n_el": N_EL, "length": length, "nodes": layered40.z.tolist(), "meshes": list(MESHES),
            "results": {str(n): r for n, r in results.items()}, "sections": rows, "published_stations": st,
            "mass": mass, "mass_tables": mass_tables, "mass_published_stations": mass_stations,
            "report": report_values(), "shapes": shapes,
            "stand_ins": {k: sorted(set(v)) for k, v in stand_ins.items()}}


# --------------------------------------------------------------------------- figures
def figures(s: dict, out_dir: str) -> None:
    """Section properties (element values as squares, published stations as diamonds), the
    modes (each element's shape functions, nodal values as triangles) and the mesh study."""
    from onedfem.post_processing.graphical_visualisers import figure_style as fs
    from onedfem.post_processing.graphical_visualisers.beam_field_sampling import beam_curve

    fs.use()
    import matplotlib.pyplot as plt

    rows, st = s["sections"], s["published_stations"]
    z = np.array([r["z"] for r in rows])
    zp = np.array([p["z"] for p in st])
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    for ax, keys, title, unit in ((axes[0], ("m",), "Mass per length", "kg/m"),
                                  (axes[1], ("EI_min", "EI_max"), "Principal bending stiffness", "N m²"),
                                  (axes[2], ("GJ",), "Torsional stiffness", "N m²")):
        for j, key in enumerate(keys):
            c = fs.colour("", j)
            name = {"m": "", "EI_min": "smaller ", "EI_max": "larger "}.get(key, "")
            ax.plot(z, [r[key] for r in rows], "s", ls="none", color=c, mfc=c, mec=c, ms=4.0,
                    label=f"{name}layered section (element value)")
            fs.reference(ax, zp, [p[key] for p in st], color=c, label=f"{name}windIO elastic properties")
        ax.set_yscale("log")
        ax.set(xlabel="span z (m)", ylabel=unit)
        fs.panel_title(ax, title, "independent of reference point and frame")
        ax.legend(loc="lower left", fontsize=6.5)
    fig.tight_layout()
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    fs.save(fig, os.path.join(out_dir, "figures", "sections.png"))

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    x = np.array(s["nodes"])
    for ax, key in ((axes[0], "flap"), (axes[1], "edge")):
        sh = s["shapes"][key]
        for j, (src, label) in enumerate((("layered", "layered sections"), ("tables", "published tables"))):
            c = fs.colour("", j)
            U = np.array(sh[src])
            xs, v = beam_curve(x, U, sh["component"], ELEMENT)
            f = s["results"][str(s["n_el"])][key][j]
            fs.field(ax, xs, v, color=c, label=f"{label}, {f:.4f} Hz")
            fs.nodal(ax, x[::8], U[::8, sh["component"]], color=c)
        ax.set(xlabel="span z (m)", ylabel=f"{key} deflection (tip = 1)")
        fs.panel_title(ax, f"First {key} mode", f"{s['n_el']} Timoshenko elements; nodal value every 8th node")
        ax.legend(loc="upper left")
    ax = axes[2]
    n = np.array(s["meshes"], float)
    for j, key in enumerate(("flap", "edge")):
        for i, (src, mk) in enumerate((("layered", "o"), ("tables", "s"))):
            fs.solves(ax, n, [s["results"][str(int(k))][key][i] for k in n], color=fs.colour("", j), marker=mk,
                      label=f"{key} 1, {src}")
    rep = s["report"]
    ax.axhline(rep["frequency_1st_flap"], color=fs.colour("", 0), lw=0.8, ls=":",
               label="flap 1, report Table 2-1 (earlier blade)")
    ax.axhline(rep["frequency_1st_edge"], color=fs.colour("", 1), lw=0.8, ls=":",
               label="edge 1, report Table 2-1 (earlier blade)")
    ax.set(xlabel="elements", ylabel="frequency (Hz)", xticks=n)
    fs.panel_title(ax, "Mesh study", "one eigen job per mesh")
    ax.legend(loc="center right", fontsize=6.5)
    fig.tight_layout()
    fs.save(fig, os.path.join(out_dir, "figures", "modes.png"))


# --------------------------------------------------------------------------- checks
def checks(s: dict) -> list:
    """The example's checks against its references (V19)."""
    r = s["results"][str(s["n_el"])]
    root = s["sections"][0]
    src = "IEA 15 MW windIO elastic properties"
    beam = "1d-fem beam on the IEA 15 MW windIO elastic properties"
    coarse = s["results"][str(s["meshes"][-2])]
    return [
        Check("Root section mass per length", root["m"], root["m_pub"], 0.01, src, "kg/m", 1, 4),
        Check("Root section smaller principal EI", root["EI_min"], root["EI_min_pub"], 0.01, src, "GN m²", 1e-9, 4),
        Check("Root section GJ", root["GJ"], root["GJ_pub"], 0.01, src, "GN m²", 1e-9, 4),
        Check("Blade mass", s["mass"], s["mass_tables"], 0.015, src, "t", 1e-3, 4),
        Check("First flap frequency", r["flap"][0], r["flap"][1], 0.02, beam, "Hz", 1, 4),
        Check("First edge frequency", r["edge"][0], r["edge"][1], 0.02, beam, "Hz", 1, 4),
        Check(f"First flap frequency, {s['meshes'][-2]} against {s['n_el']} elements", coarse["flap"][0],
              r["flap"][0], 0.005, "the same blade on the finer mesh", "Hz", 1, 4),
    ]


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
    r = s["results"][str(s["n_el"])]
    print(f"blade mass {s['mass']:.0f} kg; published tables {s['mass_tables']:.0f} kg; report {s['report']['blade_mass']:.0f} kg")
    print(f"flap 1 {r['flap'][0]:.4f} Hz (tables {r['flap'][1]:.4f}); edge 1 {r['edge'][0]:.4f} Hz (tables {r['edge'][1]:.4f})")
    print("stand-in web segments:", s["stand_ins"])
    enforce(s)
