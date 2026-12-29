"""The tapered box: geometry along the span, the solid's node map and the beams' jobs.

The box keeps its width and wall thickness while its depth falls linearly from ``DEPTH``
at the root to ``case.taper * DEPTH`` at the tip (the flanges move apart less towards the
tip, as a blade's spar caps do). The 2D section mesh is the same at every ``x``; a node at
section height ``z`` moves to ``map_z(z, h)``: the flanges and the mitred corners shift
rigidly with their flange, the web nodes between them are stretched linearly, so every wall
keeps its thickness and every node its material point.

The beams are thin-walled models with one section per element (the box at the element's
mid-length depth) and, in ``section_taper.txt``, the taper (Resal) coupling of its walls
(``thin_walled.taper.section_taper`` between the box at the element's two ends). A model with
``shape`` gets a ``[Section_Taper_GBT]`` row per element instead, which names the boxes at the
element's ends and at its neighbours' middles, so taper also loads the distortional modes. 1d-fem
turns each element's GBT bases to continue its neighbour's (``align_gbt_sections``); the
turns are captured here so that each element's amplitudes are read in its own section's
fields.
"""

from __future__ import annotations

import csv
import logging
import os
import shutil
from dataclasses import replace
from typing import Dict, Optional

import numpy as np

import beams as B
import cases as C

import thin_walled_jobs as common  # noqa: E402  (path set by cases)


def depth(case: C.Case, x) -> np.ndarray:
    """Box depth (midline) at ``x``."""
    return C.DEPTH * (1.0 + (case.taper - 1.0) * np.asarray(x, dtype=float) / case.length)


def map_z(z, h: float) -> np.ndarray:
    """Section height of a node at root height ``z`` in the box of depth ``h``."""
    z = np.asarray(z, dtype=float)
    inner = C.DEPTH / 2 - C.THICK
    return np.where(np.abs(z) <= inner, z * (h / 2 - C.THICK) / inner, z + np.sign(z) * (h - C.DEPTH) / 2)


_MESH_AT: Dict[tuple, object] = {}


def mesh_at(kind: str, h: float):
    """The 2D section mesh of the box of depth ``h`` (same nodes and elements, moved)."""
    key = (kind, round(float(h), 12))
    if key not in _MESH_AT:
        m = C.box_mesh(kind)
        nodes = m.nodes.copy()
        nodes[:, 1] = map_z(nodes[:, 1], h)
        _MESH_AT[key] = replace(m, nodes=nodes)
    return _MESH_AT[key]


def section_at(kind: str, h: float, n_sub: Optional[int] = None):
    """The thin-walled ``SectionSpec`` of the box of depth ``h``."""
    sec = C.box_section(kind)
    pts = {p: (y, float(np.sign(z)) * h / 2) for p, (y, z) in sec.points.items()}
    return replace(sec, points=pts, n_sub=sec.n_sub if n_sub is None else n_sub)


def measures_at(kind: str, h: float):
    """``(Functionals, MidlinePoints, omega)`` of the box of depth ``h``."""
    m = mesh_at(kind, h)
    pts = C.midline_points(m, section_at(kind, h))
    om = C.torsional_warping(m, pts)
    return C.Functionals(pts, om), pts, om


# --------------------------------------------------------------------------- beams
_ALIGN: Dict[int, dict] = {}


def _capture_alignment() -> None:
    """Keep the turns 1d-fem gives each element's GBT bases (``align_gbt_sections``)."""
    from onedfem.pre_processing import section_job as sj

    if getattr(sj.align_gbt_sections, "_captured", False):
        return
    original = sj.align_gbt_sections

    def align(per_element, connectivity, gbt_elements=None):
        out, info = original(per_element, connectivity, gbt_elements)
        _ALIGN.clear()
        _ALIGN.update(info)
        return out, info

    align._captured = True  # type: ignore[attr-defined]
    sj.align_gbt_sections = align


def write_and_run(case: C.Case, model: B.Model, work: str):
    """Run the tapered job; return the nodal solution, the flange rows and the GBT turns."""
    from anisotropic_section_model.thin_walled.taper import section_taper
    from onedfem.pre_processing.parsing.section_taper_parser import format_section_taper_file
    from onedfem.workflow_orchestrator.run_job import process_job

    _capture_alignment()
    B.share_thin_modes()
    kind, n_el = case.section, B.n_elements(case)
    xn = np.linspace(0.0, case.length, n_el + 1)
    spec = common.CantileverSpec(case.length, n_el, model.element, section_at(kind, C.DEPTH, model.n_sub),
                                 tip_load=B._tip_load(case.tip), modes=model.modes,
                                 shear_modes=model.shear_modes, warping=1 if model.element == B.BENS else 0)
    name = f"{case.name}_{model.key}"
    jd = os.path.join(work, "jobs", name)
    common.write_job(jd, spec)
    # section e + 1 is element e's; a model with ``shape`` also names the boxes at the element ends
    x_sec = 0.5 * (xn[:-1] + xn[1:])
    if model.shape:
        x_sec = np.concatenate([x_sec, xn])
    geo = ["[Section_Point]", "[section_id] [point_id] [y] [z]"]
    walls = ["[Section_Wall]", "[section_id] [wall_id] [point_start] [point_end] [laminate_id]"]
    for e, x in enumerate(x_sec):
        sec = section_at(kind, float(depth(case, x)), model.n_sub)
        geo += [f"{e + 1} {p} {y:.15g} {z:.15g}" for p, (y, z) in sec.points.items()]
        walls += [f"{e + 1} {wid} {a} {b} {lid}" for wid, a, b, lid in sec.walls]
    with open(os.path.join(jd, "section_geometry.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(geo + walls) + "\n[Section_Mesh]\n[section_id] [n_sub]\n"
                + "".join(f"{e + 1} {model.n_sub}\n" for e in range(len(x_sec))))
    cols, extra = "[element_id] [section_id]", ""
    if model.modes or model.shear_modes:
        cols += " [modes] [shear_modes]"
        extra = f" {model.modes} {model.shear_modes}"
    with open(os.path.join(jd, "element_section.txt"), "w", encoding="utf-8") as f:
        f.write(f"[Element_Section]\n{cols}\n" + "".join(f"{e} {e + 1}{extra}\n" for e in range(n_el)))

    def geom(x):
        tw = common.build_analysis(section_at(kind, float(depth(case, x)), model.n_sub))
        return tw.section, tw.laminates

    tapers, shapes = {}, {}
    for e in range(n_el):
        if model.shape:                               # at the beam's ends the last box stands in
            ends = n_el + 1 + e
            before, after = (e if e > 0 else ends), (e + 2 if e < n_el - 1 else ends + 1)
            shapes[e] = ((before, ends, ends + 1, after), 0.5 * float(xn[e + 1] - xn[e]))
            continue
        (g1, lam), (g2, _) = geom(xn[e]), geom(xn[e + 1])
        tapers[e] = section_taper(g1, g2, lam, float(xn[e + 1] - xn[e]))
    with open(os.path.join(jd, "section_taper.txt"), "w", encoding="utf-8") as f:
        f.write(format_section_taper_file(tapers, tapers_gbt=shapes))
    ne = B.n_extra(model, kind)
    dofs = common.STANDARD_DOFS + [f"Q{k}" for k in range(1, ne + 1)]
    with open(os.path.join(jd, "prescribed_displacement.txt"), "w", encoding="utf-8") as f:
        f.write("[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n")
        f.writelines(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(dofs))
    if case.stations:
        with open(os.path.join(jd, "stress_stations.txt"), "w", encoding="utf-8") as f:
            f.write("[Stress_Station]\n[x]\n")
            for s in case.stations:
                e = min(int(s * n_el), n_el - 1)
                f.write(f"{(e + 0.5) * case.length / n_el:.9g}\n")
            f.write("[Wall_Points]\ngauss\n")
    res = common.results_dir(os.path.join(work, "results", name))
    logging.getLogger().setLevel(logging.WARNING)
    _ALIGN.clear()
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    turns = {int(e): (np.asarray(v["Rw"]), np.asarray(v["Rm"])) for e, v in _ALIGN.items()}
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    out = U.reshape(n_el + 1, -1)
    ws = os.path.join(res, "secondary_results", "wall_stresses", "wall_stresses.csv")
    flange = []
    if case.stations and os.path.isfile(ws):
        with open(ws, newline="", encoding="utf-8") as f:
            flange = [r for r in csv.DictReader(f) if int(r["wall_id"]) == C.TOP_FLANGE and r["mode"] == ""]
    shutil.rmtree(res, ignore_errors=True)
    return out, flange, turns


def _raw(U_e: np.ndarray, turn, p: int, m: int) -> np.ndarray:
    """Element nodal rows in the element's own (unturned) section fields: the turned fields
    are ``R phi`` (rows), so the raw amplitudes are ``R^T`` times the turned ones."""
    if turn is None:
        return U_e
    Rw, Rm = turn
    out = U_e.copy()
    for r in range(out.shape[0]):
        if p:
            out[r, 6:6 + p] = Rw.T @ U_e[r, 6:6 + p]
        if m:
            a = U_e[r, 6 + p::2][:m]
            da = U_e[r, 7 + p::2][:m]
            out[r, 6 + p::2][:m] = Rm.T @ a
            out[r, 7 + p::2][:m] = Rm.T @ da
    return out


def run_model(case: C.Case, model: B.Model, work: str) -> Optional[Dict]:
    if model.section == "2d":
        return None                                   # tapered 2D sections are not built here
    U, flange, turns = write_and_run(case, model, work)
    n_el = U.shape[0] - 1
    xn = np.linspace(0.0, case.length, n_el + 1)
    span: Dict[str, list] = {k: [] for k in ("x", "theta", "dtheta", "psi", "chi", "w")}
    nodes: Dict[str, list] = {k: [] for k in ("x", "theta", "psi", "chi")}
    for e in range(n_el):
        h = float(depth(case, 0.5 * (xn[e] + xn[e + 1])))
        fun, pts, om = measures_at(case.section, h)
        smap = B.SectionMap(model, pts, om, case.section, spec=section_at(case.section, h, model.n_sub))
        Ue = _raw(U[e:e + 2], turns.get(e), smap.p, smap.m)
        part = B.span_quantities(fun, smap, Ue, xn[e:e + 2])
        for k in span:
            span[k] += part[k]
        nq = B.nodal_quantities(fun, smap, Ue, xn[e:e + 2])
        first = 0 if e == 0 else 1                    # node e comes from element e - 1
        for k in nodes:
            nodes[k] += nq[k][first:]
    return {"model": model.key, "label": model.label, "span": span, "nodes": nodes,
            "flange": B.flange_rows(flange)}
