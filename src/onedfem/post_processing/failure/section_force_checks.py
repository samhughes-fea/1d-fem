# post_processing/failure/section_force_checks.py
"""Ply checks under section forces given from outside the job, and their envelope.

With ``section_forces.txt`` (``pre_processing/parsing/section_forces_parser.py``) and
``ply_strength.txt`` in the job, every row's forces are applied to the section of its element
and the plies checked by the section provider's ``SectionStrength``: the four criteria of
``ply_failure`` at sampling points over the section (thin-walled: ``points_per_wall`` along
every wall and the bottom and top of every ply; 2D: every quadrature point). Each section is
solved once for six unit forces, so a load case costs a matrix product and the criteria.

Two files go to ``secondary_results/section_force_checks/``:

- ``section_force_checks.csv``: for every row and criterion (and ``exposure``, the largest of
  them), the most exposed point: exposure, margin, mode, wall, ply, height through the wall
  ``n``, position ``(y, z)`` in the section, 2D element and material;
- ``section_force_envelope.csv``: for every element and station ``x`` and criterion, the
  largest exposure over all load cases, the load case that sets it and where.

The exposure ``f`` scales with the load, the reserve factor is ``1 / f`` and the margin
``1 / f - 1`` (negative: failed). Table sections (``section_matrix.txt``) have no plies and
cannot be checked.

Layup sensitivities
-------------------
With ``layup_sensitivity.txt`` in the job too, its ``[Layup_Parameter]`` rows get the
derivatives of the critical exposures (``write_section_force_sensitivity``). The forces of
``section_forces.txt`` are given, so they do not change with the layup: the derivative is
the section provider's ``SectionStrength.derivative`` alone (ply stresses at fixed forces
times the criterion's stress gradient), exact for the smooth criteria (maximum stress,
Tsai-Wu) and their envelope ``exposure``. Two more files go to the same folder:

- ``section_force_sensitivity.csv``: for every row, criterion and parameter, the critical
  point's exposure, its derivative (per degree or per metre), the margin's derivative and
  ``near_tie``;
- ``section_force_envelope_sensitivity.csv``: the same for the envelope over load cases, the
  governing case's derivative.

``near_tie`` is true where the maximum is about to move (to another point, criterion,
max-stress component or load case, within a relative ``1e-3``): there the derivative is
one-sided, so a sizing step should not trust it far.

Public API
----------
CHECK_COLUMNS, ENVELOPE_COLUMNS, SENSITIVITY_COLUMNS, ENVELOPE_SENSITIVITY_COLUMNS,
section_strength_checks, write_section_force_checks, write_section_force_sensitivity.
"""

from __future__ import annotations

import csv
import os
from typing import Dict, Mapping, Optional, Sequence


from onedfem.sections import section_import, section_module

CHECK_COLUMNS = ("load_case", "element_id", "x", "criterion", "exposure", "margin", "mode", "wall_id", "ply", "n",
                 "y", "z", "section_element", "material_id")
ENVELOPE_COLUMNS = ("element_id", "x", "criterion", "exposure", "margin", "mode", "load_case", "wall_id", "ply", "n",
                    "y", "z", "section_element", "material_id")
_PARAM_COLUMNS = ("parameter", "laminate_id", "layup_ply", "kind", "exposure", "derivative", "margin_derivative",
                  "near_tie", "wall_id", "ply", "n", "y", "z", "section_element")
SENSITIVITY_COLUMNS = ("load_case", "element_id", "x", "criterion") + _PARAM_COLUMNS
ENVELOPE_SENSITIVITY_COLUMNS = ("element_id", "x", "criterion", "load_case") + _PARAM_COLUMNS
#: relative gap under which a maximum (over points, criteria, modes or load cases) is a near tie
NEAR_TIE = 1e-3


def _material_lookup(job_dir: str, strengths):
    """``material -> strength`` and ``material key -> material id`` for thin-walled plies
    (materials are laminate-constitutive-model cards, matched by ``material_key``)."""
    from onedfem.post_processing.failure.ply_failure import _ply_material_keys
    from onedfem.pre_processing.parsing.laminate_parser import material_key

    keys = _ply_material_keys(job_dir, strengths)

    def lookup(mat):
        hit = keys.get(material_key(mat))
        return None if hit is None else hit[1]

    return lookup, {mat: mid for mat, (mid, _) in keys.items()}


def section_strength_checks(job_dir: str, element_ids: Sequence[int], thin_walled: Optional[Sequence],
                            solid: Optional[Sequence], strengths: Mapping[int, object],
                            points_per_wall: Optional[int] = None) -> Dict[int, tuple]:
    """``{element_id: (SectionStrength, material id per sampling point)}`` for every element with a
    thin-walled or 2D section; elements sharing a section share its check."""
    SectionStrength = section_import("section_strength", "SectionStrength")
    from onedfem.post_processing.thin_walled.wall_stresses import MANY_WALLS

    from onedfem.pre_processing.parsing.laminate_parser import material_key

    lookup, mid_of = _material_lookup(job_dir, strengths)
    cache: Dict[int, tuple] = {}
    out: Dict[int, tuple] = {}
    for i, eid in enumerate(element_ids):
        tw = thin_walled[i] if thin_walled is not None else None
        so = solid[i] if solid is not None else None
        analysis = tw if tw is not None else so
        if analysis is None:
            continue
        if id(analysis) not in cache:
            if tw is not None:
                n = points_per_wall or (2 if len(tw.section.walls) > MANY_WALLS else 5)
                check = SectionStrength.from_thin_walled(tw, lookup, points_per_wall=n, points_per_ply=2)
                mids = []
                for w, p in zip(check.wall, check.ply):
                    lam = tw.laminates[tw.section.wall(int(w)).laminate_id]
                    mids.append(mid_of.get(material_key(lam.lcm_plies[int(p)].material), ""))
            else:
                check = SectionStrength.from_solid(so, dict(strengths))
                mids = [int(so.mesh.material_ids[int(e)]) for e in check.element]
            cache[id(analysis)] = (analysis, check, mids)
        out[int(eid)] = cache[id(analysis)][1:]
    return out


def _row(point, mids):
    i = point.index
    return [point.wall if point.wall is not None else "", point.ply, point.n if point.wall is not None else "",
            point.position[1], point.position[0], point.element if point.element is not None else "", mids[i]]


def write_section_force_checks(job_dir: str, job_results_dir: str, elements: Sequence,
                               thin_walled: Optional[Sequence], solid: Optional[Sequence],
                               strengths: Optional[Mapping[int, object]] = None,
                               points_per_wall: Optional[int] = None) -> Optional[str]:
    """Write ``section_force_checks.csv`` and ``section_force_envelope.csv``; return the first path,
    or ``None`` when the job has no ``section_forces.txt``."""
    from onedfem.pre_processing.parsing.ply_strength_parser import PLY_STRENGTH_FILE, parse_ply_strength_file
    from onedfem.pre_processing.parsing.section_forces_parser import (
        SECTION_FORCES_FILE,
        parse_section_forces_file,
        to_b_forces,
    )

    forces_path = os.path.join(job_dir, SECTION_FORCES_FILE)
    if not os.path.exists(forces_path):
        return None
    rows = parse_section_forces_file(forces_path)
    if strengths is None:
        strengths = parse_ply_strength_file(os.path.join(job_dir, PLY_STRENGTH_FILE))
    if not strengths:
        raise ValueError(f"{SECTION_FORCES_FILE} needs {PLY_STRENGTH_FILE}: the plies to check have no strengths")
    CRITERIA = section_import("ply_failure", "CRITERIA")
    ids = [int(el.element_id) for el in elements]
    unknown = sorted({eid for _, eid, *_ in rows} - set(ids))
    if unknown:
        raise ValueError(f"{SECTION_FORCES_FILE} names unknown elements {unknown}")
    checks = section_strength_checks(job_dir, ids, thin_walled, solid, strengths, points_per_wall)
    unchecked = sorted({eid for _, eid, *_ in rows} - set(checks))
    if unchecked:
        raise ValueError(f"{SECTION_FORCES_FILE}: elements {unchecked} have no thin-walled or 2D section with plies "
                         "to check (table sections carry no plies)")

    criteria = ("exposure",) + tuple(CRITERIA)
    out_dir = os.path.join(job_results_dir, "secondary_results", "section_force_checks")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "section_force_checks.csv")
    envelope: Dict[tuple, list] = {}
    with open(path, "w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(CHECK_COLUMNS)
        for case, eid, x, frame, forces in rows:
            check, mids = checks[eid]
            result = check.evaluate(to_b_forces(forces, frame))
            for c in criteria:
                p = result.critical(c)
                margin = p.margin
                wr.writerow([case, eid, x, c, p.exposure, margin, p.mode, *_row(p, mids)])
                key = (eid, x, c)
                if key not in envelope or p.exposure > envelope[key][0]:
                    envelope[key] = [p.exposure, margin, p.mode, case, *_row(p, mids)]
    with open(os.path.join(out_dir, "section_force_envelope.csv"), "w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(ENVELOPE_COLUMNS)
        order = {c: k for k, c in enumerate(criteria)}
        for (eid, x, c) in sorted(envelope, key=lambda k: (k[0], k[1], order[k[2]])):
            wr.writerow([eid, x, c, *envelope[(eid, x, c)]])
    return path


def _where(check, i: int) -> list:
    wall = int(check.wall[i])
    elem = int(check.element[i])
    return [wall if wall >= 0 else "", int(check.ply[i]), float(check.n[i]) if wall >= 0 else "",
            float(check.position[i, 1]), float(check.position[i, 0]), elem if elem >= 0 else ""]


def write_section_force_sensitivity(job_dir: str, job_results_dir: str, elements: Sequence,
                                    thin_walled: Optional[Sequence], solid: Optional[Sequence],
                                    strengths: Optional[Mapping[int, object]] = None,
                                    points_per_wall: Optional[int] = None) -> Optional[str]:
    """Write ``section_force_sensitivity.csv`` and ``section_force_envelope_sensitivity.csv`` for the
    ``[Layup_Parameter]`` rows of ``layup_sensitivity.txt``; the first path, or ``None`` when the job
    has no ``section_forces.txt`` or no parameter."""
    from onedfem.pre_processing.parsing.layup_sensitivity_parser import (
        LAYUP_SENSITIVITY_FILE,
        parse_layup_sensitivity_file,
    )
    from onedfem.pre_processing.parsing.ply_strength_parser import PLY_STRENGTH_FILE, parse_ply_strength_file
    from onedfem.pre_processing.parsing.section_forces_parser import (
        SECTION_FORCES_FILE,
        parse_section_forces_file,
        to_b_forces,
    )

    forces_path = os.path.join(job_dir, SECTION_FORCES_FILE)
    params, _ = parse_layup_sensitivity_file(os.path.join(job_dir, LAYUP_SENSITIVITY_FILE))
    if not params or not os.path.exists(forces_path):
        return None
    rows = parse_section_forces_file(forces_path)
    if strengths is None:
        strengths = parse_ply_strength_file(os.path.join(job_dir, PLY_STRENGTH_FILE))
    ids = [int(el.element_id) for el in elements]
    checks = section_strength_checks(job_dir, ids, thin_walled, solid, strengths, points_per_wall)
    ply_failure = section_module("ply_failure")
    # the smooth criteria (maximum stress, Tsai-Wu): providers from 0.11 also differentiate
    # Hashin and Puck but keep these as the default, so the files do not change
    gradient_criteria = tuple(getattr(ply_failure, "DEFAULT_GRADIENT_CRITERIA", ply_failure.GRADIENT_CRITERIA))
    criteria = ("exposure",) + gradient_criteria

    out_dir = os.path.join(job_results_dir, "secondary_results", "section_force_checks")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "section_force_sensitivity.csv")
    envelope: Dict[tuple, list] = {}   # (eid, x, criterion, parameter) -> [f per case]
    with open(path, "w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(SENSITIVITY_COLUMNS)
        for case, eid, x, frame, forces in rows:
            if eid not in checks:
                continue   # write_section_force_checks names it
            check, _ = checks[eid]
            derivs = check.derivatives(params, to_b_forces(forces, frame), tol=NEAR_TIE)
            for c in criteria:
                for p, d in zip(params, derivs):
                    cd = d.critical(c)
                    line = [p.label, p.laminate_id, p.ply + 1, p.kind, cd.exposure, cd.d_exposure, cd.d_margin,
                            cd.near_tie, *_where(check, cd.index)]
                    wr.writerow([case, eid, x, c, *line])
                    envelope.setdefault((eid, x, c, p.label), []).append((case, line))
    with open(os.path.join(out_dir, "section_force_envelope_sensitivity.csv"), "w", newline="",
              encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(ENVELOPE_SENSITIVITY_COLUMNS)
        order = {c: k for k, c in enumerate(criteria)}
        labels = {p.label: k for k, p in enumerate(params)}
        for key in sorted(envelope, key=lambda k: (k[0], k[1], order[k[2]], labels[k[3]])):
            cases = envelope[key]
            exps = [line[4] for _, line in cases]
            k = max(range(len(cases)), key=lambda j: exps[j])
            case, line = cases[k]
            others = [e for j, e in enumerate(exps) if j != k]
            if others and exps[k] > 0 and (exps[k] - max(others)) / exps[k] < NEAR_TIE:
                line = list(line)
                line[7] = True
            wr.writerow([key[0], key[1], key[2], case, *line])
    return path
