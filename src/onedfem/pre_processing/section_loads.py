# pre_processing/section_loads.py
"""Loads applied on a 2D section's mesh, for beams on a mode basis (``section_load.txt``, R25).

A point or distributed load on the six standard DOFs does work on the plane-section motions
only. A real load also works on the other fields of the basis: a force on one web distorts
the section, and an end load brings its own warping stresses. Here every load is a set of
nodal forces ``f`` on the section's mesh, and the element takes ``Phi^T f`` on all its
amplitudes (``LinearGeneralisedModeBeamElement3D``).

Public API
----------
SECTION_LOAD_KEY, ElementSectionLoad, section_loads_per_element, end_traction_forces.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from onedfem.pre_processing.element_library import SECTION_LOAD_KEY
from onedfem.pre_processing.parsing import SECTION_LOAD_FILE
from onedfem.sections import section_import

__all__ = ["SECTION_LOAD_KEY", "ElementSectionLoad", "end_traction_forces", "section_loads_per_element"]


@dataclass
class ElementSectionLoad:
    """One element's loads as forces ``(3 n_nodes,)`` on its section's nodes, ``(x, y, z)`` node by node.

    ``line`` is per unit length, constant along the element; ``ends`` are the loads at the
    element's own nodes (0 or 1) that it carries for the mesh.
    """

    line: Optional[npt.NDArray[np.float64]] = None
    ends: Dict[int, npt.NDArray[np.float64]] = field(default_factory=dict)


def _in_box(box: npt.NDArray[np.float64], y: float, z: float) -> bool:
    return bool(box[0] <= y <= box[1] and box[2] <= z <= box[3])


def _force(mesh, v: npt.NDArray[np.float64], where: str) -> npt.NDArray[np.float64]:
    """Force per length ``v[4:7]`` spread evenly over the area of the elements with their centre in the box."""
    centre = [np.mean(np.asarray(mesh.nodes)[list(c)], axis=0) for c in mesh.elements]
    picked = {e for e, c in enumerate(centre) if _in_box(v, float(c[0]), float(c[1]))}
    out = np.zeros((np.shape(mesh.nodes)[0], 3))
    area = 0.0
    for q in mesh.quadrature_points():
        if q.element in picked:
            area += q.weight
            np.add.at(out, np.asarray(q.nodes), q.weight * np.outer(q.N, v[4:7]))
    if not picked:
        raise ValueError(f"{SECTION_LOAD_FILE}: [Section_Force] of {where}: no section element has its centre in the box")
    return out / area


def _pressure(mesh, v: npt.NDArray[np.float64], where: str) -> npt.NDArray[np.float64]:
    SectionLoad = section_import("solid", "SectionLoad")
    hit: List[bool] = []

    def inside(y: float, z: float) -> bool:
        hit.append(_in_box(v, y, z))
        return hit[-1]

    f = SectionLoad.pressure(mesh, float(v[4]), where=inside).force
    if not any(hit):
        raise ValueError(f"{SECTION_LOAD_FILE}: [Section_Pressure] of {where}: no outline edge has its middle in the box")
    return f


def _gravity(mesh, v: npt.NDArray[np.float64], where: str) -> npt.NDArray[np.float64]:
    return section_import("solid", "SectionLoad").gravity(mesh, v).force


_LINE = {"[section_force]": _force, "[section_pressure]": _pressure, "[section_gravity]": _gravity}


def end_traction_forces(analysis, load: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Nodal forces ``(3 n_nodes,)`` of the end load ``[F_x, F_y, F_z, M_x, M_y, M_z]`` spread over the
    section as the Saint-Venant stresses ``(sigma_xx, tau_xy, tau_xz)`` it causes, so that a
    beam loaded this way has no end effect."""
    F = np.asarray(load, dtype=np.float64)[[0, 4, 5, 1, 2, 3]]          # [N, M_y, M_z, V_y, V_z, T]
    mesh = analysis.mesh
    out = np.zeros((np.shape(mesh.nodes)[0], 3))
    for q, p in zip(mesh.quadrature_points(), analysis.point_stresses(F)):
        np.add.at(out, np.asarray(q.nodes), q.weight * np.outer(q.N, np.asarray(p.stress)[[0, 5, 4]]))
    return out.ravel()


def section_loads_per_element(ids: Sequence[int], rows: Mapping[str, List[Tuple[int, npt.NDArray[np.float64]]]],
                              connectivity: npt.ArrayLike, assignment: Mapping[int, int], solid: Mapping[int, Any],
                              type_of: Mapping[int, str]) -> Tuple[Optional[ElementSectionLoad], ...]:
    """The ``ElementSectionLoad`` of every element in ``ids`` (``None`` without one). An end load goes
    to the last element at its node. Raises where a load cannot be applied."""
    from onedfem.pre_processing.element_library import ElementFactory

    position = {e: i for i, e in enumerate(ids)}
    takes = ElementFactory.types_with("supports_section_load")
    conn = np.asarray(connectivity, dtype=int)
    out: Dict[int, ElementSectionLoad] = {}
    cache: Dict[Tuple, npt.NDArray[np.float64]] = {}

    def check(e: int, where: str) -> None:
        if type_of and type_of.get(e) not in takes:
            raise ValueError(f"{SECTION_LOAD_FILE}: {where} is a {type_of.get(e)}; only {', '.join(takes)} takes loads on "
                             "the section's mesh (use point_load.txt, distributed_load.txt or wall_load.txt)")

    def built(name: str, sid: int, v: npt.NDArray[np.float64], make) -> npt.NDArray[np.float64]:
        key = (name, sid, *(float(x) for x in v))
        if key not in cache:
            cache[key] = np.asarray(make(), dtype=np.float64).ravel()
        return cache[key]

    for name, fn in _LINE.items():
        for e, v in rows.get(name, []):
            where = f"element {e}"
            if e not in position:
                raise ValueError(f"{SECTION_LOAD_FILE}: {name} names the unknown {where}")
            check(e, where)
            sid = assignment[e]
            f = built(name, sid, v, lambda fn=fn, sid=sid, v=v, where=where: fn(solid[sid].mesh, v, where))
            load = out.setdefault(position[e], ElementSectionLoad())
            load.line = f if load.line is None else load.line + f
    for node, v in rows.get("[section_end_load]", []):
        at = np.argwhere(conn == node)
        if not at.size:
            raise ValueError(f"{SECTION_LOAD_FILE}: [Section_End_Load] names node {node}, which no element has")
        i, end = (int(x) for x in at[-1])
        e = ids[i]
        check(e, f"element {e} at node {node}")
        sid = assignment[e]
        f = built("[section_end_load]", sid, v, lambda sid=sid, v=v: end_traction_forces(solid[sid], v))
        load = out.setdefault(i, ElementSectionLoad())
        load.ends[end] = load.ends[end] + f if end in load.ends else f
    return tuple(out.get(i) for i in range(len(ids)))
