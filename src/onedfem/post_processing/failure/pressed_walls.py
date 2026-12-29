# post_processing/failure/pressed_walls.py
"""The warning of bug PP-004: ply-thickness derivatives of walls pressed together on a 2D section.

Used by the job's own sensitivities and by those of the section-force checks. To be removed
when the pinned geometry kernel's thickness velocities follow the pressed walls."""

from __future__ import annotations

import warnings
from typing import Any, Dict, Sequence, Set, Tuple

import numpy as np


def _pressed_plies(mesh) -> Set[Tuple[int, int]]:
    """The ``(laminate_id, ply)`` tags of the wall stacks of 2D section ``mesh`` that lie face to
    face with another wall, as a blade's skins do where they close at the trailing edge.

    Two elements of different columns (``SectionMesh.stations``) share an edge there that runs
    along both walls. Neighbouring columns of a wall share an edge across it, and a web's foot
    meets the skin with its own end, so neither counts. A mesh without stations gives every
    ply its velocities move."""
    if mesh.velocities is None or mesh.plies is None:
        return set()
    if mesh.stations is None:
        return {(int(a), int(b)) for a, b in mesh.velocities}
    along: Dict[Tuple[int, int], Set[int]] = {}
    for e, (nodes, kind, station) in enumerate(zip(mesh.elements, mesh.kinds, mesh.stations)):
        if station is None or mesh.plies[e] is None:
            continue
        alpha = np.radians(float(mesh.alpha[e]))
        tangent = np.array([np.cos(alpha), np.sin(alpha)])
        corners = [int(k) for k in nodes[:4 if kind.upper().startswith("Q") else 3]]
        for a, b in zip(corners, corners[1:] + corners[:1]):
            d = mesh.nodes[b] - mesh.nodes[a]
            if abs(float(d @ tangent)) > np.sqrt(0.5) * float(np.hypot(*d)):
                along.setdefault((min(a, b), max(a, b)), set()).add(int(station))
    pressed = {s for stations in along.values() if len(stations) > 1 for s in stations}
    return {(int(t[0]), int(t[1])) for t, s in zip(mesh.plies, mesh.stations) if t is not None and s in pressed}


def warn_pressed_thickness(sections: Sequence, params: Sequence[Any]) -> None:
    """Warn of each thickness in ``params`` whose ply is pressed against another wall on a 2D
    section (bug PP-004). To be removed when the pinned geometry kernel's thickness velocities
    follow the pressed walls."""
    thickness = [p for p in params if p.kind == "thickness"]
    if not thickness:
        return
    meshes = {id(an.mesh): an.mesh for an in sections if an is not None and hasattr(an, "mesh")}
    found: Dict[str, Set[int]] = {}
    for m in meshes.values():
        pressed = _pressed_plies(m)
        for p in thickness:
            if (p.laminate_id, p.ply) in pressed:
                found.setdefault(p.label, set()).add(int(m.section_id))
    if found:
        ids = sorted(set().union(*found.values()))
        warnings.warn(
            f"{', '.join(found)}: these ply-thickness derivatives are wrong on section(s) {', '.join(map(str, ids))}, "
            "whose walls are pressed together (a blade's skins at the trailing edge): the 2D mesh's node "
            "velocities do not follow the pressed walls as the ply thickens. Build the section again with the "
            "changed thickness and take the difference instead (bug PP-004, "
            "https://github.com/samhughes-fea/1d-fem/issues/357)", UserWarning, stacklevel=2)
