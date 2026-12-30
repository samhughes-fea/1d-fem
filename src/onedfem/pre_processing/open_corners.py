# pre_processing/open_corners.py
"""The error of bug SC-004: corners that the section model's 2D mesher leaves almost open.

The pinned section model (0.25.0, its SM-048) meshes a corner of two walls badly when the corner
has exactly two walls, one ending and the other starting there, with the same ply thicknesses
and laminates at different offsets. Its default ``junctions="auto"`` mitres such a corner, but
the ply rows hardly meet, so the 2D section is too soft in torsion: up to hundreds of times on a
made-up box (D10 SC-004). 1d-fem meshes every ``[Section_Mesh_2D]`` section with those junctions,
so it refuses such a section once it is meshed. The check runs after the section model's mesher,
so the section model's own error (its next release) comes first and this one stays silent. To be
removed when a section model that refuses or fixes these corners is pinned (D10 SC-004)."""

from __future__ import annotations

from typing import List, Mapping, Tuple

#: Offsets this close, as a share of the wall thickness, count as equal.
_SAME = 1e-9


def _thicknesses(lam) -> Tuple[float, ...]:
    return tuple(float(p.thickness) for p in lam.laminate.plies)


def open_corners(section, laminates: Mapping[int, object]) -> List[Tuple[int, int, int]]:
    """``(point, ending wall, starting wall)`` of every corner of thin-walled ``section`` that the
    section model's ``junctions="auto"`` leaves almost open (SC-004)."""
    at: dict = {}
    for w in section.walls:
        at.setdefault(w.end, []).append(("end", w))
        at.setdefault(w.start, []).append(("start", w))
    out = []
    for point, ends in at.items():
        if len(ends) != 2 or {k for k, _ in ends} != {"start", "end"}:
            continue
        ending = next(w for k, w in ends if k == "end")
        starting = next(w for k, w in ends if k == "start")
        a, b = laminates[ending.laminate_id], laminates[starting.laminate_id]
        ta, tb = _thicknesses(a), _thicknesses(b)
        if len(ta) != len(tb) or any(abs(x - y) > _SAME * max(x, y) for x, y in zip(ta, tb)):
            continue
        oa, ob = float(getattr(a, "offset", 0.0) or 0.0), float(getattr(b, "offset", 0.0) or 0.0)
        if abs(oa - ob) > _SAME * sum(ta):
            out.append((point, ending.wall_id, starting.wall_id))
    return sorted(out)


def refuse_open_corners(section, laminates: Mapping[int, object], section_id: int) -> None:
    """Raise ``ValueError`` when ``[Section_Mesh_2D]`` section ``section_id`` has a corner that the
    section model's 2D mesher leaves almost open (bug SC-004)."""
    corners = open_corners(section, laminates)
    if not corners:
        return
    shown = "; ".join(f"point {p} (walls {a} and {b})" for p, a, b in corners[:6])
    more = f" and {len(corners) - 6} more" if len(corners) > 6 else ""
    raise ValueError(
        f"[Section_Mesh_2D] section {section_id}: at {shown}{more} two walls with the same ply thicknesses meet "
        "with their laminates at different [Laminate_Offset] values. The section model's 2D mesh leaves such a "
        "corner almost open, so the section would come out far too soft in torsion (D10 SC-004). Give the two "
        "walls' laminates the same offset (or no offset), or analyse the section as thin walls without "
        "[Section_Mesh_2D].")
