# post_processing/sensitivity/missing_warping.py
"""The warning of bug SC-002: GBT ply-angle derivatives of sections that gain a warping field
when the ply turns.

The pinned section model leaves out a warping field that vanishes by a symmetry of the section
and its laminates, and the angle derivative of a ply whose turn breaks that symmetry then misses
the field's share. The section model will count the missing fields itself
(``thin_walled.missing_warping_fields``); until then, a section is built again with the ply
turned by ``_TURN`` and its Saint-Venant warping fields are counted. To be removed when a section
model that fixes the derivative is pinned (D10 SC-002)."""

from __future__ import annotations

import warnings
from typing import Any, List, Sequence, Tuple

#: The turn, in degrees, of the trial section. Every fault of the bug log's cases gains its field
#: at it, on either side.
_TURN = 0.1


def section_model_counts() -> bool:
    """Whether the installed section model counts the missing warping fields itself."""
    from onedfem.sections import section_module

    return hasattr(section_module("thin_walled"), "missing_warping_fields")


def _turned(tw, p, turn: float):
    """Thin-walled section ``tw`` with ply ``p.ply`` of laminate ``p.laminate_id`` turned by ``turn``."""
    from onedfem.sections import section_import

    ThinWalledSectionAnalysis, WallLaminate, make_ply = section_import(
        "thin_walled", "ThinWalledSectionAnalysis", "WallLaminate", "make_ply")
    lam = tw.laminates[p.laminate_id]
    plies = list(lam.plies)
    q = plies[p.ply]
    plies[p.ply] = make_ply(q.material, q.thickness, q.angle + turn)
    laminates = dict(tw.laminates)
    laminates[p.laminate_id] = WallLaminate(plies, shear_correction=lam.shear_correction, offset=lam.offset)
    junctions = getattr(tw, "junctions", "points")      # the default is left out, as the job leaves it
    return ThinWalledSectionAnalysis(tw.section, laminates, hoop=tw.hoop, n_sub=tw.n_sub,
                                     **({} if junctions == "points" else {"junctions": junctions}))


def _gains_a_field(tw, modes, p) -> bool:
    """Whether turning the ply of ``p`` gives section ``tw`` (whose ``CrossSectionModes`` are
    ``modes``) more warping fields. A section that cannot be built again counts as gaining one."""
    from onedfem.sections import section_import

    CrossSectionModes = section_import("thin_walled", "CrossSectionModes")
    try:
        return CrossSectionModes(_turned(tw, p, _TURN)).n_sv_warping > modes.n_sv_warping
    except Exception:  # noqa: BLE001 - warn rather than miss one
        return True


def warn_missing_warping(sections: Sequence[Tuple[Any, Any]], params: Sequence[Any]) -> None:
    """Warn of each angle in ``params`` whose GBT derivative misses a warping field (bug SC-002).

    ``sections`` holds ``(thin-walled section, its CrossSectionModes)`` of the job's GBT elements.
    Silent when the section model counts the fields itself."""
    angles = [p for p in params if p.kind == "angle"]
    if not angles or not sections or section_model_counts():
        return
    found: List[str] = []
    for tw, modes in sections:
        used = {w.laminate_id for w in tw.section.walls}
        for p in angles:
            if (p.label not in found and p.laminate_id in used and p.ply < len(tw.laminates[p.laminate_id].plies)
                    and _gains_a_field(tw, modes, p)):
                found.append(p.label)
    if found:
        warnings.warn(
            f"{', '.join(found)}: these GBT ply-angle derivatives miss part of their rate (D10 SC-002). The ply's "
            f"turn breaks a symmetry of the section, which then gains a warping field that the pinned section model "
            f"leaves out of the derivative: on made-up sections from 0.1 % to more than half of the rate, either way. "
            f"Use a central difference of two jobs with the ply turned by -0.3 and +0.3 degrees instead.",
            UserWarning, stacklevel=3)
