# pre_processing/off_line_walls.py
"""The warning of bug SC-001: GBT modes of thin-walled sections whose laminates sit off their
reference lines.

The pinned section model (0.25.0) bends such a wall too stiffly in its distortional and local
modes and says nothing. Its later releases warn themselves, so this warning stays quiet when the
installed section model has its own, or has the fix. To be removed when a section model that fixes the modes is
pinned (D10 SC-001)."""

from __future__ import annotations

import warnings
from typing import List

#: The same mark as the section model's own warning: a wall whose laminate is so far off its line
#: that a mode bends it as more than this times its own stiffness along the beam. A uniform wall a
#: tenth of its thickness off the line reaches it, and its buckling load is then about 5 % high.
_SLID = 1.12


def _off_line_walls(analysis) -> List[int]:
    """Ids of the walls of thin-walled section ``analysis`` whose laminates sit off the line."""
    def off(lam) -> bool:
        A, B, D = lam.A(), lam.B(), lam.D()
        e = 2.0 * B[2, 2] / A[2, 2] - B[1, 1] / A[1, 1]
        return bool(A[0, 0] * e ** 2 > (_SLID - 1.0) * (D[0, 0] - B[0, 0] ** 2 / A[0, 0]))

    ids = {k for k, lam in analysis.laminates.items() if off(lam)}
    return [w.wall_id for w in analysis.section.walls if w.laminate_id in ids]


def section_model_warns() -> bool:
    """Whether the installed section model warns of these walls itself or has fixed them: its
    warning (``CrossSectionModes._slid_walls``) or its fix (``free_planes`` in
    ``thin_walled.cross_section_modes``)."""
    from onedfem.sections import section_import, section_module

    return (hasattr(section_import("thin_walled", "CrossSectionModes"), "_slid_walls")
            or hasattr(section_module("thin_walled.cross_section_modes"), "free_planes"))


def warn_off_line_gbt(analysis, section_id: int, n_modes: int) -> None:
    """Warn when thin-walled section ``section_id`` takes ``n_modes`` > 0 GBT modes on walls whose
    laminates sit off their reference lines (bug SC-001), unless the section model warns itself."""
    if n_modes <= 0 or not hasattr(analysis, "laminates") or section_model_warns():
        return
    walls = _off_line_walls(analysis)
    if walls:
        shown = ", ".join(map(str, walls[:6])) + (" and others" if len(walls) > 6 else "")
        warnings.warn(
            f"section {section_id}: walls {shown} have laminates off their reference lines "
            "([Laminate_Offset], or a blade job's stacks on a surface). The pinned section model makes their GBT "
            "distortional and local modes too stiff, so local buckling loads and the frequencies of those modes "
            "can come out too high, up to about 1.8 times, on the unsafe side (D10 SC-001). Lines drawn on the walls' mid-planes avoid it.",
            UserWarning, stacklevel=3)
