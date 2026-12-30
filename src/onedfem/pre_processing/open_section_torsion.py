# pre_processing/open_section_torsion.py
"""The warning of bug SC-003: thin-walled GBT on open sections whose walls couple extension with
shear, built with fewer than all of the section's shear-lag modes.

The pinned section model (0.25.0) then leaves out a warping field that such walls need near a
clamp, so the beam comes out too stiff in torsion there and nothing warns. Its later releases warn
themselves (``CrossSectionModes.clamp_excess``), so this warning stays quiet when the installed
section model has that. To be removed when a section model that warns or fixes it is pinned
(D10 SC-003).

The section model's own test is a beam number (the length a clamp takes out of the twist). This
one is simpler and needs no extra solve: it looks at the walls. A wall couples extension with
shear when ``|A16| / A66`` of its laminate passes ``_COUPLED``. Uniform carbon walls of 15, 30
and 45 degrees pass it (0.72 to 0.91 of the twist at a clamp on a 0.3 m channel, D10 SC-003);
balanced walls (``A16 = 0``) and 60 degree walls (0.52, 0.99 of the twist) do not. It can warn
on a few sections the section model's test lets through, such as caps with half their plies at
30 degrees (0.97)."""

from __future__ import annotations

import warnings
from typing import List

#: Walls whose ``|A16| / A66`` passes this couple extension with shear enough to need the field.
_COUPLED = 0.75


def _coupled_walls(analysis) -> List[int]:
    """Ids of the walls of thin-walled section ``analysis`` whose laminates couple extension with
    shear (``|A16| / A66 > _COUPLED``)."""
    def coupled(lam) -> bool:
        A = lam.A()
        return bool(abs(A[0, 2]) > _COUPLED * A[2, 2])

    ids = {k for k, lam in analysis.laminates.items() if coupled(lam)}
    return [w.wall_id for w in analysis.section.walls if w.laminate_id in ids]


def section_model_warns() -> bool:
    """Whether the installed section model warns of these sections itself
    (``CrossSectionModes.clamp_excess``)."""
    from onedfem.sections import section_import

    return hasattr(section_import("thin_walled", "CrossSectionModes"), "clamp_excess")


def warn_open_section_torsion(analysis, section_id: int, n_shear_modes: int) -> None:
    """Warn when open thin-walled section ``section_id`` takes GBT with ``n_shear_modes`` shear-lag
    modes, fewer than it has, on walls that couple extension with shear (bug SC-003), unless the
    section model warns itself."""
    if (not hasattr(analysis, "laminates") or getattr(analysis.section, "n_cells", 1) != 0
            or section_model_warns()):
        return
    walls = _coupled_walls(analysis)
    if not walls:
        return
    from onedfem.sections import section_import

    available = int(section_import("thin_walled", "CrossSectionModes")(analysis).n_shear_modes)
    if n_shear_modes >= available:
        return
    shown = ", ".join(map(str, walls[:6])) + (" and others" if len(walls) > 6 else "")
    warnings.warn(
        f"section {section_id}: walls {shown} of this open section couple extension with shear, and its GBT "
        f"takes {n_shear_modes} of its {available} shear-lag modes. The pinned section model then makes the "
        "beam too stiff in torsion near a clamp: twist there can come out up to about half too small, on the unsafe side (D10 SC-003). "
        f"[shear_modes] {available} in element_section.txt avoids it.",
        UserWarning, stacklevel=3)
