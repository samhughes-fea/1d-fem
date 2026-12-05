# pre_processing/parsing/section_forces_parser.py
"""Parse ``section_forces.txt``: section forces from outside the job, for ply checks.

For load cases whose section forces come from elsewhere (an aeroelastic tool, a load
envelope from a certification run, hand calculations). With ``ply_strength.txt`` the job
checks the plies of every listed element's section under each set of forces and writes the
envelope over the load cases (``post_processing/failure/section_force_checks.py``). The
beam solve plays no part in it.

File layout (comments start with ``#``)::

    [Section_Forces]
    [load_case] [element_id] [x] [frame] [f1] [f2] [f3] [f4] [f5] [f6]
    dlc1.1_12ms  0  0.25  engine   1.2e5 3.4e5 -2.0e4 1.1e4 6.0e3 8.0e2
    dlc1.1_12ms  1  0.75  beamdyn  ...

- ``load_case`` is any name without spaces;
- ``element_id`` picks the section (the element's, from ``element_section.txt``);
- ``x`` is where along the beam the forces act, a label for the output only;
- ``frame`` is the frame the six forces are written in, as in ``section_matrix.txt``:

  - ``engine``: 1d-fem's ``[N, M_y, M_z, V_y, V_z, T]``, beam axis x, right-handed;
  - ``swapped``: ``[F_x, F_y, N, M_x, M_y, M_z]`` in the swapped order (x towards the
    trailing edge, y towards the suction side, beam axis z), anisotropic-section-model's
    public frame before 0.11 (``public``, its old name, is deprecated and read as
    ``swapped`` with a ``DeprecationWarning``);
  - ``beamdyn``: the same order in BeamDyn's blade frame, which is anisotropic-section-model's
    frame B from 0.11 (X flapwise towards the suction side, Y edgewise towards the trailing edge).

The forces are about the beam axis through the element nodes (the section origin).

Public API
----------
SECTION_FORCES_FILE, FRAMES, parse_section_forces_file, format_section_forces_file, to_engine_forces,
to_b_forces.
"""

from __future__ import annotations

from typing import List, Tuple

import numpy as np

from onedfem.pre_processing.parsing.laminate_parser import preprocess_lines, split_blocks, to_int, tokens_match
from onedfem.pre_processing.parsing.section_matrix_parser import DEPRECATED_FRAMES, FRAMES, frame_name

SECTION_FORCES_FILE = "section_forces.txt"
SECTION_FORCES_HEADER = "[section_forces]"
SECTION_FORCES_SUBHEADER = ["[load_case]", "[element_id]", "[x]", "[frame]", "[f1]", "[f2]", "[f3]", "[f4]", "[f5]",
                            "[f6]"]

#: one row: (load_case, element_id, x, frame, forces (6,))
SectionForceRow = Tuple[str, int, float, str, np.ndarray]


def parse_section_forces_file(filepath: str) -> List[SectionForceRow]:
    """The rows of ``section_forces.txt``, in file order."""
    blocks = split_blocks(preprocess_lines(filepath), [SECTION_FORCES_HEADER])
    if SECTION_FORCES_HEADER not in blocks:
        raise ValueError(f"Missing [Section_Forces] block in {filepath}")
    sub, rows = blocks[SECTION_FORCES_HEADER]
    if not tokens_match(sub, SECTION_FORCES_SUBHEADER):
        raise ValueError(f"[Section_Forces] sub-header must be: {' '.join(SECTION_FORCES_SUBHEADER)}")
    out: List[SectionForceRow] = []
    seen = set()
    deprecated = set()
    for ln in rows:
        tok = ln.split()
        if len(tok) != 10:
            raise ValueError(f"Malformed [Section_Forces] row (expected 10 columns): {ln!r}")
        case, eid, frame = tok[0], to_int(tok[1], "element_id", ln), tok[3].lower()
        if frame in DEPRECATED_FRAMES:
            deprecated.add(frame)
            frame = DEPRECATED_FRAMES[frame]
        if frame not in FRAMES:
            raise ValueError(f"[Section_Forces] frame must be one of {FRAMES}: {ln!r}")
        try:
            x = float(tok[2])
            f = np.array([float(v) for v in tok[4:]])
        except ValueError as exc:
            raise ValueError(f"Non-numeric value in [Section_Forces] row: {ln!r}") from exc
        if (case, eid, x) in seen:
            raise ValueError(f"[Section_Forces] load case {case!r}, element {eid} at x = {x} is given twice")
        seen.add((case, eid, x))
        out.append((case, eid, x, frame, f))
    if not out:
        raise ValueError(f"[Section_Forces] in {filepath} has no rows")
    for old in sorted(deprecated):
        frame_name(old, f"[Section_Forces] in {filepath}")
    return out


def to_b_forces(forces, frame: str) -> np.ndarray:
    """Six section forces in ``frame`` to the blade frame B, ``[F_X, F_Y, N, M_X, M_Y, M_Z]``:
    the section provider's frame (section contract 3)."""
    from onedfem.sections import B_FROM_BEAM

    f = np.asarray(forces, dtype=np.float64)
    frame = frame_name(frame, "to_b_forces")
    if frame == "engine":
        return B_FROM_BEAM @ f
    if frame == "swapped":
        from onedfem.sections import section_module

        return section_module("axes").from_swapped(f)     # the swapped order to B
    return f.copy()


def to_engine_forces(forces, frame: str) -> np.ndarray:
    """Six section forces in ``frame`` to 1d-fem's right-handed ``[N, M_y, M_z, V_y, V_z, T]``."""
    from onedfem.sections import B_FROM_BEAM

    return B_FROM_BEAM.T @ to_b_forces(forces, frame)


def format_section_forces_file(rows) -> str:
    """The text of ``section_forces.txt`` for rows ``(load_case, element_id, x, frame, forces)``."""
    lines = ["[Section_Forces]", " ".join(SECTION_FORCES_SUBHEADER)]
    for case, eid, x, frame, f in rows:
        frame = frame_name(frame, "format_section_forces_file")
        lines.append(f"{case} {eid} {x:.17g} {frame} " + " ".join(f"{v:.17g}" for v in np.asarray(f, float)))
    return "\n".join(lines) + "\n"
