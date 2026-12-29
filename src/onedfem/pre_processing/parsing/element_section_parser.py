# pre_processing/parsing/element_section_parser.py
"""Parse ``element_section.txt``: which thin-walled section each element uses.

File layout (comments start with ``#``)::

    [Element_Section]
    [element_id] [section_id]
    1  1
    2  1

An optional third column ``[modes]`` gives the number of cross-section
distortional modes the element carries (``LinearGBTBeamElement3D``), and an
optional fourth ``[shear_modes]`` the number of shear-lag warping modes::

    [element_id] [section_id] [modes] [shear_modes]
    1  1  2  1

An optional fifth column ``[cell_modes]`` (0 or 1) puts the cell shear-flow modes of a section
with more than one cell first among the element's ``[modes]``: one fewer than the section has
cells, in which the cells rack against each other and the walls shear (section contract 3.26).
A section with one cell or none has no such mode::

    [element_id] [section_id] [modes] [shear_modes] [cell_modes]
    1  1  6  0  1

Elements of a mode-basis beam (``LinearGeneralisedModeBeamElement3D``, R23) name the
section-provider basis they carry in a ``[basis]`` column (``beam``, ``solid_gbt`` or
``spectral``) and its number of modes (distortional modes of ``solid_gbt``, decaying modes
of ``spectral``, 0 for ``beam``)::

    [element_id] [section_id] [basis] [modes]
    1  1  spectral  8

Elements not listed keep the classical ``section.txt`` properties. See
docs/u/U6_thin_walled_section_input.md.
"""

from __future__ import annotations

from typing import Dict, Optional, Tuple

from onedfem.pre_processing.parsing.laminate_parser import preprocess_lines, split_blocks, to_int, tokens_match

ELEMENT_SECTION_HEADER = "[element_section]"
ELEMENT_SECTION_SUBHEADER = ["[element_id]", "[section_id]"]
ELEMENT_SECTION_MODES_SUBHEADER = ELEMENT_SECTION_SUBHEADER + ["[modes]"]
ELEMENT_SECTION_SHEAR_SUBHEADER = ELEMENT_SECTION_MODES_SUBHEADER + ["[shear_modes]"]
ELEMENT_SECTION_CELL_SUBHEADER = ELEMENT_SECTION_SHEAR_SUBHEADER + ["[cell_modes]"]
ELEMENT_SECTION_BASIS_SUBHEADER = ELEMENT_SECTION_SUBHEADER + ["[basis]", "[modes]"]
BASIS_KINDS = ("beam", "solid_gbt", "spectral")


def parse_element_section_file(filepath: str) -> Dict[int, int]:
    """Return ``{element_id: section_id}``."""
    return {e: v[0] for e, v in parse_element_section_modes(filepath).items()}


def parse_element_section_modes(filepath: str) -> Dict[int, Tuple[int, int, int]]:
    """Return ``{element_id: (section_id, modes, shear_modes)}`` (0 for absent columns)."""
    return {e: (sid, modes, shear) for e, (sid, modes, shear, _, _) in _parse(filepath).items()}


def parse_element_section_cell_modes(filepath: str) -> Dict[int, bool]:
    """Return ``{element_id: cell_modes}``: the ``[cell_modes]`` column, ``False`` without one."""
    return {e: cells for e, (_, _, _, _, cells) in _parse(filepath).items()}


def parse_element_section_bases(filepath: str) -> Dict[int, Optional[str]]:
    """Return ``{element_id: basis}``: the ``[basis]`` column, ``None`` without one."""
    return {e: basis for e, (_, _, _, basis, _) in _parse(filepath).items()}


def _parse(filepath: str) -> Dict[int, Tuple[int, int, int, Optional[str], bool]]:
    blocks = split_blocks(preprocess_lines(filepath), [ELEMENT_SECTION_HEADER])
    if ELEMENT_SECTION_HEADER not in blocks:
        raise ValueError(f"Missing [Element_Section] block in {filepath}")
    sub, rows = blocks[ELEMENT_SECTION_HEADER]
    with_basis = False
    if tokens_match(sub, ELEMENT_SECTION_SUBHEADER):
        n_cols = 2
    elif tokens_match(sub, ELEMENT_SECTION_MODES_SUBHEADER):
        n_cols = 3
    elif tokens_match(sub, ELEMENT_SECTION_SHEAR_SUBHEADER):
        n_cols = 4
    elif tokens_match(sub, ELEMENT_SECTION_CELL_SUBHEADER):
        n_cols = 5
    elif tokens_match(sub, ELEMENT_SECTION_BASIS_SUBHEADER):
        n_cols, with_basis = 4, True
    else:
        raise ValueError(
            f"[Element_Section] sub-header must be: {' '.join(ELEMENT_SECTION_SUBHEADER)} "
            f"(optionally followed by [modes], [shear_modes] and [cell_modes], or by [basis] [modes])"
        )
    out: Dict[int, Tuple[int, int, int, Optional[str], bool]] = {}
    for ln in rows:
        parts = ln.split()
        if len(parts) != n_cols:
            raise ValueError(f"Malformed [Element_Section] row (expected {n_cols} columns): {ln!r}")
        eid, sid = to_int(parts[0], "element_id", ln), to_int(parts[1], "section_id", ln)
        basis: Optional[str] = None
        cells = False
        if with_basis:
            basis = parts[2].lower()
            if basis not in BASIS_KINDS:
                raise ValueError(f"[basis] must be one of {', '.join(BASIS_KINDS)}: {ln!r}")
            modes, shear = to_int(parts[3], "modes", ln), 0
        else:
            modes = to_int(parts[2], "modes", ln) if n_cols >= 3 else 0
            shear = to_int(parts[3], "shear_modes", ln) if n_cols >= 4 else 0
            if n_cols == 5:
                flag = to_int(parts[4], "cell_modes", ln)
                if flag not in (0, 1):
                    raise ValueError(f"[cell_modes] must be 0 or 1: {ln!r}")
                cells = bool(flag)
        if modes < 0 or shear < 0:
            raise ValueError(f"[modes] and [shear_modes] must be >= 0: {ln!r}")
        if eid in out:
            raise ValueError(f"Duplicate element_id in [Element_Section]: {eid}")
        out[eid] = (sid, modes, shear, basis, cells)
    return out
