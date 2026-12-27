# pre_processing/parsing/section_load_parser.py
"""Parse ``section_load.txt``: loads applied where they act on a 2D-meshed section.

File layout (any of the blocks; comments start with ``#``)::

    [Section_Force]                                  # N per metre of beam, over part of the section
    [element_id] [y_min] [y_max] [z_min] [z_max] [F_x] [F_y] [F_z]
    0  0.148 0.152  -inf inf   0.0 0.0 -1200.0

    [Section_Pressure]                               # Pa on part of the outline, into the material
    [element_id] [y_min] [y_max] [z_min] [z_max] [p]
    0  -inf inf  0.059 inf  500.0

    [Section_Gravity]                                # m/s2 on every material's density
    [element_id] [g_x] [g_y] [g_z]
    0  0.0 0.0 -9.81

    [Section_End_Load]                               # N and N m at a node, as the section's own stresses
    [node_id] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]
    16  0.0 0.0 500.0 200.0 0.0 0.0

The boxes ``y_min .. z_max`` pick section elements by their centre (``[Section_Force]``) or outline
edges by their middle (``[Section_Pressure]``). Moments are about the section origin. Rows add up.

Public API
----------
SECTION_LOAD_FILE, parse_section_load_file.
"""

from __future__ import annotations

from typing import Dict, List, Tuple

import numpy as np

from onedfem.pre_processing.parsing.laminate_parser import (
    preprocess_lines,
    split_blocks,
    to_float,
    to_int,
    tokens_match,
)

SECTION_LOAD_FILE = "section_load.txt"
_BOX = ["[y_min]", "[y_max]", "[z_min]", "[z_max]"]
#: block -> its columns
BLOCKS: Dict[str, List[str]] = {
    "[section_force]": ["[element_id]", *_BOX, "[F_x]", "[F_y]", "[F_z]"],
    "[section_pressure]": ["[element_id]", *_BOX, "[p]"],
    "[section_gravity]": ["[element_id]", "[g_x]", "[g_y]", "[g_z]"],
    "[section_end_load]": ["[node_id]", "[F_x]", "[F_y]", "[F_z]", "[M_x]", "[M_y]", "[M_z]"],
}


def parse_section_load_file(filepath: str) -> Dict[str, List[Tuple[int, np.ndarray]]]:
    """``{block: [(element or node id, values), ...]}`` for the blocks of ``BLOCKS`` in the file."""
    blocks = split_blocks(preprocess_lines(filepath), list(BLOCKS))
    if not blocks:
        raise ValueError(f"{filepath} has none of the blocks {', '.join(BLOCKS)}")
    out: Dict[str, List[Tuple[int, np.ndarray]]] = {}
    for name, (sub, rows) in blocks.items():
        columns = BLOCKS[name]
        if not tokens_match(sub, columns):
            raise ValueError(f"{SECTION_LOAD_FILE}: {name} sub-header must be: {' '.join(columns)}")
        for ln in rows:
            parts = ln.split()
            if len(parts) != len(columns):
                raise ValueError(f"Malformed {name} row (expected {len(columns)} columns): {ln!r}")
            values = np.array([to_float(t, c, ln) for t, c in zip(parts[1:], columns[1:])])
            out.setdefault(name, []).append((to_int(parts[0], columns[0], ln), values))
    return out
