# pre_processing/parsing/thermal_load_parser.py
"""Parse ``thermal_load.txt``: temperature and moisture changes of beam elements.

File layout (comments start with ``#``)::

    [Material_Expansion]
    [material_id] [alpha_1] [alpha_2] [alpha_3] [beta_1] [beta_2] [beta_3]
    1  -0.5e-6  27e-6  27e-6  0.0  0.6  0.6

    [Thermal_Load]
    [element_id] [dT] [dT_dy] [dT_dz] [dC] [dC_dy] [dC_dz]
    0  -100.0  0.0  0.0  0.0  0.0  0.0

``[Material_Expansion]`` gives the thermal (1/K) and moisture expansion coefficients along the
material axes 1, 2, 3 of the job's materials: the ids of ``[Ply_Material]`` in ``laminate.txt``
or ``[Solid_Material]`` in ``section_mesh_2d.txt``. The ``beta`` columns may be left out
together; a material without a row does not expand.

``[Thermal_Load]`` gives each element's change from the stress-free state, constant along the
element and linear over its section: ``dT + dT_dy y + dT_dz z`` about the section origin, and
the same for the moisture content. A cure residual is ``T_service - T_stress_free``. Columns
after ``[dT]`` may be left out from the right. Rows of one element add up.

Public API
----------
THERMAL_LOAD_FILE, THERMAL_COMPONENTS, parse_thermal_load_file.
"""

from __future__ import annotations

from typing import Any, Dict, List, Tuple

import numpy as np

from onedfem.pre_processing.parsing.laminate_parser import preprocess_lines, split_blocks, to_float, to_int
from onedfem.sections import section_import

THERMAL_LOAD_FILE = "thermal_load.txt"
EXPANSION_HEADER = "[material_expansion]"
LOAD_HEADER = "[thermal_load]"
_EXPANSION_COLUMNS = ["[material_id]", "[alpha_1]", "[alpha_2]", "[alpha_3]", "[beta_1]", "[beta_2]", "[beta_3]"]
#: names of the unit loads a section is solved for, in the order of the ``[Thermal_Load]`` columns
THERMAL_COMPONENTS = ("dT", "dT_dy", "dT_dz", "dC", "dC_dy", "dC_dz")
_LOAD_COLUMNS = ["[element_id]"] + [f"[{c.lower()}]" for c in THERMAL_COMPONENTS]


def _rows(block: Tuple[str, List[str]], columns: List[str], counts, header: str) -> List[Tuple[int, List[float]]]:
    sub, rows = block
    names = sub.lower().split()
    if len(names) not in counts or names != columns[:len(names)]:
        raise ValueError(f"{THERMAL_LOAD_FILE}: {header} sub-header must be {' '.join(columns)}, or its first "
                         f"{' or '.join(str(c) for c in counts[:-1])} columns, got {sub!r}")
    out = []
    for ln in rows:
        parts = ln.split()
        if len(parts) != len(names):
            raise ValueError(f"Malformed {header} row (expected {len(names)} columns): {ln!r}")
        out.append((to_int(parts[0], names[0], ln), [to_float(t, n, ln) for t, n in zip(parts[1:], names[1:])]))
    return out


def parse_thermal_load_file(filepath: str) -> Tuple[Dict[int, Any], Dict[int, np.ndarray]]:
    """``(expansions, loads)``: ``{material_id: HygrothermalProperties}`` and
    ``{element_id: (6,)}`` in the order of ``THERMAL_COMPONENTS``."""
    HygrothermalProperties = section_import("solid.material", "HygrothermalProperties")   # LCM's, as the provider takes it
    blocks = split_blocks(preprocess_lines(filepath), [EXPANSION_HEADER, LOAD_HEADER])
    for h in (EXPANSION_HEADER, LOAD_HEADER):
        if h not in blocks:
            raise ValueError(f"Missing {h} block in {filepath}")
    expansions: Dict[int, Any] = {}
    for mid, v in _rows(blocks[EXPANSION_HEADER], _EXPANSION_COLUMNS, (4, 7), EXPANSION_HEADER):
        if mid in expansions:
            raise ValueError(f"{THERMAL_LOAD_FILE}: duplicate material_id {mid}")
        a, b = v[:3], v[3:] or [0.0, 0.0, 0.0]
        expansions[mid] = HygrothermalProperties(*a, *b)
    loads: Dict[int, np.ndarray] = {}
    for eid, v in _rows(blocks[LOAD_HEADER], _LOAD_COLUMNS, (2, 3, 4, 5, 6, 7), LOAD_HEADER):
        loads[eid] = loads.get(eid, np.zeros(6)) + np.r_[v, np.zeros(6 - len(v))]
    return expansions, loads
