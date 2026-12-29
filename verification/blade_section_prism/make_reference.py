"""CalculiX ``C3D20R`` prisms of the public blade-like sections (``sections.py``).

Needs ``ccx`` (CalculiX) on the PATH. Run from the repository root::

    PYTHONPATH=src python verification/blade_section_prism/make_reference.py [tube spar_short spar_long]

Each prism extrudes the section's own 2D mesh; its 6 x 6 comes from the strain energy of the
middle bricks (``validation/iea15mw_sections/prism.py``). Writes ``reference_<case>.json``.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "validation", "iea15mw_sections")]

import prism  # noqa: E402
import sections  # noqa: E402

#: section, length in chords, bricks along it and the bricks whose energy is used
CASES = {"tube": ("tube", 2.0, 40, (13, 27)), "spar_short": ("spar", 0.5, 14, (6, 8)),
         "spar_long": ("spar", 2.0, 40, (16, 24))}


def main(cases=tuple(CASES)) -> None:
    text = subprocess.run(["ccx", "-v"], capture_output=True, text=True).stdout
    version = text.strip().split()[-1]
    for case in cases:
        name, chords, n_along, stations = CASES[case]
        _, mesh = sections.build(name)
        with tempfile.TemporaryDirectory() as work:
            r = prism.section_stiffness(mesh, chords * sections.CHORD, n_along, work, stations=stations)
        out = {"section": name, "length_chords": chords, "n_along": n_along, "stations": list(stations),
               "calculix": version, "n_nodes": r["n_nodes"], "n_elements": r["n_elements"],
               "K": r["stiffness"].tolist()}
        with open(os.path.join(HERE, f"reference_{case}.json"), "w", encoding="utf-8") as f:
            json.dump(out, f, indent=1)
            f.write("\n")
        print(case, "done")


if __name__ == "__main__":
    main(tuple(sys.argv[1:]) or tuple(CASES))
