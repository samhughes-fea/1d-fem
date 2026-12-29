"""Stresses of the public ``spar`` section (``sections.py``) from a CalculiX ``C3D20`` prism.

Needs ``ccx`` (CalculiX) on the PATH, 8 GB and about ten minutes on one core. From the repository root::

    PYTHONPATH=src python verification/blade_section_prism/make_stress_reference.py

The 2D mesh with two rows per ply is extruded into a prism six chords long, loaded so that the
slice at mid-length carries ``sections.STRESS_FORCES``
(``validation/iea15mw_sections/make_interlaminar_reference.py``). Writes the Gauss point stresses
of that slice, in the caps and in the skins over them, to ``reference_spar_stress.json``.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "validation", "iea15mw_sections")]

import make_interlaminar_reference as interlaminar  # noqa: E402
import sections  # noqa: E402

#: shorter prisms and longer bricks shift the shear (README, "Stresses")
LENGTH, N_ALONG = 6.0 * sections.CHORD, 72


def main(out: str = os.path.join(HERE, "reference_spar_stress.json")) -> None:
    _, mesh = sections.build("spar", **sections.STRESS_MESH)
    with tempfile.TemporaryDirectory() as work:
        r = interlaminar.slice_stresses(mesh, LENGTH, N_ALONG, sections.STRESS_FORCES, work)
    caps = [mesh.nodes[c] for c, label in zip(mesh.elements, mesh.labels) if label.startswith("spar_cap")]
    low, high = min(x[:, 0].min() for x in caps), max(x[:, 0].max() for x in caps)
    for e, conn in enumerate(mesh.elements):
        if mesh.labels[e].startswith("shear_web") or not low < mesh.nodes[conn][:, 0].mean() < high:
            r["gauss_stress"][e] = None
    del r["time"]
    version = subprocess.run(["ccx", "-v"], capture_output=True, text=True).stdout.strip().split()[-1]
    with open(out, "w", encoding="utf-8") as f:
        json.dump({"section": "spar", "calculix": version, **r}, f)
        f.write("\n")


if __name__ == "__main__":
    main()
