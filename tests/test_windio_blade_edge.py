"""The windIO blade of examples 29 and 30 is lofted with a pinched trailing edge (EX-007).

Check type: numerics (code behaviour). The geometry kernel's default edge is ``"medial"``
since 0.9.15, and a layered job on a medial edge leaves out the trailing-edge bond (#362),
so ``_shared/windio_blade.blade`` must name ``"pinch"``. The kernel's readers are replaced
by stand-ins that record their arguments, so no blade file is needed.
"""

import os
import sys

import pytest

kernel_blade = pytest.importorskip("implicit_geometry_kernel.blade")
plybook_windio = pytest.importorskip("plybook.windio")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "examples", "_shared"))
import windio_blade  # noqa: E402


def test_the_blade_is_lofted_with_a_pinched_trailing_edge(monkeypatch):
    seen = {}
    doc = {"materials": [], "components": {"blade": {"structure": {"layers": []}}}}

    def loft(d, **kw):
        seen.update(kw)
        return "geometry"

    monkeypatch.setattr(kernel_blade, "read_windio_document", lambda path: doc)
    monkeypatch.setattr(kernel_blade, "blade_from_windio", loft)
    monkeypatch.setattr(kernel_blade, "layer_extents_from_windio", lambda d, g: ([], []))
    monkeypatch.setattr(plybook_windio, "book_from_windio", lambda m, l: "book")
    assert windio_blade.blade("made-up.yaml") == (doc, "geometry", [], "book")
    assert seen.get("trailing_edge") == "pinch"
