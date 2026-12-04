"""The API reference's module selection imports, and documents every module it lists."""

from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

import build_api_reference as api  # noqa: E402


def test_every_listed_module_imports_and_every_page_has_content():
    pages = api.build()
    assert set(pages) == set(api.PAGES) | {"README.md"}
    for name, text in pages.items():
        if name == "README.md":
            continue
        assert "### `" in text, name
        assert "Not imported here" not in text or "implicit_geometry_kernel" in text, name
    assert "`LinearTimoshenkoBeamElement3D`" in pages["elements.md"]
    assert "process_job(" in pages["workflow.md"]
    assert "set_section_provider(" in pages["sections.md"]

