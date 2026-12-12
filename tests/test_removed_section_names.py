"""No code here uses a section-model name that is deprecated for removal.

anisotropic-section-model 0.22.0 removes ``PlyMaterial``, ``Ply`` (its thin-walled one),
``PlyStrength``, ``solid.bond_matrix`` and ``SolidSection(taper_rates=)``, and 1.0 removes
the old ``thin_walled.ThinWalledSection`` and ``thin_walled.Wall`` names. A use anywhere
in the repository (library, tests, examples, validation, scripts) would break on that
release, often in a path CI does not run, so this scans the source instead.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TREES = ("src", "tests", "examples", "validation", "verification", "scripts")

_IMPORT = r"from\s+anisotropic_section_model{module}\s+import\s+(?P<names>\([^)]*\)|[^\n]*)"
_REMOVED_IMPORTS = {
    r"\.thin_walled(\.laminate)?": ("Ply", "PlyMaterial", "ThinWalledSection", "Wall"),
    r"(\.ply_failure)?": ("PlyStrength",),
    r"\.solid(\.material)?": ("bond_matrix",),
}
_REMOVED_CALLS = (
    re.compile(r"\bPlyMaterial\s*\("),
    re.compile(r"\bPlyStrength\s*\("),
    re.compile(r"\bSolidSection\s*\([^)]*\btaper_rates\s*="),
)


def _uses(text: str):
    for module, names in _REMOVED_IMPORTS.items():
        for m in re.finditer(_IMPORT.format(module=module), text):
            imported = {n.split(" as ")[0].strip() for n in m.group("names").strip("()").split(",")}
            yield from sorted(imported & set(names))
    for pattern in _REMOVED_CALLS:
        if pattern.search(text):
            yield pattern.pattern


def test_no_removed_section_model_names():
    this = Path(__file__).resolve()
    found = []
    for tree in TREES:
        for path in sorted((ROOT / tree).rglob("*.py")):
            if path.resolve() == this:
                continue
            for name in _uses(path.read_text(encoding="utf-8")):
                found.append(f"{path.relative_to(ROOT)}: {name}")
    assert not found, "section-model names deprecated for removal:\n" + "\n".join(found)
