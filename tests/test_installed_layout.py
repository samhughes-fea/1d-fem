"""The package works installed, not only from a source checkout.

No module under ``src/onedfem`` edits ``sys.path`` or finds the repository by walking
up from its own file: where jobs and results live is ``onedfem.paths`` alone
(``ONEDFEM_PROJECT_ROOT``, else the checkout, else the working directory), and nothing
writes beside the installed code.
"""

from __future__ import annotations

import re
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src" / "onedfem"
PATHS = SRC / "paths.py"


def _offenders(pattern: str) -> list[str]:
    rx = re.compile(pattern)
    return [f"{p.relative_to(SRC.parent)}:{i}" for p in sorted(SRC.rglob("*.py")) if p != PATHS
            for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1)
            if rx.search(line) and not line.lstrip().startswith("#")]


def test_no_module_edits_sys_path():
    assert _offenders(r"sys\.path\.(append|insert)") == []


def test_no_module_walks_up_to_the_checkout():
    assert _offenders(r"__file__\)\.resolve\(\)\.parents\[|\.parents\[[3-9]\]") == []


def test_no_figures_are_written_beside_the_code():
    assert _offenders(r"SCRIPT_DIR\s*/") == []
