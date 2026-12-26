"""The V manual's worked-examples table is built from the examples' saved results."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _module():
    spec = importlib.util.spec_from_file_location("v19_checks", ROOT / "scripts" / "v19_checks.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_v19_table_matches_saved_results():
    mod = _module()
    text = mod.V19.read_text(encoding="utf-8")
    assert mod.render(text) == text, "docs/v/V19_worked_examples.md is out of date: run python scripts/v19_checks.py"


def test_every_example_records_passing_checks():
    mod = _module()
    for number, name, rel, summary in mod.examples():
        if mod.reads_database(rel):
            continue  # its results stay out of the repository (test_example_layout)
        rows = summary.get("checks", [])
        assert rows, f"example {number} ({rel}) records no checks in its summary.json"
        assert all(r["passed"] for r in rows), f"example {number}: {[r['check'] for r in rows if not r['passed']]}"
