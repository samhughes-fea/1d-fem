"""Build the checks table of ``docs/v/V19_worked_examples.md`` from the examples' saved results.

Every worked example records its checks against its references in its ``summary.json``
(``examples/_shared/checks.py``). This script writes them into V19 between the
``<!-- checks:start -->`` and ``<!-- checks:end -->`` markers, so no number on that page is
typed by hand. ``tests/test_v19_checks.py`` fails when the page and the saved results differ.

An example that reads the blade database commits no results (guidelines decision G-0026), so
its row only says so; a ``summary.json`` left on this machine by a run is not read.

Usage, from the repository root::

    python scripts/v19_checks.py            # rewrite the table
    python scripts/v19_checks.py --check    # exit 1 if the page is out of date
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
V19 = ROOT / "docs" / "v" / "V19_worked_examples.md"
#: how a README's Repositories used table names the private blade database
DATABASE_ROW = "| blade database"
NOT_COMMITTED = "checks run with the blade database; results are not committed"
START, END = "<!-- checks:start -->", "<!-- checks:end -->"

sys.path.insert(0, str(EXAMPLES / "_shared"))
from checks import show, tolerance_text  # noqa: E402


def examples() -> list:
    """``(number, title, README path relative to the root, summary)`` of every example, in order."""
    out = []
    for readme in sorted(EXAMPLES.glob("*/[0-9][0-9]_*/README.md"), key=lambda p: p.parent.name):
        title = readme.read_text(encoding="utf-8").splitlines()[0]
        m = re.match(r"#\s*Example\s+(\d+):\s*(.+)", title)
        number, name = (m.group(1), m.group(2).strip()) if m else (readme.parent.name[:2], readme.parent.name[3:])
        summary_path = readme.parent / "summary.json"
        summary = json.loads(summary_path.read_text(encoding="utf-8")) if summary_path.exists() else {}
        out.append((number, name[:1].upper() + name[1:], readme.relative_to(ROOT).as_posix(), summary))
    return out


def reads_database(readme: str) -> bool:
    """Whether an example (its README path relative to the root) reads the blade database."""
    return DATABASE_ROW in (ROOT / readme).read_text(encoding="utf-8")


def table() -> str:
    lines = [
        "| # | Example | Check | 1d-fem | Reference | Tolerance | Result | Reference from |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for number, name, rel, summary in examples():
        if reads_database(rel):
            lines.append(f"| {number} | [{name}](/{rel}) | {NOT_COMMITTED} | | | | | see the README |")
            continue
        rows = summary.get("checks", [])
        if not rows:
            lines.append(f"| {number} | [{name}](/{rel}) | no checks recorded | | | | | |")
            continue
        for i, r in enumerate(rows):
            head = f"| {number} | [{name}](/{rel}) " if i == 0 else "| | "
            ref = "" if r["reference"] is None else show(r["reference"], r["scale"], r["unit"], r["digits"])
            val = show(r["value"], r["scale"], r["unit"], r["digits"])
            lines.append(
                head + f"| {r['check']} | {val} | {ref} | {tolerance_text(r)} | "
                f"{'pass' if r['passed'] else '**fail**'} | {r['source']} |"
            )
    return "\n".join(lines)


def render(text: str) -> str:
    """``text`` (the V19 page) with its checks table rebuilt."""
    a, b = text.index(START) + len(START), text.index(END)
    return text[:a] + "\n" + table() + "\n" + text[b:]


def main(argv: list) -> int:
    text = V19.read_text(encoding="utf-8")
    new = render(text)
    if "--check" in argv:
        if new != text:
            print("docs/v/V19_worked_examples.md is out of date: run python scripts/v19_checks.py")
            return 1
        return 0
    V19.write_text(new, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
