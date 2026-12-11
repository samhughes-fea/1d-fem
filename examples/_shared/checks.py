"""Checks of a worked example against its references.

Every example ends by comparing its headline numbers with a reference: a closed form, an
independent solution written in the example, or an external solver's result committed
beside it. Each comparison is a :class:`Check`. ``record`` writes them into the example's
``summary.json`` (key ``"checks"``), from which ``scripts/v19_checks.py`` builds the table
of the V manual's worked-examples page, so no number there is typed by hand. ``enforce``
prints them and raises :class:`CheckFailed` when one is out of tolerance; the scripts call
it when run directly, so ``examples/run_all.py`` fails on a drifted example.

Two kinds of check:

- against a reference value: passes when ``|value / reference - 1| <= tolerance``;
- a bound (``reference=None``): passes when ``|value| <= tolerance``, for errors that are
  already a difference from a reference (largest error over a sweep, say).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Iterable, List, Optional


class CheckFailed(AssertionError):
    """A worked example's result is out of tolerance against its reference."""


@dataclass(frozen=True)
class Check:
    """One comparison of a worked example with its reference.

    ``value`` and ``reference`` are in SI units; ``scale`` and ``unit`` are only for the
    printed and V19 forms (``scale=1e3, unit="mm"`` shows metres as millimetres).
    """

    check: str
    value: float
    reference: Optional[float]
    tolerance: float
    source: str
    unit: str = ""
    scale: float = 1.0
    digits: int = 4

    @property
    def error(self) -> Optional[float]:
        """``value / reference - 1``, or None for a bound."""
        if self.reference is None:
            return None
        return self.value / self.reference - 1.0

    @property
    def passed(self) -> bool:
        if self.reference is None:
            return abs(self.value) <= self.tolerance
        return abs(self.error) <= self.tolerance


def record(summary: dict, checks: Iterable[Check]) -> dict:
    """Store ``checks`` in ``summary["checks"]`` (with their error and pass state); returns ``summary``."""
    rows = []
    for c in checks:
        row = asdict(c)
        for k in ("value", "reference", "tolerance", "scale"):
            row[k] = None if row[k] is None else float(row[k])
        row.update(error=None if c.error is None else float(c.error), passed=bool(c.passed))
        rows.append(row)
    summary["checks"] = rows
    return summary


def show(value: float, scale: float = 1.0, unit: str = "", digits: int = 4) -> str:
    """``value`` scaled, to ``digits`` significant figures, with its unit."""
    text = f"{value * scale:.{digits}g}"
    if "e" in text:
        mant, exp = text.split("e")
        sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
        text = f"{mant} × 10{str(int(exp)).translate(sup)}"
    return f"{text} {unit}".strip()


def tolerance_text(row: dict) -> str:
    """The tolerance as the V19 table shows it."""
    if row["reference"] is None:
        return "≤ " + show(row["tolerance"], row["scale"], row["unit"], 2)
    return f"± {100 * row['tolerance']:.3g} %"


def enforce(summary: dict) -> None:
    """Print the checks of ``summary`` and raise :class:`CheckFailed` if any is out of tolerance."""
    rows: List[dict] = summary.get("checks", [])
    if not rows:
        raise CheckFailed("the example recorded no checks")
    width = max(len(r["check"]) for r in rows)
    print("\nChecks against the references")
    for r in rows:
        ref = "" if r["reference"] is None else show(r["reference"], r["scale"], r["unit"], r["digits"])
        val = show(r["value"], r["scale"], r["unit"], r["digits"])
        state = "pass" if r["passed"] else "FAIL"
        print(f"  {state}  {r['check']:<{width}}  {val:>16}  {ref:>16}  {tolerance_text(r)}")
    failed = [r["check"] for r in rows if not r["passed"]]
    if failed:
        raise CheckFailed("out of tolerance: " + "; ".join(failed))
