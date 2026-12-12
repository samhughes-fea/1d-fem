#!/usr/bin/env python3
"""Run every worked example and report which passed its checks.

Usage, from the repository root::

    python examples/run_all.py                 # every example
    python examples/run_all.py 03 09           # only these numbers
    EXAMPLES_LANE=fast python examples/run_all.py

Each ``examples/<group>/NN_name/run.py`` runs in its own process, as a script, so it ends
by checking its results against its references (``_shared/checks.py``) and exits non-zero
when one is out of tolerance. An example that needs private data or a program that is not
installed prints ``Skipped: ...`` and exits cleanly; it is counted as skipped.

The shared CI sets ``EXAMPLES_LANE=fast`` on a pull request, which leaves out the
examples in ``SLOW`` (over about a minute each); ``main``, the nightly run and ``full-ci``
set ``full`` and run them all.
"""

from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

#: examples over about a minute (numbers), left out of the fast lane
SLOW = {"02", "03", "04", "05", "06", "07", "08", "10", "19", "20", "21", "22", "27", "28", "29", "30"}


def scripts() -> list:
    """``run.py`` of every example, in number order."""
    found = [p for p in HERE.glob("*/[0-9][0-9]_*/run.py") if not p.parent.parent.name.startswith("_")]
    return sorted(found, key=lambda p: p.parent.name)


def main(argv: list) -> int:
    lane = os.environ.get("EXAMPLES_LANE", "full")
    wanted = set(argv)
    passed, failed, skipped, left_out = [], [], [], []
    for script in scripts():
        name = script.parent.name
        number = name[:2]
        if wanted and number not in wanted:
            continue
        if not wanted and lane == "fast" and number in SLOW:
            left_out.append(name)
            continue
        print(f"\n=== {script.parent.parent.name}/{name} ===", flush=True)
        start = time.perf_counter()
        proc = subprocess.run(
            [sys.executable, str(script)],
            cwd=ROOT,
            capture_output=True,
            text=True,
            env=dict(os.environ, MPLBACKEND="Agg"),
        )
        took = time.perf_counter() - start
        out = proc.stdout
        tail = out[out.find("Checks against the references") :] if "Checks against" in out else out[-2000:]
        print(tail.rstrip())
        if proc.returncode != 0:
            print(proc.stderr[-4000:].rstrip())
            failed.append(name)
            state = "FAILED"
        elif any(line.startswith("Skipped:") for line in out.splitlines()):
            skipped.append(name)
            state = "skipped"
        else:
            passed.append(name)
            state = "passed"
        print(f"--- {state} in {took:.0f} s", flush=True)
    print(
        f"\n{len(passed)} passed, {len(failed)} failed, {len(skipped)} skipped"
        + (f", {len(left_out)} left out of the {lane} lane" if left_out else "")
    )
    if failed:
        print("failed: " + ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
