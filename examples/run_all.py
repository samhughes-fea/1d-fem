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
set ``full`` and run them all. It also runs the examples as parallel shards: with
``EXAMPLES_SHARDS`` above 1 only share ``EXAMPLES_SHARD`` (from 1) runs, balanced by
``RUN_TIMES``, so every example runs in exactly one shard.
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

#: rough seconds of each example in a CI run (December 2026), used only to balance the
#: shards; one not listed counts as ``DEFAULT_RUN_TIME``
RUN_TIMES = {
    "01": 35, "02": 166, "03": 120, "04": 307, "05": 36, "06": 117, "07": 130, "08": 137, "09": 111, "10": 309,
    "11": 1, "12": 50, "13": 5, "14": 19, "15": 3, "16": 77, "17": 48, "18": 38, "19": 98, "20": 140,
    "21": 174, "22": 90, "23": 10, "24": 8, "25": 27, "26": 64, "27": 330, "28": 297, "29": 1, "30": 1,
}
DEFAULT_RUN_TIME = 60


def scripts() -> list:
    """``run.py`` of every example, in number order."""
    found = [p for p in HERE.glob("*/[0-9][0-9]_*/run.py") if not p.parent.parent.name.startswith("_")]
    return sorted(found, key=lambda p: p.parent.name)


def shard_of(found: list, shard: int, shards: int) -> list:
    """The scripts of one shard (1-based) of ``shards``: longest first onto the least loaded."""
    if not 1 <= shard <= shards:
        raise SystemExit(f"EXAMPLES_SHARD {shard} is not between 1 and {shards}")
    load = [0.0] * shards
    owner = {}
    for script in sorted(found, key=lambda s: (-RUN_TIMES.get(s.parent.name[:2], DEFAULT_RUN_TIME), s.parent.name)):
        i = min(range(shards), key=lambda k: (load[k], k))
        load[i] += RUN_TIMES.get(script.parent.name[:2], DEFAULT_RUN_TIME)
        owner[script] = i
    return [s for s in found if owner[s] == shard - 1]


def main(argv: list) -> int:
    lane = os.environ.get("EXAMPLES_LANE", "full")
    wanted = set(argv)
    passed, failed, skipped = [], [], []
    chosen = [s for s in scripts() if not wanted or s.parent.name[:2] in wanted]
    left_out = [s.parent.name for s in chosen if not wanted and lane == "fast" and s.parent.name[:2] in SLOW]
    chosen = [s for s in chosen if s.parent.name not in left_out]
    shards = int(os.environ.get("EXAMPLES_SHARDS") or 1)
    if shards > 1:
        shard = int(os.environ.get("EXAMPLES_SHARD") or 0)
        chosen = shard_of(chosen, shard, shards)
        print(f"Shard {shard} of {shards}: {', '.join(s.parent.name[:2] for s in chosen) or 'no examples'}")
    for script in chosen:
        name = script.parent.name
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
