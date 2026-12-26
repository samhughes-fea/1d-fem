# Silence deprecated [Modal] / legacy [Type] parser warnings unless a test clears this.
import os
from pathlib import Path

import pytest

os.environ.setdefault("FEM_SILENCE_LEGACY_SIMULATION_SETTINGS_WARNINGS", "1")
# Check the formulation cache's shape functions strictly in every test run, local or CI.
os.environ.setdefault("FEM_FORMULATION_CACHE_STRICT_SHAPE", "1")

SLOW = frozenset(
    line.strip() for line in Path(__file__).with_name("slow_tests.txt").read_text(encoding="utf-8").splitlines()
    if line.strip() and not line.startswith("#")
)
"""Node ids, without parameters, of the tests marked ``slow`` (tests/slow_tests.txt)."""


def pytest_collection_modifyitems(items):
    for item in items:
        if item.nodeid.split("[")[0] in SLOW:
            item.add_marker(pytest.mark.slow)
