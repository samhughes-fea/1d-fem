"""The suite packages are declared by version range, and the exact tags sit inside them.

``pyproject.toml`` says which versions of anisotropic-section-model,
laminate-constitutive-model and implicit-geometry-kernel this 1d-fem works with, as
ranges; ``requirements/`` holds the exact tags CI and a development install use, or a full
commit until a needed change is released, whose version is the installed package's. A direct
URL in ``pyproject.toml`` would make pip refuse a consumer that pins the same package at
another commit or tag (PK-001), so none is allowed there.
"""

from __future__ import annotations

import importlib.metadata
import re
import tomllib
from pathlib import Path

import pytest

specifiers = pytest.importorskip("packaging.specifiers")
requirements = pytest.importorskip("packaging.requirements")
version = pytest.importorskip("packaging.version")

ROOT = Path(__file__).resolve().parents[1]
SUITE = ("anisotropic-section-model", "laminate-constitutive-model", "implicit-geometry-kernel")


def _declared():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    lines = list(project["dependencies"])
    for extra in project.get("optional-dependencies", {}).values():
        lines += list(extra)
    return [requirements.Requirement(line) for line in lines]


def _pinned():
    """``{name: version}`` of every suite package pinned in ``requirements/*.txt``."""
    out = {}
    for path in sorted((ROOT / "requirements").glob("*.txt")):
        for line in path.read_text(encoding="utf-8").splitlines():
            line = line.split("#", 1)[0].strip()
            m = re.match(r"([A-Za-z0-9_.-]+)\s*@\s*git\+\S+@(?:v(\d+\.\d+\.\d+)|[0-9a-f]{40})$", line)
            if m and m.group(1) in SUITE:
                out[m.group(1)] = m.group(2) or importlib.metadata.version(m.group(1))
    return out


def test_pyproject_names_no_direct_url():
    direct = [str(r) for r in _declared() if r.url]
    assert not direct, f"pyproject.toml pins by URL, which conflicts with a consumer's lock: {direct}"


def test_every_suite_package_has_a_bounded_range():
    declared = {r.name: r.specifier for r in _declared() if r.name in SUITE}
    assert set(declared) == set(SUITE)
    for name, spec in declared.items():
        ops = {s.operator for s in spec}
        assert ">=" in ops and "<" in ops, f"{name}: give a floor and a cap, not {spec}"


def test_requirement_tags_lie_in_the_declared_ranges():
    declared = {r.name: r.specifier for r in _declared() if r.name in SUITE}
    pinned = _pinned()
    assert set(pinned) == set(SUITE), f"requirements/ should pin every suite package by tag or commit: {sorted(pinned)}"
    for name, tag in pinned.items():
        assert version.Version(tag) in declared[name], f"{name} v{tag} is outside {declared[name]}"
