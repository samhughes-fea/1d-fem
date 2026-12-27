"""The section provider's names that 1d-fem names in strings (``onedfem.sections``).

1d-fem takes the provider's modules at run time, ``section_import("thin_walled", "WallLaminate")``,
so no import statement shows what it uses and the API checks cannot see these paths. This test
reads every ``section_import`` and ``section_module`` call in the library, the examples and the
validation cases, and checks that:

- each call names its module and names as plain strings, and each module and name is in
  ``PROVIDER_MODULES``, so ``check_section_provider`` checks everything 1d-fem uses;
- every module and name in ``PROVIDER_MODULES`` is used by some call;
- a name the provider's ``thin_walled`` or ``solid`` package lists in its ``__all__`` is taken
  from the package, not from the module behind it;
- the provider has them all.

Tests are left out: they may reach the provider's internals to check 1d-fem against them.
"""

from __future__ import annotations

import ast
import importlib
import warnings
from pathlib import Path

import pytest

from onedfem.sections import DEFAULT_SECTION_PROVIDER, PROVIDER_MODULES, check_section_provider

ROOT = Path(__file__).resolve().parents[1]
SCANNED = ("src", "examples", "validation")
CALLS = ("section_import", "section_module")
#: the provider's packages whose doors name what they export
DOORS = ("thin_walled", "solid")
#: where the module argument may be a variable: the two functions themselves and the contract check
DYNAMIC = {Path("src/onedfem/sections.py")}


def _literal_call(node):
    """``(function, module, names)`` of a ``section_import`` / ``section_module`` call; module and
    names are None when they are not plain strings; None when ``node`` is another call."""
    if not isinstance(node, ast.Call):
        return None
    func = node.func.id if isinstance(node.func, ast.Name) else getattr(node.func, "attr", None)
    if func not in CALLS:
        return None
    args = node.args
    if args and all(isinstance(a, ast.Constant) and isinstance(a.value, str) for a in args):
        return func, args[0].value, tuple(a.value for a in args[1:])
    return func, None, None


def _module_attributes(scope, call_node, module):
    """Names read as plain attributes of ``section_module(module)`` in ``scope``: directly
    (``section_module("axes").from_swapped``) or through a local name it is assigned to.
    ``getattr(..., default)`` reads an optional name and is not counted."""
    held = {t.id for node in ast.walk(scope) if isinstance(node, ast.Assign) and node.value is call_node
            for t in node.targets if isinstance(t, ast.Name)}
    for node in ast.walk(scope):
        if isinstance(node, ast.Attribute) and (node.value is call_node or
                                                (isinstance(node.value, ast.Name) and node.value.id in held)):
            yield node.attr


def _calls():
    """(file, line, module or None, names) for every call of ``section_import`` / ``section_module``;
    for ``section_module`` the names are the attributes read from the module."""
    for top in SCANNED:
        for path in sorted((ROOT / top).rglob("*.py")):
            text = path.read_text(encoding="utf-8-sig")
            if not any(c in text for c in CALLS):
                continue
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", SyntaxWarning)
                tree = ast.parse(text, filename=str(path))
            scopes = [n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]
            for node in ast.walk(tree):
                found = _literal_call(node)
                if found is None:
                    continue
                func, module, names = found
                if module is not None and func == "section_module":
                    scope = min((s for s in scopes if s.lineno <= node.lineno <= s.end_lineno),
                                key=lambda s: s.end_lineno - s.lineno, default=tree)
                    names = tuple(sorted(set(_module_attributes(scope, node, module))))
                yield path.relative_to(ROOT), node.lineno, module, names or ()


CALL_LIST = list(_calls())


def test_calls_are_found():
    assert len(CALL_LIST) > 50


def test_every_call_names_plain_strings():
    dynamic = [f"{f}:{line}" for f, line, module, _ in CALL_LIST if module is None and f not in DYNAMIC]
    assert dynamic == [], "a section_import / section_module call whose module or names are not plain strings"


def test_every_name_used_is_in_provider_modules():
    missing = sorted({f"{f}:{line} {module}.{n}" if n else f"{f}:{line} {module}"
                      for f, line, module, names in CALL_LIST if module is not None
                      for n in (names or ("",))
                      if module not in PROVIDER_MODULES or (n and n not in PROVIDER_MODULES[module])})
    assert missing == [], "add these to onedfem.sections.PROVIDER_MODULES"


def test_every_entry_of_provider_modules_is_used():
    used = {(module, n) for _, _, module, names in CALL_LIST if module is not None for n in names}
    modules = {module for _, _, module, _ in CALL_LIST if module is not None}
    stale = sorted(f"{m}.{n}" for m, names in PROVIDER_MODULES.items() for n in names if (m, n) not in used)
    stale += sorted(m for m in PROVIDER_MODULES if m not in modules)
    assert stale == [], "PROVIDER_MODULES lists names no section_import takes"


def test_names_a_package_exports_come_from_the_package():
    provider = pytest.importorskip(DEFAULT_SECTION_PROVIDER)
    behind = []
    for door in DOORS:
        listed = set(getattr(importlib.import_module(f"{provider.__name__}.{door}"), "__all__", ()))
        assert set(PROVIDER_MODULES.get(door, ())) <= listed, f"{door} does not list every name taken from it"
        for module, names in PROVIDER_MODULES.items():
            if module.startswith(door + "."):
                behind += [f"{module}.{n}" for n in names if n in listed]
    assert behind == [], "take these from the package door"


def test_the_provider_has_every_name():
    pytest.importorskip(DEFAULT_SECTION_PROVIDER)
    assert check_section_provider() == []
