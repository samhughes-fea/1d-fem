"""matplotlib is the ``plot`` extra: a core install imports every module that does not plot.

The test hides matplotlib in a fresh interpreter and imports every module of
``onedfem``. A module that imports matplotlib when it is imported is a plotting
module: its name says so (``vis``), and it calls ``require_plot()`` first, so
without matplotlib it stops with a message naming the extra. Every other module
must import without matplotlib.
"""

import ast
import importlib
import json
import subprocess
import sys
import warnings
from pathlib import Path

import pytest

import onedfem
from onedfem._extras import require

PACKAGE_DIR = Path(onedfem.__file__).resolve().parent
SRC_DIR = PACKAGE_DIR.parent


def _module_names() -> list[str]:
    names = []
    for path in sorted(PACKAGE_DIR.rglob("*.py")):
        parts = path.relative_to(SRC_DIR).with_suffix("").parts
        if parts[-1] == "__init__":
            parts = parts[:-1]
        names.append(".".join(parts))
    return names


def _parse(path: Path) -> ast.Module:
    # some legacy docstrings hold invalid escapes; that is not this test's concern
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", SyntaxWarning)
        return ast.parse(path.read_text(encoding="utf-8"))


def _imports_matplotlib_at_import(path: Path) -> bool:
    """True if the module imports matplotlib at module level (not inside a function)."""
    tree = _parse(path)
    for node in tree.body:
        if isinstance(node, ast.Import) and any(a.name.split(".")[0] == "matplotlib" for a in node.names):
            return True
        if isinstance(node, ast.ImportFrom) and (node.module or "").split(".")[0] == "matplotlib":
            return True
    return False


def _calls_require_plot_first(path: Path) -> bool:
    """True if a module-level ``require_plot()`` comes before the first module-level matplotlib import."""
    tree = _parse(path)
    for node in tree.body:
        if (
            isinstance(node, ast.Expr)
            and isinstance(node.value, ast.Call)
            and isinstance(node.value.func, ast.Name)
            and node.value.func.id == "require_plot"
        ):
            return True
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module or ""]
            if any(n.split(".")[0] == "matplotlib" for n in names):
                return False
    return False


PLOTTING = {
    ".".join(p.relative_to(SRC_DIR).with_suffix("").parts): p
    for p in sorted(PACKAGE_DIR.rglob("*.py"))
    if _imports_matplotlib_at_import(p)
}

# Runs in a fresh interpreter: matplotlib is hidden, every module is imported, and
# each failure is reported with its type and message.
_IMPORT_ALL = """
import importlib, json, sys
sys.modules["matplotlib"] = None
failed = {}
for name in json.loads(sys.argv[1]):
    try:
        importlib.import_module(name)
    except BaseException as exc:
        failed[name] = [type(exc).__name__, str(exc)]
print(json.dumps(failed))
"""


def test_plotting_modules_are_named_and_guarded():
    """A module that imports matplotlib on import is a ``vis`` module and calls require_plot() first."""
    assert PLOTTING, "no plotting module found: the test no longer sees the visualisers"
    unnamed = [name for name in PLOTTING if "vis" not in name]
    assert not unnamed, f"modules that import matplotlib on import but are not visualisers: {unnamed}"
    unguarded = [name for name, path in PLOTTING.items() if not _calls_require_plot_first(path)]
    assert not unguarded, f"call require_plot() before importing matplotlib in: {unguarded}"


def test_core_install_imports_without_matplotlib(tmp_path):
    """Without matplotlib every non-plotting module imports and each plotting one names the extra."""
    names = _module_names()
    # Some legacy scripts write files where they run, so the interpreter runs in tmp_path.
    result = subprocess.run(
        [sys.executable, "-W", "ignore", "-c", _IMPORT_ALL, json.dumps(names)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=600,
    )
    assert result.returncode == 0, result.stderr
    failed = json.loads(result.stdout.strip().splitlines()[-1])

    core_failures = {name: err for name, err in failed.items() if name not in PLOTTING}
    assert not core_failures, f"modules that need matplotlib but are not plotting modules: {core_failures}"
    for name in PLOTTING:
        assert name in failed, f"{name} imported with matplotlib hidden; is it still a plotting module?"
        kind, message = failed[name]
        assert kind == "ModuleNotFoundError" and "onedfem[plot]" in message, (name, kind, message)


def test_require_names_the_extra():
    with pytest.raises(ModuleNotFoundError, match=r"onedfem\[plot\]") as info:
        require("onedfem_no_such_module", "plot")
    assert info.value.name == "onedfem_no_such_module"


DRAWING_DOORS = [
    path
    for path in sorted((PACKAGE_DIR / "post_processing" / "graphical_visualisers").rglob("__init__.py"))
    if "lazy_names(" in path.read_text(encoding="utf-8")
]


@pytest.mark.parametrize("path", DRAWING_DOORS, ids=lambda path: path.parent.name)
def test_a_drawing_door_loads_each_name_when_it_is_used(path):
    """Each name of a lazy door is the class of a module below it, and no other name is found."""
    pytest.importorskip("matplotlib").use("Agg")
    package = ".".join(path.parent.relative_to(SRC_DIR).parts)
    door = importlib.import_module(package)
    assert door.__all__
    for name in door.__all__:
        found = getattr(door, name)
        assert found.__name__ == name
        assert found.__module__.startswith(package + ".")
    with pytest.raises(AttributeError):
        door.no_such_name
