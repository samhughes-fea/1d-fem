"""The worked examples' layout, numbers, Repositories used tables and docs pages.

Every example is ``examples/<group>/NN_name/`` with a ``run.py`` and a ``README.md``; the
number ``NN`` is unique in the repository. Each README opens with a **Repositories used**
table, and the table names exactly the suite repositories the example's code imports
(followed through the local modules it imports), at the tags ``requirements/`` pins.
A blade looked up in the blade database needs a ``data`` row. Each example has a page in
the worked-examples part of the site and a row in V19.
"""

from __future__ import annotations

import ast
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
SHARED = EXAMPLES / "_shared"

#: top-level import name -> the repository that owns it
OWNERS = {
    "onedfem": "1d-fem",
    "anisotropic_section_model": "anisotropic-section-model",
    "laminate_constitutive_model": "laminate-constitutive-model",
    "implicit_geometry_kernel": "implicit-geometry-kernel",
    "shell_fem": "shell-fem",
    "plybook": "plybook",
}
#: a call that reads the blade database, and the repository that row names
DATABASE_CALL = "catalogue_input("
DATABASE = "blade database"
ROLES = {"model", "input", "reference", "data"}
HEADER = ["Repository", "Role", "Version", "What the example takes from it"]

FOLDER = re.compile(r"^(\d{2})_[a-z0-9_]+$")
GROUP = re.compile(r"^[a-z][a-z0-9_]*$")


def _examples() -> list[Path]:
    return sorted(p.parent for p in EXAMPLES.glob("*/*/run.py") if not p.parent.parent.name.startswith("_"))


def _pins() -> dict[str, str]:
    """Repository -> the tag ``requirements/*.txt`` pins it at (``pyproject.toml`` holds ranges), or
    the first seven characters of a commit pinned until a release has the change."""
    text = "\n".join(p.read_text(encoding="utf-8") for p in sorted((ROOT / "requirements").glob("*.txt")))
    return {m.group(1): m.group(2) for m in
            re.finditer(r"github\.com/samhughes-fea/([\w-]+)@(v[\d.]+|[0-9a-f]{7})", text)}


def _table(readme: Path) -> list[dict[str, str]]:
    """The rows of the README's opening Repositories used table."""
    lines = readme.read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith("# "), f"{readme}: the first line is the title"
    body = [ln for ln in lines[1:] if ln.strip()]
    assert body and body[0] == "## Repositories used", \
        f"{readme}: the README must open with '## Repositories used' straight after its title"
    rows = []
    for ln in body[1:]:
        if not ln.startswith("|"):
            break
        rows.append([c.strip() for c in ln.strip().strip("|").split("|")])
    assert rows and rows[0] == HEADER, f"{readme}: the table's columns are {HEADER}"
    out = []
    for cells in rows[2:]:
        assert len(cells) == len(HEADER), f"{readme}: row {cells}"
        name = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", cells[0]).split(" (")[0].strip()
        out.append({"repository": name, "role": cells[1], "version": cells[2], "takes": cells[3]})
    return out


def _local_module(name: str, search: list[Path]) -> Path | None:
    for d in search:
        if (d / f"{name}.py").is_file():
            return d / f"{name}.py"
    return None


def _imports(example: Path) -> tuple[set[str], set[Path]]:
    """Top-level names the example imports, following the local modules it imports."""
    search = [example, example.parent, SHARED]
    todo = sorted(example.glob("*.py"))
    seen: set[Path] = set()
    names: set[str] = set()
    while todo:
        path = todo.pop()
        if path in seen:
            continue
        seen.add(path)
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                tops = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                tops = [node.module.split(".")[0]]
            else:
                continue
            for top in tops:
                names.add(top)
                local = _local_module(top, search)
                if local is not None:
                    todo.append(local)
    return names, seen


EXAMPLE_DIRS = _examples()
IDS = [p.relative_to(EXAMPLES).as_posix() for p in EXAMPLE_DIRS]


def test_examples_found():
    assert len(EXAMPLE_DIRS) >= 10


def test_top_level_holds_only_groups():
    for p in EXAMPLES.iterdir():
        if p.is_file():
            assert p.name in {"README.md", ".gitignore", "run_all.py"}, f"{p}: files go in an example or _shared/"
        elif p.name not in {"_shared", "__pycache__"}:
            assert GROUP.match(p.name), f"{p}: a group folder is lower_snake_case"
            for q in p.iterdir():
                if q.name != "__pycache__":
                    assert q.is_dir() and FOLDER.match(q.name), f"{q}: a group holds only NN_name/ folders"


def test_figures_in_figures_folder():
    """Committed figures sit in the example's figures/ folder, not beside its README."""
    for d in EXAMPLE_DIRS:
        stray = sorted(p.name for p in d.glob("*.png"))
        assert not stray, f"{d}: figures go in figures/: {stray}"


def test_blade_database_results_are_not_committed():
    """No figure or result computed from the blade database is tracked (guidelines decision G-0026)."""
    folders = [d for d in EXAMPLE_DIRS if any(r["role"] == "data" for r in _table(d / "README.md"))]
    folders.append(ROOT / "validation" / "iea15mw_sections")
    if shutil.which("git") is None or not (ROOT / ".git").exists():
        pytest.skip("needs a git checkout")
    tracked = subprocess.run(["git", "ls-files", "--", *(str(d) for d in folders)],
                             cwd=ROOT, capture_output=True, text=True, check=True).stdout
    results = [f for f in tracked.splitlines() if not f.endswith((".py", "README.md", ".gitignore"))]
    assert not results, f"computed from the blade database, so keep it out of the repository: {results}"


def test_numbers_unique():
    numbers = [FOLDER.match(p.name).group(1) for p in EXAMPLE_DIRS]
    dupes = sorted({n for n in numbers if numbers.count(n) > 1})
    assert not dupes, f"example numbers used twice: {dupes}"


@pytest.mark.parametrize("example", EXAMPLE_DIRS, ids=IDS)
def test_readme_title_carries_number(example):
    number = FOLDER.match(example.name).group(1)
    title = (example / "README.md").read_text(encoding="utf-8").splitlines()[0]
    assert title.startswith(f"# Example {number}: "), f"{example}: title {title!r}"


@pytest.mark.parametrize("example", EXAMPLE_DIRS, ids=IDS)
def test_repositories_used_matches_imports(example):
    rows = _table(example / "README.md")
    names, sources = _imports(example)
    imported = {OWNERS[n] for n in names if n in OWNERS}
    for r in rows:
        roles = {x.strip() for x in r["role"].split(",")}
        assert roles and roles <= ROLES, f"{example}: role {r['role']!r} is not one of {sorted(ROLES)}"
    code_rows = {r["repository"] for r in rows if r["role"] != "data"}
    assert code_rows == imported, (
        f"{example}: the table lists {sorted(code_rows)}, the code imports from {sorted(imported)}")
    uses_database = any(DATABASE_CALL in p.read_text(encoding="utf-8") for p in sources)
    data_rows = {r["repository"] for r in rows if r["role"] == "data"}
    assert (DATABASE in data_rows) == uses_database, (
        f"{example}: a {DATABASE} data row is needed exactly when the example reads the blade database")


@pytest.mark.parametrize("example", EXAMPLE_DIRS, ids=IDS)
def test_repositories_used_versions_are_the_pins(example):
    pins = _pins()
    for r in _table(example / "README.md"):
        if r["repository"] == "1d-fem":
            assert r["version"] == "this checkout"
        elif r["role"] != "data":
            assert r["version"] == pins.get(r["repository"]), (
                f"{example}: {r['repository']} at {r['version']}, requirements/ pins {pins.get(r['repository'])}")


@pytest.mark.parametrize("example", EXAMPLE_DIRS, ids=IDS)
def test_example_has_site_page_and_v_row(example):
    rel = example.relative_to(ROOT).as_posix()
    gallery = (ROOT / "docs" / "examples" / "index.md").read_text(encoding="utf-8")
    assert f"/{rel}/README\n" in gallery, f"{rel}: add its README to a toctree in docs/examples/index.md"
    assert f"({rel.split('/', 1)[1]}/README.md)" in (EXAMPLES / "README.md").read_text(encoding="utf-8"), \
        f"{rel}: add a row to examples/README.md"
    v19 = (ROOT / "docs" / "v" / "V19_worked_examples.md").read_text(encoding="utf-8")
    assert f"(/{rel}/README.md)" in v19, f"{rel}: add its check to docs/v/V19_worked_examples.md"


def test_import_scan_follows_shared_modules():
    """The scan sees what a shared module imports, not only the script."""
    names, _ = _imports(EXAMPLES / "thin_walled" / "01_box_spar")
    assert "laminate_constitutive_model" in names  # imported in _shared/thin_walled_jobs.py only


if __name__ == "__main__":  # pragma: no cover
    sys.exit(pytest.main([__file__, "-q"]))
