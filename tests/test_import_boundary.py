"""1d-fem's import boundaries, across the suite and inside the package.

Across the suite: library code imports no other tool, with one exception below.
implicit-geometry-kernel, laminate-constitutive-model, plybook, shell-fem and
anisotropic-section-model may appear in examples, validation and tests (as optional
references), never in ``src/onedfem``; blade geometry is accepted duck typed and sections
come from the section provider at run time (``onedfem.sections``). The exception is
``ALLOWED_SIBLING_NAMES``: names library code takes from a sibling's public door
(``from laminate_constitutive_model import HygrothermalProperties``), where the provider
keeps the name internal and AGENTS.md rule 17 lets 1d-fem import the laminate model. bem and rotor-dynamics are not
imported either: rotor-dynamics is in a higher layer of the suite (``layer`` in the
guidelines' repos.yml) and takes 1d-fem's modes as arrays.

Inside the package, the top-level subpackages form down-only layers (drawn in
ARCHITECTURE.md); a subpackage imports only subpackages in a lower layer:

    5  workflow_orchestrator, interfaces
    4  simulation_runner
    3  processing
    2  post_processing
    1  pre_processing
    0  paths, sections, stage_log, _extras

``post_processing`` sits below ``processing``: it reads result files and needs only
the job's input, while ``processing`` uses its station geometry (``stations``).

``interfaces`` holds adapters from other repositories' data; the core never imports
it. Every import is checked, including ones inside functions, except the ones listed
in ``KNOWN_UPWARD``, which are to go.
"""

import ast
import functools
import importlib
import warnings
from pathlib import Path

import pytest

PACKAGE = "onedfem"
SRC = Path(__file__).resolve().parents[1] / "src" / PACKAGE
SIBLINGS = ("implicit_geometry_kernel", "laminate_constitutive_model", "plybook", "shell_fem", "anisotropic_section_model",
            "bem", "rotor_dynamics", "composite_laminate_model", "laminate_fem", "laminate_modelling_package")
# (sibling door, name): the only sibling imports library code may make, each from the door itself
ALLOWED_SIBLING_NAMES = {
    ("laminate_constitutive_model", "HygrothermalProperties"),   # thermal_load.txt expansion coefficients
}
LAYERS = {
    "paths": 0, "sections": 0, "stage_log": 0, "_extras": 0,
    "pre_processing": 1,
    "post_processing": 2,
    "processing": 3,
    "simulation_runner": 4,
    "workflow_orchestrator": 5, "interfaces": 5,
}
# (importing module, subpackage it reaches up to): upward imports that exist today. The list only shrinks.
KNOWN_UPWARD: set = set()


def _module_name(path: Path) -> str:
    rel = path.relative_to(SRC).with_suffix("")
    parts = rel.parts[:-1] if rel.name == "__init__" else rel.parts
    return ".".join(parts)


@functools.cache
def _parse(path: Path) -> ast.Module:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", SyntaxWarning)  # invalid escapes in a few strings; not this test's concern
        return ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))


def _imports(path: Path):
    """(imported module, line) for every import in ``path``, relative imports resolved."""
    own = _module_name(path).split(".") if _module_name(path) else []
    package = own if path.name == "__init__.py" else own[:-1]
    for node in ast.walk(_parse(path)):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name, node.lineno
        elif isinstance(node, ast.ImportFrom):
            if node.level == 0:
                if node.module:
                    yield node.module, node.lineno
                continue
            base = [PACKAGE, *package[: len(package) - (node.level - 1)]]
            if node.module:
                yield ".".join([*base, node.module]), node.lineno
            else:
                for alias in node.names:
                    yield ".".join([*base, alias.name]), node.lineno


def _library_files():
    return sorted(SRC.rglob("*.py"))


def _sibling_imports(path: Path):
    """(module, names, line) of every import of a sibling repository in ``path``."""
    for node in ast.walk(_parse(path)):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in SIBLINGS:
                    yield alias.name, (), node.lineno
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module \
                and node.module.split(".")[0] in SIBLINGS:
            yield node.module, tuple(a.name for a in node.names), node.lineno


def test_library_imports_no_sibling_repository():
    offending = [f"{path.relative_to(SRC)}:{line} {module} {', '.join(names)}".rstrip()
                 for path in _library_files() for module, names, line in _sibling_imports(path)
                 if not names or any((module, n) not in ALLOWED_SIBLING_NAMES for n in names)]
    assert not offending, "library code imports a sibling repository:\n" + "\n".join(offending)


def test_allowed_sibling_names_are_used_and_public():
    """Each allowed name is imported somewhere, and its door lists it."""
    used = {(module, n) for path in _library_files() for module, names, _ in _sibling_imports(path) for n in names}
    assert used == ALLOWED_SIBLING_NAMES
    for module, name in ALLOWED_SIBLING_NAMES:
        try:
            door = importlib.import_module(module)
        except ImportError:
            continue  # the sibling is not installed (the lint job); the import is lazy in library code
        assert name in getattr(door, "__all__", ()), f"{module} does not list {name} in __all__"


def test_every_top_level_module_has_a_layer():
    """A new subpackage or top-level module gets a layer here, and in the diagram above."""
    top = {p.stem if p.is_file() else p.name for p in SRC.iterdir()
           if (p.suffix == ".py" and p.stem != "__init__") or (p.is_dir() and any(p.rglob("*.py")))}
    assert top == set(LAYERS)


def _upward_imports():
    for path in _library_files():
        importer = _module_name(path)
        if "." not in importer and importer not in LAYERS:
            continue  # the package root
        own = LAYERS[importer.split(".")[0]]
        for name, line in _imports(path):
            parts = name.split(".")
            if parts[0] != PACKAGE or len(parts) < 2 or parts[1] == importer.split(".")[0]:
                continue
            if LAYERS.get(parts[1], own + 1) >= own:
                yield importer, parts[1], name, line


def test_subpackages_import_down_only():
    found = [f"{importer}:{line} imports {name}" for importer, target, name, line in _upward_imports()
             if (importer, target) not in KNOWN_UPWARD]
    assert found == []


def test_known_upward_imports_still_exist():
    """When one is removed, take it off ``KNOWN_UPWARD`` so it cannot come back."""
    assert {(importer, target) for importer, target, _, _ in _upward_imports()} == KNOWN_UPWARD


def test_blade_adapters_live_in_interfaces():
    """Blade adapters sit in ``onedfem.interfaces.blade``; their old module paths are gone (0.8.0)."""
    for old in ("onedfem.pre_processing.mesh_library.blade_beam_job",
                "onedfem.pre_processing.section_integration.thin_walled.from_geometry",
                "onedfem.pre_processing.section_integration.solid.from_geometry"):
        with pytest.raises(ModuleNotFoundError):
            importlib.import_module(old)
    # the front door offers them; the rest of the core does not use them
    core = [p for p in SRC.rglob("*.py") if "interfaces" not in p.relative_to(SRC).parts and p != SRC / "__init__.py"]
    users = [str(p.relative_to(SRC)) for p in core if "onedfem.interfaces" in p.read_text(encoding="utf-8-sig")]
    assert not users, f"core modules import the interfaces: {users}"


def test_the_interfaces_door_offers_the_front_doors_blade_names():
    """``onedfem.interfaces`` and the package root hand out the same objects, and the function
    ``blade_beam_job`` does not hide its module."""
    import onedfem
    import onedfem.interfaces as interfaces

    blade = importlib.import_module("onedfem.interfaces.blade")
    module = importlib.import_module("onedfem.interfaces.blade.blade_beam_job")
    assert blade.blade_beam_job is module
    assert interfaces.blade_beam_job is onedfem.blade_beam_job is module.blade_beam_job
    for name in interfaces.__all__:
        assert getattr(interfaces, name) is getattr(onedfem, name)
    with pytest.raises(AttributeError):
        interfaces.no_such_name


@pytest.fixture
def lines_drawn(monkeypatch):
    """Lines per axes of each figure shown. The label package is replaced: no extra brings it."""
    pytest.importorskip("matplotlib").use("Agg")
    import sys
    import types

    import matplotlib.pyplot as plt

    labels = types.ModuleType("labellines")
    labels.labelLines = lambda lines, **kwargs: None
    monkeypatch.setitem(sys.modules, "labellines", labels)
    drawn = []
    monkeypatch.setattr(plt, "show", lambda: drawn.append([len(ax.lines) for ax in plt.gcf().axes]))
    yield drawn
    plt.close("all")


def test_the_load_plot_draws_when_called_not_when_imported(lines_drawn, tmp_path):
    """``load_library`` offers the tidal benchmark's plot; its module used to draw on import."""
    from onedfem.pre_processing.load_library import plot_load_profiles

    profiles = SRC / "pre_processing" / "load_library" / "load_profiles" / "tidal_benchmark"
    plot_load_profiles(str(profiles))
    assert lines_drawn == [[len(list(profiles.glob("load_profile_TSR*_*.txt")))] * 6]
    with pytest.raises(FileNotFoundError):
        plot_load_profiles(str(tmp_path))


def test_the_load_plot_can_start_at_the_hub(lines_drawn):
    """The radius is the position from the blade's root plus the hub's (bug JI-006)."""
    import matplotlib.pyplot as plt

    from onedfem.pre_processing.load_library import plot_load_profiles

    profiles = str(SRC / "pre_processing" / "load_library" / "load_profiles" / "tidal_benchmark")
    starts = []
    for hub in (0.0, 0.1):
        plot_load_profiles(profiles, hub_radius=hub)
        starts.append(plt.gcf().axes[0].lines[0].get_xdata()[0])
    assert starts[1] - starts[0] == pytest.approx(0.1)


def test_the_shape_function_plot_draws(lines_drawn):
    from onedfem.pre_processing.element_library.utilities.shape_function_library import plot_shape_functions

    plot_shape_functions()
    assert lines_drawn and all(all(axes) for axes in lines_drawn)


def test_the_modal_door_names_packages_that_exist():
    from onedfem.processing.modal import REPLACED_BY

    for package in REPLACED_BY.values():
        importlib.import_module(package)


def test_the_deflection_table_loads_are_written_when_asked(tmp_path):
    """``load_library.schemes`` writes the stored load files again, byte for byte."""
    from onedfem.pre_processing.load_library.schemes import write_distributed_load_files

    write_distributed_load_files(str(tmp_path))
    stored = SRC / "pre_processing" / "load_library" / "load_profiles" / "deflection_tables" / "distributed_loads"
    names = sorted(p.name for p in stored.glob("*.txt"))
    assert names == sorted(p.name for p in tmp_path.iterdir())
    for name in names:
        assert (tmp_path / name).read_text() == (stored / name).read_text()
