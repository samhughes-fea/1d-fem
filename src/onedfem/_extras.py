"""Optional dependencies: which extra brings each one, and the error when it is missing.

A core install (``pip install onedfem``) imports every module that does not plot.
The plotting modules need matplotlib, which comes with the ``plot`` extra; each
calls :func:`require_plot` before importing it, so a core install that reaches
one is told which extra to install.
"""

from collections.abc import Callable, Mapping
from importlib import import_module
from importlib.util import find_spec
from typing import Any


def require(module: str, extra: str) -> None:
    """Raise ``ModuleNotFoundError`` naming ``extra`` when ``module`` is not installed."""
    try:
        found = find_spec(module) is not None
    except (ImportError, ValueError):
        found = False
    if not found:
        raise ModuleNotFoundError(
            f"{module} is not installed. It comes with onedfem's {extra!r} extra: "
            f'pip install "onedfem[{extra}]"',
            name=module,
        )


def require_plot() -> None:
    """Raise ``ModuleNotFoundError`` naming the ``plot`` extra when matplotlib is missing."""
    require("matplotlib", "plot")


def lazy_names(package: str, homes: Mapping[str, str]) -> tuple[Callable[[str], Any], Callable[[], list[str]]]:
    """``__getattr__`` and ``__dir__`` for ``package``: import each name from its module when first used.

    ``homes`` maps a name to its module, relative to the package (``".stress"``). A package of plotting
    modules can then say what it offers, and a core install can import it.
    """

    def load(name: str) -> Any:
        if name not in homes:
            raise AttributeError(f"module {package!r} has no attribute {name!r}")
        return getattr(import_module(homes[name], package), name)

    def names() -> list[str]:
        return sorted({*vars(import_module(package)), *homes})

    return load, names
