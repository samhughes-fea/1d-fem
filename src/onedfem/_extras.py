"""Optional dependencies: which extra brings each one, and the error when it is missing.

A core install (``pip install onedfem``) imports every module that does not plot.
The plotting modules need matplotlib, which comes with the ``plot`` extra; each
calls :func:`require_plot` before importing it, so a core install that reaches
one is told which extra to install.
"""

from importlib.util import find_spec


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
