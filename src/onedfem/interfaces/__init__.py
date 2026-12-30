"""Adapters from other repositories' data to 1d-fem jobs.

The core (``pre_processing``, ``processing``, ``simulation_runner``, ``post_processing``)
knows beams, sections and laminates only. Code that reads a particular kind of structure,
such as a blade's geometry, lives here and is accepted duck typed, so ``src/onedfem``
imports none of the sibling repositories.

Each name is loaded when it is first used, so the package root can offer them and stay quick to import.
"""

from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .blade import b_to_job, blade_to_job, job_to_blade, thin_walled_from_cut, write_section_mesh_2d
    from .blade import make_blade_beam_job as blade_beam_job

# The package root offers these names too, as public ones.
__all__ = [
    "b_to_job", "blade_beam_job", "blade_to_job", "job_to_blade", "thin_walled_from_cut", "write_section_mesh_2d",
]


def __getattr__(name: str) -> Any:
    if name in __all__:
        from . import blade

        value = getattr(blade, "make_blade_beam_job" if name == "blade_beam_job" else name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted({*globals(), *__all__})
