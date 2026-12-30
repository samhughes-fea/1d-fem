"""Blade adapters: a blade's geometry (duck typed, e.g. from implicit-geometry-kernel)
to thin-walled and 2D sections and to a whole beam job.

- ``blade_beam_job``: a blade to a 1d-fem job directory, and back.
- ``thin_walled_sections``: a blade cut to a thin-walled section.
- ``solid_sections``: a blade cut to a 2D section mesh.
"""

from typing import TYPE_CHECKING, Any

from .blade_beam_job import b_to_job, blade_to_job, job_to_b, job_to_blade
from .blade_beam_job import blade_beam_job as make_blade_beam_job
from .solid_sections import write_section_mesh_2d

if TYPE_CHECKING:
    from .thin_walled_sections import thin_walled_from_cut

# ``make_blade_beam_job`` is the function ``blade_beam_job``: under its own name it would hide the
# module's here. ``onedfem.interfaces`` and the package root offer it as ``blade_beam_job``.
# Inner names, for this repository's other directories (docs/d/D4_testing.md, section 12).
__all__ = [
    "b_to_job", "blade_to_job", "job_to_b", "job_to_blade", "make_blade_beam_job", "thin_walled_from_cut",
    "write_section_mesh_2d",
]


def __getattr__(name: str) -> Any:
    if name == "thin_walled_from_cut":      # the section provider's: looked up when it is first used
        from . import thin_walled_sections

        return thin_walled_sections.thin_walled_from_cut
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
