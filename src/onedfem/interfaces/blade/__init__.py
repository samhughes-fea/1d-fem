"""Blade adapters: a blade's geometry (duck typed, e.g. from implicit-geometry-kernel)
to thin-walled and 2D sections and to a whole beam job.

- ``blade_beam_job``: a blade to a 1d-fem job directory, and back.
- ``thin_walled_sections``: a blade cut to a thin-walled section.
- ``solid_sections``: a blade cut to a 2D section mesh.
"""

from .blade_beam_job import b_to_job, blade_to_job, job_to_b, job_to_blade

# the function blade_beam_job is left out: its name would hide the module's. The package
# root offers it.
# Inner names, for this repository's other directories (docs/d/D4_testing.md, section 12).
__all__ = [
    "b_to_job", "blade_to_job", "job_to_b", "job_to_blade",
]
