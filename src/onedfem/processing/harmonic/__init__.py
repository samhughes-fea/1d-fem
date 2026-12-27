# processing/harmonic/__init__.py
"""
Frequency-domain dynamics (taxonomy §4): harmonic / steady-state response.

Kernels live in ``frequency_response``; see ``docs/u/U12_harmonic_analysis.md``
and the pointer ``docs/r/R22_harmonic_frequency_domain.md``.
"""

from onedfem.processing.harmonic.frequency_response import (
    frequency_grid_hz,
    harmonic_damping_matrix,
    mass_proportional_damping,
    rayleigh_damping,
    solve_one_frequency,
    sweep_displacements,
)
from onedfem.processing.harmonic.modal_superposition import (
    harmonic_displacement_modal_superposition,
    undamped_natural_modes,
)
from .operations import (
    AssembleHarmonicLoadVector,
    AssembleHarmonicStructuralMatrices,
    BuildHarmonicDampingMatrix,
    HarmonicSweepConfig,
    ModifyHarmonicStructuralMatrices,
    SolveHarmonicFrequencySweep,
)
from .damping_table import interpolate_zeta_hz, load_zeta_vs_frequency_hz
from .diagnostics import log_harmonic_structural_summary

__all__ = [
    "AssembleHarmonicLoadVector",
    "AssembleHarmonicStructuralMatrices",
    "BuildHarmonicDampingMatrix",
    "frequency_grid_hz",
    "harmonic_damping_matrix",
    "harmonic_displacement_modal_superposition",
    "HarmonicSweepConfig",
    "interpolate_zeta_hz",
    "load_zeta_vs_frequency_hz",
    "log_harmonic_structural_summary",
    "mass_proportional_damping",
    "ModifyHarmonicStructuralMatrices",
    "rayleigh_damping",
    "solve_one_frequency",
    "SolveHarmonicFrequencySweep",
    "sweep_displacements",
    "undamped_natural_modes",
]
