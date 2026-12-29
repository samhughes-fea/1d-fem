# processing/common/__init__.py
"""Shared processing utilities."""

from onedfem.processing.common.global_assembly import (
    assemble_global_geometric_stiffness,
    compute_local_global_dof_map,
    scatter_element_matrix,
)
from onedfem.processing.common.stage_logging import init_stage_logger
from .stage_logging import timed_operation
from .bending_mesh_check import BendingMeshCheck
from .nonlinear_equilibrium import (
    arc_length_step,
    ArcLengthSystem,
    ArcLengthStepResult,
    newton_condensed_residual_converged,
    NonlinearEquilibriumIterationRecord,
    ROUND_OFF_STEP_EPS,
    solve_newton_equilibrium,
)
from .nonlinear_buckling_continuation import (
    append_continuation_displacements_row,
    append_continuation_history_row,
    ImperfectionConfig,
    seed_initial_imperfection,
    write_continuation_displacements_header,
    write_continuation_history_header,
    write_continuation_summary,
)
from .harmonic_complex_post import build_harmonic_complex_snapshots
from .primary_artifact_manifest import write_primary_artifact_manifest

__all__ = [
    "ArcLengthStepResult",
    "append_continuation_displacements_row",
    "append_continuation_history_row",
    "arc_length_step",
    "ArcLengthSystem",
    "assemble_global_geometric_stiffness",
    "BendingMeshCheck",
    "build_harmonic_complex_snapshots",
    "compute_local_global_dof_map",
    "ImperfectionConfig",
    "init_stage_logger",
    "newton_condensed_residual_converged",
    "NonlinearEquilibriumIterationRecord",
    "ROUND_OFF_STEP_EPS",
    "scatter_element_matrix",
    "seed_initial_imperfection",
    "solve_newton_equilibrium",
    "timed_operation",
    "write_continuation_displacements_header",
    "write_continuation_history_header",
    "write_continuation_summary",
    "write_primary_artifact_manifest",
]
