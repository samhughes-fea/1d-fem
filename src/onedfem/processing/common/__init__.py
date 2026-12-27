# processing/common/__init__.py
"""Shared processing utilities."""

from onedfem.processing.common.global_assembly import (
    assemble_global_geometric_stiffness,
    compute_local_global_dof_map,
    scatter_element_matrix,
)
from onedfem.processing.common.stage_logging import init_stage_logger

from .stage_logging import timed_operation

__all__ = [
    "assemble_global_geometric_stiffness",
    "compute_local_global_dof_map",
    "init_stage_logger",
    "scatter_element_matrix",
    "timed_operation",
]
