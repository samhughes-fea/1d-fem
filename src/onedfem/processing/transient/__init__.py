"""Transient analysis: canonical Section 3 package name."""

from onedfem.processing.transient.assembly import assemble_global_system
from onedfem.processing.transient.boundary_conditions import apply_boundary_conditions
from onedfem.processing.transient.time_integration import newmark_integrate
from .operations import AssembleTransientGlobalSystem, IntegrateTransientSystem, ModifyTransientGlobalSystem
from .nonlinear_assembly import InternalStateAssembler, is_geometrically_nonlinear
from .assembly import assemble_global_force_vector
from .transient_forcing import build_transient_force_func
from .nonlinear_time_integration import integrate_nonlinear_transient
from .diagnostics import log_transient_modified_system
from .primary_summary import write_transient_primary_summary

__all__ = [
    "apply_boundary_conditions",
    "assemble_global_force_vector",
    "assemble_global_system",
    "AssembleTransientGlobalSystem",
    "build_transient_force_func",
    "integrate_nonlinear_transient",
    "IntegrateTransientSystem",
    "InternalStateAssembler",
    "is_geometrically_nonlinear",
    "log_transient_modified_system",
    "ModifyTransientGlobalSystem",
    "newmark_integrate",
    "write_transient_primary_summary",
]
