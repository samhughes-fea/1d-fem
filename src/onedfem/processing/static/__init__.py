"""Static FEM processing: assembly, boundary conditions, condensation, solve, results."""

from onedfem.processing.static.operations import (
    AssembleGlobalSystem,
    CondenseModifiedSystem,
    DisassembleGlobalSystem,
    ModifyGlobalSystem,
    PrepareLocalSystem,
    ReconstructGlobalSystem,
    SolveCondensedSystem,
)

__all__ = [
    "PrepareLocalSystem",
    "AssembleGlobalSystem",
    "ModifyGlobalSystem",
    "CondenseModifiedSystem",
    "SolveCondensedSystem",
    "ReconstructGlobalSystem",
    "DisassembleGlobalSystem",
]
