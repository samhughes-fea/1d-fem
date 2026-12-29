# processing/eigen/__init__.py
"""
Eigenproblems and spectral assembly helpers (taxonomy §2).

Global **K** / **M** assembly and penalty BCs for undamped vibration live in
``onedfem.processing.eigen.assembly`` and ``onedfem.processing.eigen.boundary_conditions``.
§5 linear buckling reuses the same scatter/BC utilities via ``onedfem.processing.buckling``.
Smallest generalized eigenpairs (**K** x = λ **M** x) for sparse §2 pencils:
``onedfem.processing.eigen.smallest_generalized_eigenpairs``.
"""

from onedfem.processing.eigen.assembly import (
    _compute_local_global_dof_map,
    _scatter_element_matrix,
    assemble_global_matrices,
)
from onedfem.processing.eigen.boundary_conditions import apply_boundary_conditions, PENALTY
from .smallest_generalized_eigenpairs import smallest_generalized_eigenpairs
from .added_mass import add_labelled_added_mass, assemble_added_mass_matrix, mesh_arrays
from .hydrostatic import assemble_hydrostatic, hydrostatic_prestress, write_hydrostatic
from .rotating_frame import assemble_rotating_frame, campbell, rotating_frame_vibration
from .metrics import modal_effective_mass_fraction_z

__all__ = [
    "_compute_local_global_dof_map",
    "_scatter_element_matrix",
    "add_labelled_added_mass",
    "apply_boundary_conditions",
    "assemble_added_mass_matrix",
    "assemble_global_matrices",
    "assemble_hydrostatic",
    "assemble_rotating_frame",
    "campbell",
    "hydrostatic_prestress",
    "mesh_arrays",
    "modal_effective_mass_fraction_z",
    "PENALTY",
    "rotating_frame_vibration",
    "smallest_generalized_eigenpairs",
    "write_hydrostatic",
]
