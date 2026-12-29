# pre_processing/element_library/__init__.py
#
# Public API: ElementFactory, Element1DBase, and linear element classes (see __all__).
# Nonlinear element classes (NonlinearEulerBernoulliBeamElement3D, NonlinearTimoshenkoBeamElement3D)
# are not re-exported here; they are intended for use via ElementFactory only (ELEMENT_CLASS_MAP).
# Instantiate elements by type string through ElementFactory.create_elements_batch(...).

from .element_factory import ElementFactory
from .element_1D_base import Element1DBase
from .element_dictionary_keys import NODE_FRAMES_KEY, SECTION_LOAD_KEY
# Linear elements (re-export from linear subpackage)
from .linear import (
    LinearBarElement3D,
    LinearEulerBernoulliBeamElement3D,
    LinearLevinsonBeamElement3D,
    LinearTimoshenkoBeamElement3D,
    LinearTrussElement3D,
)
from .beam_load_interpolation import beam_field_interpolation
from .framed_element import chain, local_state
from .utilities import evaluate_shape_functions_from_coefficients
from .dof_layout import mesh_dof_per_node
from .element_frame import straight_frame
from .added_mass import added_mass_per_element, AddedMass, AddedMassObject, element_added_mass
from .added_mass_matrix import AddedMassMatrix, AddedMassStation, added_mass_matrix_from_settings, added_mass_stations, edgewise_added_mass
from .gauss_point_data import ElementObject, ForceObject
from .hydrostatic import element_hydrostatic, Hydrostatic, hydrostatic_per_element, HydrostaticObject
from .rotating_frame import element_rotating_frame, RotatingFrameObject, Rotation, rotation_from_settings
from .parallel_compute import (
    compute_element_force_parallel,
    compute_element_mass_parallel,
    compute_element_mass_sequential,
    compute_element_stiffness_parallel,
)

__all__ = [
    "added_mass_matrix_from_settings",
    "added_mass_per_element",
    "added_mass_stations",
    "edgewise_added_mass",
    "AddedMass",
    "AddedMassMatrix",
    "AddedMassObject",
    "AddedMassStation",
    "beam_field_interpolation",
    "chain",
    "compute_element_force_parallel",
    "compute_element_mass_parallel",
    "compute_element_mass_sequential",
    "compute_element_stiffness_parallel",
    "Element1DBase",
    "element_added_mass",
    "element_hydrostatic",
    "element_rotating_frame",
    "ElementFactory",
    "ElementObject",
    "evaluate_shape_functions_from_coefficients",
    "ForceObject",
    "Hydrostatic",
    "hydrostatic_per_element",
    "HydrostaticObject",
    "LinearBarElement3D",
    "LinearEulerBernoulliBeamElement3D",
    "LinearLevinsonBeamElement3D",
    "LinearTimoshenkoBeamElement3D",
    "LinearTrussElement3D",
    "local_state",
    "mesh_dof_per_node",
    "NODE_FRAMES_KEY",
    "RotatingFrameObject",
    "Rotation",
    "rotation_from_settings",
    "SECTION_LOAD_KEY",
    "straight_frame",
]
