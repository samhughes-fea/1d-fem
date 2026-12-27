# pre_processing\element_library\utilities\__init__.py

# Import shape function sets
from onedfem.pre_processing.element_library.utilities.dof_mapping import (
    expand_force_vector,
    expand_stiffness_matrix,
)
from onedfem.pre_processing.element_library.utilities.gauss_quadrature import (
    get_gauss_points,
    integrate_matrix,
    integrate_vector,
)
from onedfem.pre_processing.element_library.utilities.jacobian import (
    compute_jacobian_determinant,
    compute_jacobian_matrix,
    general_jacobian_and_determinant,
)
# Legacy TL names: prefer nonlinear.{euler_bernoulli,timoshenko}.total_lagrangian.utilities.
from onedfem.pre_processing.element_library.utilities.total_lagrangian_beam import (
    GeometricStiffnessOperator,
    GreenLagrangeStrainOperator,
    StressResultantOperator,
)
from .shape_function_coefficient_evaluator import evaluate_shape_functions_from_coefficients

# Define explicitly exported members
__all__ = [
    "compute_jacobian_determinant",
    "compute_jacobian_matrix",
    "evaluate_shape_functions_from_coefficients",
    "expand_force_vector",
    "expand_stiffness_matrix",
    "general_jacobian_and_determinant",
    "GeometricStiffnessOperator",
    "get_gauss_points",
    "GreenLagrangeStrainOperator",
    "integrate_matrix",
    "integrate_vector",
    "StressResultantOperator",
]
