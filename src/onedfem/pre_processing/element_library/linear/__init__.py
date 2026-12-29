# pre_processing/element_library/linear/__init__.py
# Linear element formulations (Euler-Bernoulli, Timoshenko, Levinson, Reddy, Bar, Truss).

from .beam import (
    LinearBenscoterBeamElement3D,
    LinearEulerBernoulliBeamElement3D,
    LinearGBTBeamElement3D,
    LinearLevinsonBeamElement3D,
    LinearReddyBeamElement3D,
    LinearTimoshenkoBeamElement3D,
)
from .truss import LinearTrussElement3D
from .bar import LinearBarElement3D

from .beam import (
    BenscoterMaterialStiffnessOperator,
    EulerBernoulliMaterialStiffnessOperator,
    EulerBernoulliStrainDisplacementOperator,
    GBTMaterialStiffnessOperator,
    GeometricStiffnessMixin,
    LinearGeneralisedModeBeamElement3D,
    LinearSectionFieldBeamElement3D,
    THIRD_ORDER_N_DOF,
    THIRD_ORDER_N_GAUSS,
    ThirdOrderMaterialStiffnessOperator,
    ThirdOrderShapeFunctionOperator,
    ThirdOrderShearBeamElement3D,
    ThirdOrderStrainDisplacementOperator,
    TimoshenkoMaterialStiffnessOperator,
    TimoshenkoStrainDisplacementOperator,
    assemble_timoshenko_K0,
    linear_rows,
    timoshenko_quadrature_orders_from_element_array,
)

from .bar import ShapeFunctionOperator as BarShapeFunctionOperator
from .beam import EulerBernoulliShapeFunctionOperator, TimoshenkoShapeFunctionOperator
from .truss import ShapeFunctionOperator as TrussShapeFunctionOperator

__all__ = [
    "assemble_timoshenko_K0",
    "BarShapeFunctionOperator",
    "BenscoterMaterialStiffnessOperator",
    "EulerBernoulliMaterialStiffnessOperator",
    "EulerBernoulliShapeFunctionOperator",
    "EulerBernoulliStrainDisplacementOperator",
    "GBTMaterialStiffnessOperator",
    "GeometricStiffnessMixin",
    "linear_rows",
    "LinearBarElement3D",
    "LinearBenscoterBeamElement3D",
    "LinearEulerBernoulliBeamElement3D",
    "LinearGBTBeamElement3D",
    "LinearGeneralisedModeBeamElement3D",
    "LinearLevinsonBeamElement3D",
    "LinearReddyBeamElement3D",
    "LinearSectionFieldBeamElement3D",
    "LinearTimoshenkoBeamElement3D",
    "LinearTrussElement3D",
    "THIRD_ORDER_N_DOF",
    "THIRD_ORDER_N_GAUSS",
    "ThirdOrderMaterialStiffnessOperator",
    "ThirdOrderShapeFunctionOperator",
    "ThirdOrderShearBeamElement3D",
    "ThirdOrderStrainDisplacementOperator",
    "timoshenko_quadrature_orders_from_element_array",
    "TimoshenkoMaterialStiffnessOperator",
    "TimoshenkoShapeFunctionOperator",
    "TimoshenkoStrainDisplacementOperator",
    "TrussShapeFunctionOperator",
]

# The element library's shape-function registry takes the operators from here, so it imports no
# element code (docs/r/shape_function_conventions.md).
from ..shape_function_registry import register_shape_function_operator  # noqa: E402

register_shape_function_operator("euler_bernoulli", EulerBernoulliShapeFunctionOperator)
register_shape_function_operator("timoshenko", TimoshenkoShapeFunctionOperator)
register_shape_function_operator("bar", BarShapeFunctionOperator)
register_shape_function_operator("truss", TrussShapeFunctionOperator)
