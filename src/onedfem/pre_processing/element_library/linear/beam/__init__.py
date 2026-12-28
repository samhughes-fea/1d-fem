# pre_processing/element_library/linear/beam/__init__.py
# Bending beam theories (SDT-ordered subpackages: zero / first / third order shear deformation theory).

from .second_order import GeometricStiffnessMixin, geometric_section_matrix

# First-order theories first: the third-order elements build on the Timoshenko element.
from .fosdt import (
    LinearBenscoterBeamElement3D,
    LinearGBTBeamElement3D,
    LinearGeneralisedModeBeamElement3D,
    LinearSectionFieldBeamElement3D,
    LinearTimoshenkoBeamElement3D,
)
from .tosdt import LinearLevinsonBeamElement3D, LinearReddyBeamElement3D
from .zosdt import LinearEulerBernoulliBeamElement3D

from .fosdt import (
    BenscoterMaterialStiffnessOperator,
    GBTMaterialStiffnessOperator,
    TimoshenkoMaterialStiffnessOperator,
    TimoshenkoStrainDisplacementOperator,
    assemble_timoshenko_K0,
    timoshenko_quadrature_orders_from_element_array,
)
from .zosdt import EulerBernoulliMaterialStiffnessOperator, EulerBernoulliStrainDisplacementOperator
from .tosdt import (
    N_DOF as THIRD_ORDER_N_DOF,
    N_GAUSS as THIRD_ORDER_N_GAUSS,
    MaterialStiffnessOperator as ThirdOrderMaterialStiffnessOperator,
    ShapeFunctionOperator as ThirdOrderShapeFunctionOperator,
    ThirdOrderShearBeamElement3D,
    StrainDisplacementOperator as ThirdOrderStrainDisplacementOperator,
)
from .second_order import linear_rows

from .zosdt import EulerBernoulliShapeFunctionOperator
from .fosdt import TimoshenkoShapeFunctionOperator

# Inner names, for this repository's other directories (docs/d/D4_testing.md, section 12).
__all__ = [
    "assemble_timoshenko_K0",
    "BenscoterMaterialStiffnessOperator",
    "EulerBernoulliMaterialStiffnessOperator",
    "EulerBernoulliShapeFunctionOperator",
    "EulerBernoulliStrainDisplacementOperator",
    "GBTMaterialStiffnessOperator",
    "geometric_section_matrix",
    "GeometricStiffnessMixin",
    "linear_rows",
    "LinearBenscoterBeamElement3D",
    "LinearEulerBernoulliBeamElement3D",
    "LinearGBTBeamElement3D",
    "LinearGeneralisedModeBeamElement3D",
    "LinearLevinsonBeamElement3D",
    "LinearReddyBeamElement3D",
    "LinearSectionFieldBeamElement3D",
    "LinearTimoshenkoBeamElement3D",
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
]
