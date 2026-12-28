# pre_processing/element_library/shape_function_registry.py
"""
Registry mapping element type → ShapeFunctionOperator factory.

This is the single point of control for which shape-function implementation
each element type uses. Elements obtain their operator via get_shape_function_operator()
instead of hardcoding imports. See docs/r/shape_function_conventions.md.
"""

from typing import Any, Callable, Dict

# Type: factory that takes element_length and returns a ShapeFunctionOperator-like instance
ShapeFunctionOperatorFactory = Callable[[float], Any]


#: shape-function family -> its ShapeFunctionOperator class, which the ``linear`` package registers
#: when it is imported (``register_shape_function_operator``), so this module imports no element code
_OPERATORS: Dict[str, Any] = {}


def register_shape_function_operator(family: str, operator_class: Any) -> None:
    """Name ``operator_class`` (built as ``operator_class(element_length=L)``) the operator of ``family``."""
    _OPERATORS[family] = operator_class


def _family_operator(family: str) -> ShapeFunctionOperatorFactory:
    def factory(L: float) -> Any:
        try:
            operator_class = _OPERATORS[family]
        except KeyError:
            raise KeyError(f"No shape functions registered for the {family!r} family; "
                           "import onedfem.pre_processing.element_library first") from None
        return operator_class(element_length=L)

    return factory


_eb_operator = _family_operator("euler_bernoulli")
_timoshenko_operator = _family_operator("timoshenko")
_bar_operator = _family_operator("bar")
_truss_operator = _family_operator("truss")


# Keys must match class names in element_factory.ELEMENT_CLASS_MAP (plus nonlinear aliases below).
# Warping elements use same shape functions as base (12 DOF); warping DOFs use linear Lagrange in-element.
# Classical GEBT stub uses Timoshenko 12-DOF shapes as a placeholder until native shapes exist.
# Reddy/Levinson stiffness uses tosdt Hermite operators; registry N remains Timoshenko (12-DOF)
# for parent-class Gauss cache / inherited hooks.
SHAPE_FUNCTION_REGISTRY: dict[str, ShapeFunctionOperatorFactory] = {
    "LinearEulerBernoulliBeamElement3D": _eb_operator,
    "NonlinearEulerBernoulliBeamElement3D": _eb_operator,
    "LinearTimoshenkoBeamElement3D": _timoshenko_operator,
    "LinearBenscoterBeamElement3D": _timoshenko_operator,
    "LinearGBTBeamElement3D": _timoshenko_operator,
    "NonlinearTimoshenkoBeamElement3D": _timoshenko_operator,
    "GeometricallyExactShearDeformableBeam3D": _timoshenko_operator,
    "CorotationalBeamElement3D": _timoshenko_operator,
    "CorotationalEulerBernoulliBeamElement3D": _eb_operator,
    "CorotationalTimoshenkoBeamElement3D": _timoshenko_operator,
    "CorotationalBenscoterBeamElement3D": _timoshenko_operator,
    "CorotationalGBTBeamElement3D": _timoshenko_operator,
    "CorotationalReddyBeamElement3D": _timoshenko_operator,
    "CorotationalLevinsonBeamElement3D": _timoshenko_operator,
    "GEBTUnshearableBeamElement3D": _eb_operator,
    "LinearLevinsonBeamElement3D": _timoshenko_operator,
    "LinearReddyBeamElement3D": _timoshenko_operator,
    "NonlinearLevinsonBeamElement3D": _timoshenko_operator,
    "NonlinearReddyBeamElement3D": _timoshenko_operator,
    "UpdatedLagrangianEulerBernoulliBeamElement3D": _eb_operator,
    "UpdatedLagrangianTimoshenkoBeamElement3D": _timoshenko_operator,
    "UpdatedLagrangianReddyBeamElement3D": _timoshenko_operator,
    "UpdatedLagrangianLevinsonBeamElement3D": _timoshenko_operator,
    "LinearBarElement3D": _bar_operator,
    "LinearTrussElement3D": _truss_operator,
}


def get_shape_function_operator(element_type: str, element_length: float) -> Any:
    """
    Return a ShapeFunctionOperator for the given element type and length.

    Parameters
    ----------
    element_type : str
        Class name as in element_factory.ELEMENT_CLASS_MAP (e.g.
        "LinearEulerBernoulliBeamElement3D").
    element_length : float
        Element length L (physical length in reference configuration).

    Returns
    -------
    ShapeFunctionOperator (or equivalent)
        Instance for the canonical implementation of that element's convention.

    Raises
    ------
    KeyError
        If element_type is not registered.
    """
    if element_type not in SHAPE_FUNCTION_REGISTRY:
        raise KeyError(
            f"Unknown element type for shape functions: {element_type}. "
            f"Registered: {list(SHAPE_FUNCTION_REGISTRY.keys())}"
        )
    return SHAPE_FUNCTION_REGISTRY[element_type](element_length)
