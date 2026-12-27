# pre_processing/element_library/linear/beam/tosdt/utilities/interpolate_loads.py
"""Distributed-load interpolation for third-order beams — delegates to Timoshenko."""

from ...fosdt import TimoshenkoLoadInterpolationOperator as LoadInterpolationOperator

__all__ = ["LoadInterpolationOperator"]
