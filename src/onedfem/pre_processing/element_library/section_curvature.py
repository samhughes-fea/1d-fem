# pre_processing/element_library/section_curvature.py
"""Winkler curvature correction of a beam section.

On a curved axis the fibres inside the bend are shorter than those outside. A fibre
at ``(y, z)`` has length ``g = 1 - z k_y - y k_z`` per length of the axis, so the
axial and bending block of the section stiffness becomes ``∫ E a aᵀ / g dA`` with
``a = (1, -z, -y)``.

The correction is a section integral, so it belongs to the section provider: its
``SectionAnalysis.with_curvature`` (contract 3.6) does it, and elements call it through
``onedfem.sections.element_curvature``. This module keeps the same numbers for a provider
older than 3.6 (``_winkler``) and goes once the pins reach it. ``with_curvature`` is
deprecated.
"""

from __future__ import annotations

import warnings

from onedfem._section_winkler import _winkler  # noqa: F401  (kept for the comparison tests)
from onedfem.sections import element_curvature


def with_curvature(section, k_y: float, k_z: float):
    """Deprecated: use ``onedfem.sections.element_curvature`` (the provider's
    ``SectionAnalysis.with_curvature``). Same arguments, same result."""
    warnings.warn(
        "section_curvature.with_curvature is deprecated and will be removed in 0.9.0; use "
        "onedfem.sections.element_curvature, which calls the section provider's "
        "SectionAnalysis.with_curvature (contract 3.6)",
        DeprecationWarning,
        stacklevel=2,
    )
    return element_curvature(section, k_y, k_z)

