"""Tertiary result visualisers.

Each class finds the jobs' result files and draws them with ``process_all()``; each module also runs as a
script from its quantity-named subfolder. The previous elemental/ and gaussian/ layout is deprecated.
The classes need the ``plot`` extra and are loaded when first used.
"""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .integrated_section_forces import VisualiseIntegratedSectionForces
    from .mohrs_circle_3d import VisualiseMohrsCircle3D
    from .principal_stress import VisualisePrincipalStress
    from .section_forces import VisualiseSectionForces
    from .total_strain_energy import VisualiseTotalStrainEnergy

__all__ = [
    "VisualiseIntegratedSectionForces",
    "VisualiseMohrsCircle3D",
    "VisualisePrincipalStress",
    "VisualiseSectionForces",
    "VisualiseTotalStrainEnergy",
]

__getattr__, __dir__ = lazy_names(__name__, {
    "VisualiseIntegratedSectionForces": ".integrated_section_forces",
    "VisualiseMohrsCircle3D": ".mohrs_circle_3d",
    "VisualisePrincipalStress": ".principal_stress",
    "VisualiseSectionForces": ".section_forces",
    "VisualiseTotalStrainEnergy": ".total_strain_energy",
})
