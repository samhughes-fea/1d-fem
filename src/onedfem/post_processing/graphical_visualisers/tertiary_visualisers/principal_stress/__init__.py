"""Plot of the principal stresses along the beam."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .principal_stress_visualisation import VisualisePrincipalStress

__all__ = ["VisualisePrincipalStress"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualisePrincipalStress": ".principal_stress_visualisation"})
