"""Plot of the stress resultants along the beam."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .stress_tensor_visualisation import VisualiseStress

__all__ = ["VisualiseStress"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseStress": ".stress_tensor_visualisation"})
