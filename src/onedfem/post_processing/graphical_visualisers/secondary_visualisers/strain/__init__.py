"""Plot of the beam strains along the beam."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .strain_visualisation import VisualiseStrain

__all__ = ["VisualiseStrain"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseStrain": ".strain_visualisation"})
