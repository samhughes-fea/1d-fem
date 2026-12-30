"""Plot of displacements and rotations along the beam."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .deformation_visualisation import VisualiseDeformation

__all__ = ["VisualiseDeformation"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseDeformation": ".deformation_visualisation"})
