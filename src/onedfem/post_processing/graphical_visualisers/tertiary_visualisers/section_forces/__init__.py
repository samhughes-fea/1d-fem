"""Plot of the section forces along the beam."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .section_forces_visualisation import VisualiseSectionForces

__all__ = ["VisualiseSectionForces"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseSectionForces": ".section_forces_visualisation"})
