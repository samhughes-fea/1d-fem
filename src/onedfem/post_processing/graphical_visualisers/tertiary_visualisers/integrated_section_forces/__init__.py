"""Plot of the section forces integrated over each element."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .integrated_section_forces_visualisation import VisualiseIntegratedSectionForces

__all__ = ["VisualiseIntegratedSectionForces"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseIntegratedSectionForces": ".integrated_section_forces_visualisation"})
