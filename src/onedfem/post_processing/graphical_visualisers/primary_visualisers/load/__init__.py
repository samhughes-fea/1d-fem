"""Plot of the loads on the beam."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .load_visualisation import VisualiseLoad

__all__ = ["VisualiseLoad"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseLoad": ".load_visualisation"})
