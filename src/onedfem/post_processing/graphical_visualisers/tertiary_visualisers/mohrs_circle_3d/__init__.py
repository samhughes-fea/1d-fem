"""Plot of Mohr's circles at the Gauss point with the largest shear stress."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .mohrs_circle_3d_visualisation import VisualiseMohrsCircle3D

__all__ = ["VisualiseMohrsCircle3D"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseMohrsCircle3D": ".mohrs_circle_3d_visualisation"})
