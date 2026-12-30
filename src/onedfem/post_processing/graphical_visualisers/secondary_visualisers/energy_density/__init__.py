"""Plot of the strain energy density along the beam."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .energy_density_visualisation import VisualiseEnergyDensity

__all__ = ["VisualiseEnergyDensity"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseEnergyDensity": ".energy_density_visualisation"})
