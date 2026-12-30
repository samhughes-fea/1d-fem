"""Plot of each element's total strain energy."""

from typing import TYPE_CHECKING

from onedfem._extras import lazy_names

if TYPE_CHECKING:
    from .total_strain_energy_visualisation import VisualiseTotalStrainEnergy

__all__ = ["VisualiseTotalStrainEnergy"]

__getattr__, __dir__ = lazy_names(__name__, {"VisualiseTotalStrainEnergy": ".total_strain_energy_visualisation"})
