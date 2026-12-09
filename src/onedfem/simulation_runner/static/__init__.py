# simulation_runner/static/__init__.py
"""§1 Static runners: linear (one solve of K u = f) and geometrically nonlinear."""

from onedfem.simulation_runner.static.linear_static_simulation import LinearStaticSimulationRunner
from onedfem.simulation_runner.static.nonlinear_static_simulation import NonlinearStaticSimulationRunner

__all__ = ["LinearStaticSimulationRunner", "NonlinearStaticSimulationRunner"]
