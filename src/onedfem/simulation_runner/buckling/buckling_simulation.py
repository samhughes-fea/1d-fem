# simulation_runner/buckling/buckling_simulation.py
"""§5 Linear buckling with prestress."""

from __future__ import annotations

import logging

from onedfem.simulation_runner.spectral import VibrationBucklingBackend
from onedfem.stage_log import stage

logger = logging.getLogger(__name__)


class LinearBucklingSimulationRunner(VibrationBucklingBackend):
    """Linear buckling eigenproblem about a prestressed state (§5 linearized theory)."""

    def run(self):
        """Solve linear buckling and return the load factors and modes already computed."""
        try:
            with stage("onedfem", "beam_buckling"):
                self.setup_simulation()
                self._run_buckling_analysis()
        except Exception as exc:
            logger.exception("Buckling simulation failed")
            raise RuntimeError("Buckling simulation aborted") from exc
        from onedfem.post_processing.limit_states import buckling_result

        return buckling_result(self)
