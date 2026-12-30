"""Warn when a job's corotational beams are too long for how much they bend (bug EL-013).

The local strain energy of the section-based corotational beams takes the axial strain with terms
quadratic in the local rotations, over a linear axial displacement. An element that bends therefore
carries an axial force that is not there (membrane locking), and on a coarse mesh of a slender beam the answer
can be far off. The measure is

    q = (bending rotation of one element, end to end) x (its length) / (radius of gyration)

and the error falls with ``q`` squared as the mesh is refined.

The same class warns when a total Lagrangian beam turns further than its theory reaches (EL-015).
"""

from __future__ import annotations

import logging
from typing import Any, List, Sequence

import numpy as np

logger = logging.getLogger(__name__)

#: On a cantilever rolled by a tip moment to 1 rad the error of the tip rotation is 0.1 % at q = 0.5,
#: 0.5 % at 1.2, 2 % at 1.9 and 10 % at 4.7 (docs/r/R9_large_rotation.md, "Mesh for slender beams").
BENDING_MESH_LIMIT = 0.5

#: rad. Total Lagrangian beams have an error of the rotation squared, whatever the mesh: at 0.1 rad a
#: cantilever's tip deflection is 0.5 % too large (Euler-Bernoulli) or 1 % too small (the shear-deformable ones)
MODERATE_ROTATION_LIMIT = 0.1


class BendingMeshCheck:
    """Keeps the largest ``q`` of the converged states of one job, and warns once at the end."""

    def __init__(self, elements: Sequence[Any]) -> None:
        self._elements: List[Any] = [e for e in elements if hasattr(e, "bending_mesh_measure")]
        self._maps = [np.asarray(e.assemble_global_dof_indices(), dtype=np.int64) for e in self._elements]
        self.largest, self.element_id = 0.0, -1
        self._moderate = [np.asarray(e.assemble_global_dof_indices(), dtype=np.int64)[[4, 5, 10, 11]]
                          for e in elements if getattr(e, "moderate_rotation", False)]
        self.largest_rotation = 0.0

    def update(self, U: np.ndarray) -> None:
        """Take in one state ``(n_dof,)`` or several ``(n_states, n_dof)``."""
        states = np.atleast_2d(np.asarray(U, dtype=np.float64))
        for element, dofs in zip(self._elements, self._maps):
            q = float(np.max(element.bending_mesh_measure(states[:, dofs])))
            if q > self.largest:
                self.largest, self.element_id = q, int(element.element_id)

        if self._moderate:
            bending = states[:, np.array(self._moderate)].reshape(states.shape[0], -1, 2)
            self.largest_rotation = max(self.largest_rotation, float(np.linalg.norm(bending, axis=2).max()))

    def warn(self) -> None:
        """Log a warning for each limit that was passed."""
        if self.largest_rotation > MODERATE_ROTATION_LIMIT:
            logger.warning(
                "A total Lagrangian beam turned by %.2f rad. These elements are for moderate rotations: the error is "
                "about 1 %% at %.1f rad and grows with the rotation squared, whatever the mesh (EL-015). Use a "
                "corotational element, such as CorotationalTimoshenkoBeamElement3D or "
                "CorotationalEulerBernoulliBeamElement3D.", self.largest_rotation, MODERATE_ROTATION_LIMIT)
        if self.largest > BENDING_MESH_LIMIT:
            logger.warning(
                "The mesh may be too coarse for these corotational beams (EL-013): element %d reached a bending "
                "rotation x length / radius of gyration of %.2f, and above %.1f the result can be off (about 0.1 %% "
                "at 0.5, 2 %% at 2, 10 %% at 5, more beyond). Use about %d times as many elements, and check that "
                "the answer stays the same.",
                self.element_id, self.largest, BENDING_MESH_LIMIT,
                int(np.ceil(np.sqrt(self.largest / BENDING_MESH_LIMIT))))
