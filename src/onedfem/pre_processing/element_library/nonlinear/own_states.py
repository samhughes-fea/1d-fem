# pre_processing/element_library/nonlinear/own_states.py
"""Strains, section forces and energy at the Gauss points of the nonlinear beams that are not
corotational (bug PP-007).

``B`` on the total displacements is not the strain of a beam that has turned: a rotation ``t``
shortens the beam along its old axis by ``t^2 / 2``, which ``B U`` counts as compression. Each
beam gives the strain its own internal force works with instead:

- **total Lagrangian** beams (Euler–Bernoulli, Timoshenko, Reddy, Levinson and the geometrically
  exact shear-deformable beam on its total Lagrangian path): the cached ``B U`` plus the
  nonlinear part of their Green–Lagrange (or engineering) strain at the point;
- **updated Lagrangian** beams: ``B`` of the current chord on the displacements, in its axes, that
  strained the element over all the steps;
- the **unshearable GEBT** beam: ``B`` on its deformational displacements ``p``, rigid motion taken out.

Stresses are ``D`` times the strain, less a thermal load's free strain, as in a linear job.
"""

from __future__ import annotations

from typing import Any, List, Sequence, Tuple

import numpy as np


def states_from_strains(element: Any, gauss_data: Sequence[Any],
                        strains: Sequence[np.ndarray]) -> List[Tuple[np.ndarray, np.ndarray, float]]:
    """``(strain, stress, energy per length)`` at each Gauss point of ``gauss_data``."""
    thermal = getattr(element, "thermal_load", None) is not None
    out = []
    for gp, strain in zip(gauss_data, strains):
        strain = np.asarray(strain, dtype=np.float64)
        elastic = strain - element.thermal_strain(strain.size) if thermal else strain
        stress = gp.D_matrix @ elastic
        out.append((strain, stress, 0.5 * float(elastic @ stress)))
    return out


def padded(u: np.ndarray, n: int) -> np.ndarray:
    """``u`` cut or padded with zeros to ``n`` entries."""
    out = np.zeros(n, dtype=np.float64)
    m = min(n, u.size)
    out[:m] = u[:m]
    return out


__all__ = ["states_from_strains", "padded"]
