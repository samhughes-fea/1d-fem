# pre_processing/element_library/linear/beam/fosdt/section_field/section_span.py
"""What a section-field beam element is built from ([R26](docs/r/R26_section_field_beam.md)): one station's
operators on the section's nodal unknowns, and the fields kept at each end of the element."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

#: A rigid motion may store this much energy, relative to the terms that cancel in it.
RIGID_TOLERANCE = 1e-9


@dataclass(frozen=True)
class SectionOperators:
    """One station's energy on its nodal unknowns ``U``, from the section provider (never assembled here).

    Per unit length ``1/2 [U'; U]^T [[xx, xs], [xs^T, ss]] [U'; U]``, ``U'`` at fixed material point, and
    ``1/2 U_t^T mass U_t``. On a tapered member the operators hold the drift of the material points and the
    tilt of the plies. Each is ``(N, N)``, dense or sparse; ``xx``, ``ss`` and ``mass`` are symmetric.
    """

    xx: Any
    xs: Any
    ss: Any
    mass: Optional[Any] = None

    def __post_init__(self) -> None:
        n = self.xx.shape[0]
        for name in ("xx", "xs", "ss", "mass"):
            A = getattr(self, name)
            if A is not None and A.shape != (n, n):
                raise ValueError(f"SectionOperators.{name} is {A.shape}, expected {(n, n)}")

    @property
    def size(self) -> int:
        return int(self.xx.shape[0])

    def energy(self, dU: np.ndarray, U: np.ndarray) -> np.ndarray:
        """``[dU; U]^T [[xx, xs], [xs^T, ss]] [dU; U]`` for columns ``dU``, ``U``: (n, n), symmetric."""
        X = dU.T @ np.asarray(self.xs @ U)
        K = dU.T @ np.asarray(self.xx @ dU) + X + X.T + U.T @ np.asarray(self.ss @ U)
        return 0.5 * (K + K.T)


@dataclass(frozen=True)
class SectionSpan:
    """One element: the station at its middle and the fields ``Phi`` kept at its two nodes.

    ``fields_1`` is ``(N, n_1)`` and ``fields_2`` ``(N, n_2)``, in the element's axes. Their first six columns
    are the section's rigid motions ``[u, v, w, theta_x, theta_y, theta_z]`` on that end's own nodes. The other
    columns are free: any sign, order or number, not the same at the two ends. Row ``i`` is the same material
    point at both ends and at the station (corresponding meshes).

    A rigid motion of the element strains nothing only if the station lies on the straight lines between
    corresponding nodes of the ends: nodes at the mean of the two ends' and taper rates equal to their
    difference over the element's length. ``rigid_energy`` measures it.
    """

    station: SectionOperators
    fields_1: np.ndarray
    fields_2: np.ndarray
    label: str = field(default="", compare=False)

    def __post_init__(self) -> None:
        for name in ("fields_1", "fields_2"):
            Phi = np.asarray(getattr(self, name), dtype=np.float64)
            if Phi.ndim != 2 or Phi.shape[0] != self.station.size or Phi.shape[1] < 6:
                raise ValueError(f"SectionSpan.{name} is {Phi.shape}, expected ({self.station.size}, n) with n >= 6")
            object.__setattr__(self, name, Phi)

    @property
    def n_fields(self) -> Tuple[int, int]:
        return self.fields_1.shape[1], self.fields_2.shape[1]

    def rigid_energy(self, length: float) -> np.ndarray:
        """(6,): the energy of each rigid motion of the element over the size of the terms that cancel in it."""
        out = np.zeros(6)
        P1, P2 = self.fields_1[:, :6], self.fields_2[:, :6]
        for k in range(6):
            a, b = P1[:, k].copy(), P2[:, k].copy()
            if k == 4:                                       # w = -x theta_y, x from the middle
                a, b = a + P1[:, 2] * length / 2, b - P2[:, 2] * length / 2
            elif k == 5:                                     # v = x theta_z
                a, b = a - P1[:, 1] * length / 2, b + P2[:, 1] * length / 2
            dU, U = ((b - a) / length)[:, None], ((a + b) / 2)[:, None]
            st = self.station
            size = max(float(abs(dU.T @ (st.xx @ dU))[0, 0]), float(abs(U.T @ (st.ss @ U))[0, 0]),
                       float(abs(P1[:, :1].T @ (st.xx @ P1[:, :1]))[0, 0]))
            out[k] = abs(float(st.energy(dU, U)[0, 0])) / size if size else 0.0
        return out


def unused_amplitudes(spans: Sequence[SectionSpan], connectivity: np.ndarray) -> List[Tuple[int, int]]:
    """``[(node, local DOF), ...]`` to hold: amplitudes a node does not have, when others have more.

    Every node of a mesh carries the same number of DOFs, the largest number of fields of any node. Raises when
    two elements give one node different fields: the amplitudes are shared, so the fields must be."""
    at: Dict[int, np.ndarray] = {}
    for span, (a, b) in zip(spans, np.asarray(connectivity, dtype=int)):
        for node, Phi in ((int(a), span.fields_1), (int(b), span.fields_2)):
            seen = at.setdefault(node, Phi)
            if seen is not Phi and not np.array_equal(seen, Phi):
                raise ValueError(f"Node {node}: the elements that share it carry different section fields")
    most = max(Phi.shape[1] for Phi in at.values())
    return [(node, k) for node in sorted(at) for k in range(at[node].shape[1], most)]
