# processing/transient/nonlinear_assembly.py
"""Global internal force and tangent stiffness of a mixed mesh at a displacement state.

An element that has ``internal_force_vector`` and ``tangent_stiffness_matrix`` (the nonlinear
elements) gives both at its DOFs; any other element is linear, ``F_int = K_e u_e`` and
``K_T = K_e``. This is the per-element rule of the nonlinear static runner, assembled
directly to a sparse global matrix for the time integrator.

Public API
----------
InternalStateAssembler.
"""

from __future__ import annotations

from typing import Any, Sequence, Tuple

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix

__all__ = ["InternalStateAssembler", "is_geometrically_nonlinear"]


def is_geometrically_nonlinear(element: Any) -> bool:
    """``True`` when the element gives its own internal force and tangent."""
    return callable(getattr(element, "internal_force_vector", None)) and callable(
        getattr(element, "tangent_stiffness_matrix", None)
    )


def _dense(m: Any) -> np.ndarray:
    return np.asarray(m.toarray() if hasattr(m, "toarray") else m, dtype=np.float64)


class InternalStateAssembler:
    """``u -> (F_int(u), K_T(u))`` on the full DOF vector of a mesh."""

    def __init__(self, elements: Sequence[Any], element_stiffness_matrices: Sequence[Any], total_dof: int):
        self.elements = list(elements)
        self.total_dof = int(total_dof)
        self.maps = [np.asarray(e.assemble_global_dof_indices(), dtype=np.int64).ravel() for e in self.elements]
        self.nonlinear = [is_geometrically_nonlinear(e) for e in self.elements]
        self.K_linear = [None if nl else _dense(K) for nl, K in zip(self.nonlinear, element_stiffness_matrices)]
        rows, cols = [], []
        for g in self.maps:
            rows.append(np.repeat(g, g.size))
            cols.append(np.tile(g, g.size))
        self._rows = np.concatenate(rows) if rows else np.zeros(0, dtype=np.int64)
        self._cols = np.concatenate(cols) if cols else np.zeros(0, dtype=np.int64)

    @property
    def any_nonlinear(self) -> bool:
        return any(self.nonlinear)

    def __call__(self, U: np.ndarray) -> Tuple[np.ndarray, csr_matrix]:
        U = np.asarray(U, dtype=np.float64).ravel()
        F = np.zeros(self.total_dof)
        vals = []
        for el, g, nl, K_lin in zip(self.elements, self.maps, self.nonlinear, self.K_linear):
            u_e = U[g]
            if nl:
                K_e = np.asarray(el.tangent_stiffness_matrix(u_e), dtype=np.float64)
                F_e = np.asarray(el.internal_force_vector(u_e), dtype=np.float64).ravel()
            else:
                K_e = np.asarray(K_lin)
                F_e = K_e @ u_e
            np.add.at(F, g, F_e)
            vals.append(K_e.ravel())
        data = np.concatenate(vals) if vals else np.zeros(0)
        K = coo_matrix((data, (self._rows, self._cols)), shape=(self.total_dof, self.total_dof)).tocsr()
        return F, K

    def update_reference_configurations(self, U: np.ndarray) -> None:
        """Updated Lagrangian elements take the converged state as their new reference."""
        U = np.asarray(U, dtype=np.float64).ravel()
        for el, g in zip(self.elements, self.maps):
            fn = getattr(el, "update_reference_configuration", None)
            if callable(fn):
                fn(U[g])
