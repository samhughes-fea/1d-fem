"""Nodal DOF names of ``prescribed_displacement.txt`` and the other job files.

The six standard beam DOFs ``UX, UY, UZ, RX, RY, RZ``, then ``Q1 … Qn`` for a node's extra
DOFs, with ``W`` / ``CHI`` as aliases of ``Q1``. The mesh stride itself is
``element_library.dof_layout``'s.
"""

from __future__ import annotations

from typing import Dict, List

__all__ = ["STANDARD_DOFS_PER_NODE", "STANDARD_DOF_NAMES", "WARPING_ALIASES", "dof_name_map", "dof_names"]

STANDARD_DOFS_PER_NODE = 6
STANDARD_DOF_NAMES = ("UX", "UY", "UZ", "RX", "RY", "RZ")
WARPING_ALIASES = ("W", "CHI")


def dof_names(dof_per_node: int) -> List[str]:
    """Canonical nodal DOF names for a mesh stride (``W`` for a single extra DOF)."""
    _check(dof_per_node)
    n_extra = dof_per_node - STANDARD_DOFS_PER_NODE
    if n_extra == 1:
        return list(STANDARD_DOF_NAMES) + ["W"]
    return list(STANDARD_DOF_NAMES) + [f"Q{k}" for k in range(1, n_extra + 1)]


def dof_name_map(dof_per_node: int) -> Dict[str, int]:
    """Every accepted DOF name (upper case) to its local index for a mesh stride."""
    _check(dof_per_node)
    names = {n: i for i, n in enumerate(STANDARD_DOF_NAMES)}
    n_extra = dof_per_node - STANDARD_DOFS_PER_NODE
    for k in range(1, n_extra + 1):
        names[f"Q{k}"] = STANDARD_DOFS_PER_NODE + k - 1
    if n_extra >= 1:
        for alias in WARPING_ALIASES:
            names[alias] = STANDARD_DOFS_PER_NODE
    return names


def _check(dof_per_node: int) -> None:
    if int(dof_per_node) != dof_per_node or dof_per_node < STANDARD_DOFS_PER_NODE:
        raise ValueError(f"dof_per_node must be an integer >= {STANDARD_DOFS_PER_NODE}, got {dof_per_node}")
