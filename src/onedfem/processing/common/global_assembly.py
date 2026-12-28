# processing/common/global_assembly.py
"""Global scatter of element matrices, shared by the eigen, buckling and harmonic kernels.

``compute_local_global_dof_map`` and ``scatter_element_matrix`` follow the static assembly's
DOF convention; ``assemble_global_geometric_stiffness`` builds the global geometric stiffness
that linear buckling, P-delta and the prestressed eigen problems (rotating frame, hydrostatic
load) add to ``K``.
"""

import logging
from typing import Any, List, Tuple, Union

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix

__all__ = ["assemble_global_geometric_stiffness", "compute_local_global_dof_map", "scatter_element_matrix"]

logger = logging.getLogger(__name__)


def compute_local_global_dof_map(elements: List, total_dof: int) -> List[np.ndarray]:
    """Compute global DOF indices for each element (same convention as static)."""
    local_global_dof_map = []
    for elem in elements:
        element_id = int(elem.element_id)
        dof = elem.assemble_global_dof_indices()
        validated_dof = np.asarray(dof, dtype=np.int32).ravel()
        if validated_dof.size == 0:
            raise ValueError(f"Element {element_id}: empty DOF mapping")
        if validated_dof.min() < 0:
            raise ValueError(f"Element {element_id}: negative DOF index")
        if validated_dof.max() >= total_dof:
            raise ValueError(f"Element {element_id}: DOF index >= total_dof {total_dof}")
        if len(np.unique(validated_dof)) != len(validated_dof):
            raise ValueError(f"Element {element_id}: duplicate DOF indices")
        local_global_dof_map.append(validated_dof)
    return local_global_dof_map


def scatter_element_matrix(
    mat: Union[np.ndarray, coo_matrix], dof_map: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (rows, cols, data) in global indexing for one element matrix."""
    if dof_map.size == 0:
        return np.array([]), np.array([]), np.array([])
    if isinstance(mat, np.ndarray):
        coo = coo_matrix(mat)
    else:
        coo = mat.tocoo() if not isinstance(mat, coo_matrix) else mat
    if coo.shape != (dof_map.size, dof_map.size):
        raise ValueError(f"Matrix shape {coo.shape} does not match DOF size {dof_map.size}")
    rows = dof_map[coo.row]
    cols = dof_map[coo.col]
    return rows.astype(np.int32), cols.astype(np.int32), coo.data.astype(np.float64)


def assemble_global_geometric_stiffness(
    elements: "List[Any]",
    U_global: "np.ndarray",
    total_dof: "int",
) -> "csr_matrix":
    """
    Assemble :math:`\\mathbf{K}_g` (global geometric / stress stiffness) from element
    :meth:`linear_geometric_stiffness_matrix` and a reference displacement field.
    """
    if not elements:
        raise ValueError("No elements for geometric stiffness assembly")
    U = np.asarray(U_global, dtype=np.float64).ravel()
    if U.size != total_dof:
        raise ValueError(f"U_global size {U.size} != total_dof {total_dof}")

    local_global_dof_map = compute_local_global_dof_map(elements, total_dof)
    rows_all: List[np.ndarray] = []
    cols_all: List[np.ndarray] = []
    data_all: List[np.ndarray] = []

    for elem, dof_map in zip(elements, local_global_dof_map):
        U_e = U[dof_map]
        if not hasattr(elem, "linear_geometric_stiffness_matrix"):
            raise TypeError(
                f"Element {elem.element_id} ({type(elem).__name__}) has no linear_geometric_stiffness_matrix — "
                "use linear Euler–Bernoulli or Timoshenko beams for buckling."
            )
        Kg = elem.linear_geometric_stiffness_matrix(U_e)
        r, c, d = scatter_element_matrix(Kg, dof_map)
        rows_all.append(r)
        cols_all.append(c)
        data_all.append(d)

    Kg_global = coo_matrix(
        (
            np.concatenate(data_all),
            (np.concatenate(rows_all), np.concatenate(cols_all)),
        ),
        shape=(total_dof, total_dof),
        dtype=np.float64,
    ).tocsr()
    logger.info("Geometric stiffness assembled: nnz=%s", Kg_global.nnz)
    return Kg_global
