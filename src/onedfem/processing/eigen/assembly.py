# processing/eigen/assembly.py
"""
Assemble global stiffness and mass matrices for §2 eigen / undamped vibration analysis.

The element scatter is ``onedfem.processing.common``'s, which §5 linear buckling shares; no imports
from ``onedfem.processing.static``.
"""

import logging
import numpy as np
from pathlib import Path
from scipy.sparse import coo_matrix, csr_matrix
from typing import List, Optional, Tuple

from onedfem.processing.common import (
    compute_local_global_dof_map as _compute_local_global_dof_map,
    scatter_element_matrix as _scatter_element_matrix,
)

_logger = logging.getLogger(__name__)


def assemble_global_matrices(
    elements: List,
    element_stiffness_matrices: Optional[List] = None,
    element_mass_matrices: Optional[List] = None,
    total_dof: Optional[int] = None,
    job_results_dir: Optional[str] = None,
) -> Tuple[csr_matrix, csr_matrix, List[np.ndarray]]:
    """
    Assemble global K and M for eigen / modal vibration analysis.

    Parameters
    ----------
    elements : list
        Element objects with assemble_global_dof_indices().
    element_stiffness_matrices : list, optional
        Per-element K_e (dense or sparse).
    element_mass_matrices : list, optional
        Per-element M_e (dense or sparse).
    total_dof : int, optional
        Total number of global DOFs.
    job_results_dir : str, optional
        Directory for logging.

    Returns
    -------
    K_global : csr_matrix
    M_global : csr_matrix
    local_global_dof_map : list of ndarray
    """
    if not elements:
        raise ValueError("No elements provided")
    if total_dof is None or total_dof <= 0:
        raise ValueError("total_dof must be a positive integer")
    n_el = len(elements)
    if element_stiffness_matrices is not None and len(element_stiffness_matrices) != n_el:
        raise ValueError("element_stiffness_matrices length does not match elements")
    if element_mass_matrices is not None and len(element_mass_matrices) != n_el:
        raise ValueError("element_mass_matrices length does not match elements")

    job_path = Path(job_results_dir) if job_results_dir else None
    if job_path:
        logs_dir = job_path.parent / "logs"
        logs_dir.mkdir(parents=True, exist_ok=True)

    local_global_dof_map = _compute_local_global_dof_map(elements, total_dof)

    all_k_rows, all_k_cols, all_k_data = [], [], []
    all_m_rows, all_m_cols, all_m_data = [], [], []

    if element_stiffness_matrices is not None:
        for Ke, dof in zip(element_stiffness_matrices, local_global_dof_map):
            r, c, d = _scatter_element_matrix(Ke, dof)
            all_k_rows.append(r)
            all_k_cols.append(c)
            all_k_data.append(d)
    if element_mass_matrices is not None:
        for Me, dof in zip(element_mass_matrices, local_global_dof_map):
            r, c, d = _scatter_element_matrix(Me, dof)
            all_m_rows.append(r)
            all_m_cols.append(c)
            all_m_data.append(d)

    if all_k_data:
        K_global = coo_matrix(
            (
                np.concatenate(all_k_data),
                (np.concatenate(all_k_rows), np.concatenate(all_k_cols)),
            ),
            shape=(total_dof, total_dof),
            dtype=np.float64,
        ).tocsr()
    else:
        K_global = csr_matrix((total_dof, total_dof), dtype=np.float64)

    if all_m_data:
        M_global = coo_matrix(
            (
                np.concatenate(all_m_data),
                (np.concatenate(all_m_rows), np.concatenate(all_m_cols)),
            ),
            shape=(total_dof, total_dof),
            dtype=np.float64,
        ).tocsr()
    else:
        M_global = csr_matrix((total_dof, total_dof), dtype=np.float64)

    _logger.info(
        "Eigen assembly: K nnz=%s, M nnz=%s",
        K_global.nnz,
        M_global.nnz,
    )
    return K_global, M_global, local_global_dof_map
