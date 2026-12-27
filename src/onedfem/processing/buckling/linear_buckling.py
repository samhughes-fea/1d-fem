# processing/buckling/linear_buckling.py
"""Linear buckling: global geometric stiffness from prestress and eigenpairs for K_L + λ K_σ.

§5 assembly is ``onedfem.processing.common``'s (``assemble_global_geometric_stiffness``, which this
module still offers under its old path) and the constraints are §2's (``onedfem.processing.eigen``).
"""

from __future__ import annotations

import logging
from typing import Optional, Sequence, Tuple

import numpy as np
from scipy import linalg
from scipy.sparse import csr_matrix

from onedfem.processing.common import assemble_global_geometric_stiffness  # noqa: F401  (moved to common; its old path)
from onedfem.processing.eigen import apply_boundary_conditions

logger = logging.getLogger(__name__)


def apply_buckling_boundary_conditions(
    K_global: csr_matrix,
    Kg_global: csr_matrix,
    prescribed_displacements: Optional[dict] = None,
    fixed_dofs: Optional[Sequence[int]] = None,
) -> Tuple[csr_matrix, csr_matrix, np.ndarray]:
    """
    Apply the **same** constrained DOFs as modal vibration: penalty on ``K``,
    zero rows/columns on ``Kg`` at constrained DOFs (no artificial geometric stiffness at supports).
    """
    n = K_global.shape[0]
    dummy_M = csr_matrix((n, n), dtype=np.float64)
    K_mod, _, bc_dofs = apply_boundary_conditions(
        K_global, dummy_M, fixed_dofs=fixed_dofs, prescribed_displacements=prescribed_displacements
    )
    if bc_dofs.size == 0:
        return K_global.copy(), Kg_global.copy(), bc_dofs

    Kg_work = Kg_global.astype(np.float64).tolil()
    for dof in bc_dofs:
        Kg_work[dof, :] = 0.0
        Kg_work[:, dof] = 0.0
        Kg_work[dof, dof] = 0.0
    Kg_mod = Kg_work.tocsr()
    return K_mod, Kg_mod, bc_dofs


#: free DOFs above which a symmetric problem is solved sparse (Lanczos)
_SPARSE_MIN_DOF = 600


def _sparse_buckling(Ks: csr_matrix, Gs: csr_matrix, num_modes: int):
    """Smallest positive ``lambda`` of ``K x = lambda (-K_g) x`` by Lanczos.

    With ``K`` symmetric positive definite (the free block of a symmetric element set) as
    the metric, ``-K_g x = mu K x`` is symmetric-definite and ``lambda = 1 / mu`` for its
    largest ``mu``; ``-K_g`` may be indefinite. Returns ``None`` (use the dense solver) for
    a nonsymmetric ``K``, a failed factorisation or too few positive eigenvalues found.
    """
    from scipy.sparse.linalg import ArpackError, ArpackNoConvergence, LinearOperator, eigsh, splu

    d = abs(Ks - Ks.T)
    if d.nnz and d.max() > 1e-10 * max(abs(Ks).max(), 1.0):
        return None
    K = (0.5 * (Ks + Ks.T)).tocsc()
    G = (-0.5 * (Gs + Gs.T)).tocsc()
    n = K.shape[0]
    k = min(n - 2, num_modes + 4)
    try:
        lu = splu(K)
        Kinv = LinearOperator((n, n), matvec=lu.solve, dtype=np.float64)
        mu, V = eigsh(G, k=k, M=K, Minv=Kinv, which="LA")
    except (ArpackError, ArpackNoConvergence, RuntimeError, ValueError):
        return None
    pos = np.where(mu > 1e-12 * max(abs(mu).max(), 1e-300))[0]
    if pos.size < num_modes:
        return None
    order = pos[np.argsort(-mu[pos])][:num_modes]
    return 1.0 / mu[order], V[:, order]


def solve_linear_buckling_eigenpairs(
    K_mod: csr_matrix,
    Kg_mod: csr_matrix,
    num_modes: int,
    constrained_dofs: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Solve the generalized eigenproblem :math:`\\mathbf{K}\\mathbf{x} = \\mu (-\\mathbf{K}_g)\\mathbf{x}`
    associated with :math:`(\\mathbf{K} + \\lambda \\mathbf{K}_g)\\mathbf{x}=\\mathbf{0}`.

    Parameters
    ----------
    constrained_dofs
        Global indices where modal BCs were applied (penalty on ``K`` and zeroed rows/cols on ``Kg``).
        The eigenproblem is assembled on the **free** subspace so ``-K_g`` is not singular at fixed DOFs.

    Returns
    -------
    lambdas : np.ndarray
        Buckling load factors :math:`\\lambda_i = \\mu_i` (smallest positive controls first instability).
    vectors : np.ndarray
        Mode shapes (columns), same ordering as ``lambdas`` (length ``n`` global DOFs).
    """
    num_modes = max(int(num_modes), 1)
    n = K_mod.shape[0]
    if constrained_dofs is not None and np.asarray(constrained_dofs).size > 0:
        cd = np.unique(np.asarray(constrained_dofs, dtype=np.int32).ravel())
        mask = np.ones(n, dtype=bool)
        mask[cd] = False
        free = np.nonzero(mask)[0]
    else:
        free = np.arange(n, dtype=np.int32)

    if free.size == 0:
        raise RuntimeError("Buckling eigenproblem has no free DOFs after boundary conditions.")

    Ks = csr_matrix(K_mod)[free][:, free]
    Gs = csr_matrix(Kg_mod)[free][:, free]
    if free.size > _SPARSE_MIN_DOF:
        out = _sparse_buckling(Ks, Gs, num_modes)
        if out is not None:
            lambdas, vecs_free = out
            vectors = np.zeros((n, vecs_free.shape[1]), dtype=np.float64)
            vectors[free, :] = vecs_free
            return lambdas, vectors
    Kd = Ks.toarray()
    Gd = Gs.toarray()
    rhs = -Gd
    # Symmetrize round-off only: a Petrov-Galerkin (Levinson) K is genuinely nonsymmetric.
    if np.allclose(Kd, Kd.T, rtol=1e-10, atol=1e-12 * max(np.abs(Kd).max(), 1.0)):
        Kd = 0.5 * (Kd + Kd.T)
    rhs = 0.5 * (rhs + rhs.T)

    # ``eigh`` requires a definite metric; :math:`-\\mathbf{K}_g` may be indefinite under compression.
    evals_c, evecs_free = linalg.eig(Kd, rhs)
    evals = np.asarray(evals_c, dtype=np.complex128)
    imag_tol = 1e-9 * np.maximum(1.0, np.abs(evals.real))
    stable = np.abs(evals.imag) <= imag_tol
    evals = np.real(evals[stable])
    evecs_free = np.real(evecs_free[:, stable])
    positive = evals > 0
    if not np.any(positive):
        raise RuntimeError(
            "No positive buckling eigenvalues — check prestress (compression) and boundary conditions."
        )
    idx_pos = np.where(positive)[0]
    order = idx_pos[np.argsort(evals[idx_pos])][:num_modes]
    lambdas = evals[order]
    vecs_free = evecs_free[:, order]
    vectors = np.zeros((n, vecs_free.shape[1]), dtype=np.float64)
    vectors[free, :] = vecs_free
    return lambdas, vectors
