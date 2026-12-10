"""SV-002: constrained DOFs spread through the pencil must not spoil the dense eigen solve."""

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix

from onedfem.processing.eigen.boundary_conditions import apply_boundary_conditions
from onedfem.processing.eigen.smallest_generalized_eigenpairs import smallest_generalized_eigenpairs


def _pencil(n: int):
    """A fully coupled positive definite pencil, masses spread over six decades."""
    rng = np.random.default_rng(0)
    B = rng.standard_normal((n, n))
    return B @ B.T + np.eye(n), np.diag(rng.uniform(1e-6, 1.0, n))


def test_interior_constraints_give_the_reduced_eigenvalues():
    K, M = _pencil(60)
    fixed = np.arange(0, 60, 3)                         # every third DOF held, as a held plane
    K_mod, M_mod, bc = apply_boundary_conditions(csr_matrix(K), csr_matrix(M), fixed_dofs=fixed)
    free = np.setdiff1d(np.arange(60), bc)
    ref = eigh(K[np.ix_(free, free)], M[np.ix_(free, free)], eigvals_only=True)[:6]
    lam, Phi = smallest_generalized_eigenpairs(K_mod, M_mod, 6)
    np.testing.assert_allclose(lam, ref, rtol=1e-10)
    assert np.abs(Phi[bc]).max() == 0.0                 # held DOFs do not move
    np.testing.assert_allclose(Phi.T @ M_mod.toarray() @ Phi, np.eye(6), atol=1e-10)
