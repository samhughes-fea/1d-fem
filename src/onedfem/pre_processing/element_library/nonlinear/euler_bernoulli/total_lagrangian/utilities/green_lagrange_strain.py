# pre_processing/element_library/nonlinear/euler_bernoulli/total_lagrangian/utilities/green_lagrange_strain.py
"""
Green–Lagrange strain utilities — **Total Lagrangian (TL)** 2-node 3D Euler–Bernoulli beam.

**Continuum:** In 3D, \\(\\mathbf{E} = \\tfrac{1}{2}(\\mathbf{F}^\\top\\mathbf{F} - \\mathbf{I})\\) (reference coordinates \\(X\\)).
This module implements a **reduced beam Voigt** vector \\(\\mathbf{E} = [E_x,\\kappa_y,\\kappa_z,\\gamma_{xy},\\gamma_{xz},\\phi_x]^T\\) with
\\(\\mathbf{E} = \\mathbf{E}_\\mathrm{lin} + \\mathbf{E}_\\mathrm{nl}\\) and the nonlinear axial strain in ``strain_nonlinear_part``.

**Discrete:** Strain–displacement \\(\\mathbf{E} = (\\mathbf{B}_\\mathrm{lin} + \\mathbf{B}_\\mathrm{nl}(\\mathbf{U}_e))\\,\\mathbf{U}_e\\) in the code’s operator split
(``linearized_strain_displacement`` → \\(\\mathbf{B}_\\mathrm{lin}\\), ``nonlinear_strain_displacement_gradient`` → \\(\\mathbf{B}_\\mathrm{nl}\\)).
Per Gauss point: ``E`` (6,), ``B_lin`` and ``B_nl`` (6, 12); ``dN_dx``, ``d2N_dx2`` (12, 6), ``u_e`` (12,). Shear rows of ``E`` / ``B`` are zero (EB). Parent assembles
\\(\\mathbf{F}_\\mathrm{int}\\) and material tangent with \\(\\mathbf{B}_\\mathrm{tot} = \\mathbf{B}_\\mathrm{lin} + \\mathbf{B}_\\mathrm{nl}\\). See `docs/r/R8_total_lagrangian.md`.
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class GreenLagrangeStrainOperator:
    """
    Green–Lagrange strain measures for a 2-node 3D Euler–Bernoulli beam (Total Lagrangian).

    Reference configuration: initial (undeformed) geometry; all quantities referred to it.
    **Discrete operators:** \\(\\mathbf{E} = \\mathbf{E}_\\mathrm{lin}+\\mathbf{E}_\\mathrm{nl}\\) with \\(\\mathbf{B}_\\mathrm{lin}\\mathbf{U}_e\\) and \\(\\mathbf{B}_\\mathrm{nl}\\) from ``linearized_strain_displacement`` / ``nonlinear_strain_displacement_gradient``.

    Strain vector E = [ε_x, κ_y, κ_z, γ_xy, γ_xz, φ_x]ᵀ with nonlinear terms:

        ε_x  = ∂u_x/∂x + ½(∂u_x/∂x)² + ½(∂u_y/∂x)² + ½(∂u_z/∂x)²   (axial, Green–Lagrange)
        κ_y  = ∂²u_z/∂x²   (bending about y, linear)
        κ_z  = ∂²u_y/∂x²   (bending about z, linear)
        γ_xy = 0, γ_xz = 0   (Euler–Bernoulli: no shear deformation)
        φ_x  = ∂θ_x/∂x (torsion, linear)

    The slopes ∂u_y/∂x and ∂u_z/∂x are those of the whole Hermite interpolation, nodal rotations
    included (EL-016). The curvature is linear: the exact one of a beam that does not stretch is
    v''(1 + v'²/2 + …), which v''(1 + u') misses because a linear u has no u'' (EL-015). The error
    left is of the rotation squared.

    Coordinate mapping (reference): x(ξ) = ((1−ξ)/2)x₁ + ((1+ξ)/2)x₂, dx/dξ = L/2, ∂ξ/∂x = 2/L.

    Parameters
    ----------
    element_length : float
        Reference length L of the beam element (must be > 0).
    include_shear : bool
        For Euler-Bernoulli this is False (no shear strain); kept for API consistency with Timoshenko operator.

    Notes
    -----
    This module only evaluates strain and ``B`` operators at a station; the element loops Gauss points with ``w_g`` and ``detJ``.
    Chord map: ``dx/dxi = L/2``. Moderate-rotation TL (von Kármán): the element takes the mean of the axial strain, see there.

    See Also
    --------
    nonlinear_euler_bernoulli_3D.NonlinearEulerBernoulliBeamElement3D
    docs/r/R8_total_lagrangian.md
    """

    element_length: float
    include_shear: bool = False

    def __post_init__(self) -> None:
        if self.element_length <= 0:
            raise ValueError(f"element_length must be positive, got {self.element_length}")

    @staticmethod
    def slope_rows(dN_dx: np.ndarray) -> np.ndarray:
        """Rows (2, 12) that give ``u_y'`` and ``u_z'`` of the Hermite interpolation from ``u_e``."""
        rows = np.zeros((2, 12), dtype=np.float64)
        rows[0, [1, 7, 5, 11]] = dN_dx[[1, 7, 5, 11], [1, 1, 5, 5]]
        rows[1, [2, 8, 4, 10]] = dN_dx[[2, 8, 4, 10], [2, 2, 4, 4]]
        return rows

    def strain_linear_part(
        self,
        dN_dx: np.ndarray,
        d2N_dx2: np.ndarray,
        u_e: np.ndarray,
    ) -> np.ndarray:
        """
        Linear part of Green–Lagrange strain at one point: E_lin = B_lin @ u_e.

        Parameters
        ----------
        dN_dx : np.ndarray, shape (12, 6)
            First derivatives of shape functions w.r.t. x (physical).
        d2N_dx2 : np.ndarray, shape (12, 6)
            Second derivatives w.r.t. x (for curvature).
        u_e : np.ndarray, shape (12,)
            Element displacement vector [u_x1, u_y1, u_z1, θ_x1, θ_y1, θ_z1, u_x2, ...].

        Returns
        -------
        E_lin : np.ndarray, shape (6,)
            Linear strain vector [ε_x, κ_y, κ_z, γ_xy, γ_xz, φ_x].
        """
        B_lin = self.linearized_strain_displacement(dN_dx, d2N_dx2)
        return (B_lin @ u_e).ravel()

    def strain_nonlinear_part(
        self,
        dN_dx: np.ndarray,
        d2N_dx2: np.ndarray,
        u_e: np.ndarray,
    ) -> np.ndarray:
        """
        Nonlinear part of Green–Lagrange strain: axial ½(u_x'² + u_y'² + u_z'²).

        Parameters
        ----------
        dN_dx : np.ndarray, shape (12, 6)
            First derivatives of shape functions w.r.t. x.
        d2N_dx2 : np.ndarray, shape (12, 6)
            Second derivatives w.r.t. x (for curvature).
        u_e : np.ndarray, shape (12,)
            Element displacement vector.

        Returns
        -------
        E_nl : np.ndarray, shape (6,)
            Nonlinear strain [ε_nl, 0, 0, 0, 0, 0].
        """
        du_dx = dN_dx[0, 0] * u_e[0] + dN_dx[6, 0] * u_e[6]
        dv_dx, dw_dx = self.slope_rows(dN_dx) @ u_e
        e_nl = np.zeros(6, dtype=np.float64)
        e_nl[0] = 0.5 * (du_dx ** 2 + dv_dx ** 2 + dw_dx ** 2)
        return e_nl

    def nonlinear_strain_displacement_gradient(
        self,
        dN_dx: np.ndarray,
        d2N_dx2: np.ndarray,
        u_e: np.ndarray,
    ) -> np.ndarray:
        """
        Gradient of E_nl w.r.t. u_e: B_nl such that dE_nl/du_e = B_nl (6×12).
        Used for consistent tangent: ``K_mat += sum_g B_tot.T @ D @ B_tot * w_g * detJ`` with ``B_tot = B_lin + B_nl``.

        Parameters
        ----------
        dN_dx : np.ndarray, shape (12, 6)
            First derivatives of shape functions w.r.t. x.
        d2N_dx2 : np.ndarray, shape (12, 6)
            Second derivatives w.r.t. x.
        u_e : np.ndarray, shape (12,)
            Element displacement vector.

        Returns
        -------
        B_nl : np.ndarray, shape (6, 12)
        """
        du_dx = dN_dx[0, 0] * u_e[0] + dN_dx[6, 0] * u_e[6]
        dv_dx, dw_dx = self.slope_rows(dN_dx) @ u_e
        B_nl = np.zeros((6, 12), dtype=np.float64)
        # Only the axial row is nonlinear: d(ε_nl)/du_e
        B_nl[0] = dv_dx * self.slope_rows(dN_dx)[0] + dw_dx * self.slope_rows(dN_dx)[1]
        B_nl[0, 0] = du_dx * dN_dx[0, 0]
        B_nl[0, 6] = du_dx * dN_dx[6, 0]
        return B_nl

    def linearized_strain_displacement(
        self,
        dN_dx: np.ndarray,
        d2N_dx2: np.ndarray,
        N: np.ndarray | None = None,
    ) -> np.ndarray:
        """
        Linearized strain-displacement ``B_lin`` (6, 12); element uses ``B_lin`` in ``F_int`` and in linear stiffness part.

        Same structure as the linear Euler–Bernoulli B matrix. Shear rows (3, 4) are zero.

        Returns
        -------
        B_lin : np.ndarray, shape (6, 12)
        """
        B_lin = np.zeros((6, 12), dtype=np.float64)
        # Axial: ε_x = ∂u_x/∂x  -> rows 0,6
        B_lin[0, 0] = dN_dx[0, 0]
        B_lin[0, 6] = dN_dx[6, 0]
        # Bending κ_y = ∂²u_z/∂x² (and θ_y terms if any)
        B_lin[1, 2] = d2N_dx2[2, 2]
        B_lin[1, 8] = d2N_dx2[8, 2]
        B_lin[1, 4] = d2N_dx2[4, 4]
        B_lin[1, 10] = d2N_dx2[10, 4]
        # Bending κ_z = ∂²u_y/∂x²
        B_lin[2, 1] = d2N_dx2[1, 1]
        B_lin[2, 7] = d2N_dx2[7, 1]
        B_lin[2, 5] = d2N_dx2[5, 5]
        B_lin[2, 11] = d2N_dx2[11, 5]
        # Shear: γ_xy = γ_xz = 0 for Euler–Bernoulli (rows 3, 4 left zero)
        # Torsion φ_x = ∂θ_x/∂x
        B_lin[5, 3] = dN_dx[3, 3]
        B_lin[5, 9] = dN_dx[9, 3]
        return B_lin
