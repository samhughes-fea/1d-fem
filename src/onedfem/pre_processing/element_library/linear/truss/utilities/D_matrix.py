# pre_processing/element_library/linear/truss/utilities/D_matrix.py
"""
Material stiffness D (3, 3): diag(EA, κGA, GJ_t) for ε = [ε_axial, γ_transverse, φ_torsion].

Used in `K_e += B.T @ D @ B * w_g * detJ`.
"""

import numpy as np
from typing import Dict
from dataclasses import dataclass, field


@dataclass(frozen=True)
class MaterialStiffnessOperator:
    """
    Constitutive operator for 3-D Truss elements (axial + transverse shear + torsion).

    Strain: ε = [ ε_axial  γ_transverse  φ_torsion ]ᵀ
    Stress resultants: N = D @ ε

    D = diag(EA, κGA, GJ_t)
    - EA = axial stiffness
    - κGA = shear correction × G × A (transverse)
    - GJ_t = torsional stiffness

    Parameters
    ----------
    youngs_modulus : float
        Young's modulus E [Pa].
    shear_modulus : float
        Shear modulus G [Pa].
    cross_section_area : float
        Cross-sectional area A [m²].
    torsion_constant : float
        Saint-Venant torsion constant J_t [m⁴], a geometric constant; ``D`` holds the
        torsional stiffness ``G J_t`` [N m²]. Not the polar moment ``I_p``.
    shear_correction_factor : float, default 5/6
        κ for transverse shear (κGA).

    Notes
    -----
    Canonical `D` block (truss reduction):

    ::

        S = D ε
        ε = [ε_axial, γ_transverse, φ_torsion]^T
        S = [N_axial, V_transverse, T]^T

        D =
        [ EA    0    0   ]
        [ 0    κGA   0   ]
        [ 0     0   GJ_t ]

    **D tensor (shape (3, 3))**: diag(EA, κGA, GJ_t) with zero off-diagonals.
    **Resultants:** S = [N_axial, V_transverse, T] = D @ [ε_axial, γ_transverse, φ_torsion].
    **N/B linkage:** parent truss element uses reduced shape/strain operators, then sums
    ``K_e += B.T @ D @ B * w_g * detJ``.

    See Also
    --------
    linear_truss_3D.LinearTrussElement3D
    """

    youngs_modulus: float
    shear_modulus: float
    cross_section_area: float
    torsion_constant: float
    shear_correction_factor: float = 5.0 / 6.0

    _D_assembly: np.ndarray = field(init=False, repr=False)
    _D_postprocess: np.ndarray = field(init=False, repr=False)
    _energy_components: Dict[str, np.ndarray] = field(init=False, repr=False)

    def __post_init__(self):
        self._validate_properties()
        self._build_constitutive_matrices()

    def _validate_properties(self) -> None:
        if not all(x > 0 for x in (
            self.youngs_modulus,
            self.shear_modulus,
            self.cross_section_area,
            self.torsion_constant,
        )):
            raise ValueError("All stiffness parameters must be strictly positive")
        if not (0 < self.shear_correction_factor <= 1.0):
            raise ValueError("shear_correction_factor must be in (0, 1]")

    def _build_constitutive_matrices(self) -> None:
        # EA, kappa G A and GJ_t from the section provider (``SectionAnalysis.from_isotropic``)
        from onedfem.pre_processing.element_library.isotropic_section import isotropic_stiffness

        D6 = isotropic_stiffness(E=self.youngs_modulus, G=self.shear_modulus, A=self.cross_section_area,
                                 J_t=self.torsion_constant, kappa=self.shear_correction_factor)
        D = D6[np.ix_([0, 3, 5], [0, 3, 5])].copy()
        EA, kappa_GA, GJ_t = D[0, 0], D[1, 1], D[2, 2]
        object.__setattr__(self, '_D_assembly', D)
        object.__setattr__(self, '_D_postprocess', D.copy())
        object.__setattr__(self, '_energy_components', {
            'axial': np.diag([EA, 0.0, 0.0]),
            'transverse': np.diag([0.0, kappa_GA, 0.0]),
            'torsion': np.diag([0.0, 0.0, GJ_t]),
        })

    def assembly_form(self) -> np.ndarray:
        """Return 3×3 D-matrix for stiffness assembly."""
        return self._D_assembly

    def postprocessing_form(self) -> np.ndarray:
        """Return ``D`` (3, 3) for resultants ``S = D @ eps`` and energy post-processing."""
        return self._D_postprocess

    def compute_stress_resultants(self, strain: np.ndarray) -> np.ndarray:
        """
        Section resultants ``S = D @ strain`` (truss Voigt, length 3).

        Parameters
        ----------
        strain : np.ndarray, shape (3,) or (3, n)
            ``[eps_axial, gamma_transverse, phi_torsion]`` matching ``B_matrix``.

        Returns
        -------
        np.ndarray
            Same shape as ``strain``; rows ``[N_axial, V_transverse, T]`` (axial force, transverse shear, torque).
        """
        return self.postprocessing_form() @ np.asarray(strain, dtype=np.float64)

    def energy_density_components(self, strain: np.ndarray) -> Dict[str, float]:
        """Strain energy density breakdown: total, axial, transverse, torsion. strain shape (3,)."""
        e = np.asarray(strain, dtype=np.float64).reshape(3)
        out = {'total': float(0.5 * e.T @ self._D_postprocess @ e)}
        for k, v in self._energy_components.items():
            out[k] = float(0.5 * e.T @ v @ e)
        return out
