# Nonlinear Euler–Bernoulli beam element (3D, Total Lagrangian)

2-node 3D **geometrically nonlinear** Euler–Bernoulli beam: Green–Lagrange strain, no shear deformation (\(\gamma_{xy} = \gamma_{xz} = 0\)). The element uses the **generalised 3D** layout: tangent stiffness **K_T** and internal force **F_int** are **(12×12)** and **(12×1)**. Formulation is **Total Lagrangian** (all quantities referred to the initial configuration).

---

## Full formulation document

The tensor mathematics (strain, stress, tangent stiffness, Newton–Raphson) is described in:

**[docs/r/R8_total_lagrangian.md](../../../../../../docs/r/R8_total_lagrangian.md)**

The following summarises the **tensor overview** for the Euler–Bernoulli nonlinear element.

---

## Reference configuration and coordinate mapping

- **Reference**: Initial (undeformed) geometry; element length \(L\); same local frame as the linear formulation.
- **Coordinate mapping**: \(x(\xi) = \frac{1-\xi}{2} x_1 + \frac{1+\xi}{2} x_2\), \(\frac{\mathrm{d}x}{\mathrm{d}\xi} = L/2\), \(\frac{\partial\xi}{\partial x} = 2/L\).

---

## Strain vector (full 6-component view, Green–Lagrange)

\[
\mathbf{E} = [\varepsilon_x,\, \kappa_y,\, \kappa_z,\, \gamma_{xy},\, \gamma_{xz},\, \phi_x]^\top \quad \text{shape } (6,).
\]

**Decomposition**: \(\mathbf{E} = \mathbf{E}_{\mathrm{lin}}(\mathbf{u}) + \mathbf{E}_{\mathrm{nl}}(\mathbf{u})\).

For **nonlinear Euler–Bernoulli**:

- **Axial (Green–Lagrange)**: \(\varepsilon_x = \frac{\partial u_x}{\partial x} + \frac{1}{2}\bigl(\frac{\partial u_x}{\partial x}\bigr)^2 + \frac{1}{2}\bigl(\frac{\partial u_y}{\partial x}\bigr)^2 + \frac{1}{2}\bigl(\frac{\partial u_z}{\partial x}\bigr)^2\).
  The element takes its **mean** over the element, with the slopes of the whole Hermite interpolation: pointwise it would lock, because \(u_x\) is linear.
- **Bending** \(\kappa_y\), \(\kappa_z\): linear, as in the linear beam (von Kármán). The error is of the rotation squared; jobs warn above 0.1 rad.
- **Shear**: \(\gamma_{xy} = \gamma_{xz} = 0\) (Euler–Bernoulli).
- **Torsion**: \(\phi_x = \frac{\partial\theta_x}{\partial x}\) (linear).

---

## Stress resultants (complete set)

Full set **N**, **M_y**, **M_z**, **V_y**, **V_z**, **T**. Second Piola–Kirchhoff stress resultants from \(\mathbf{S} = \mathbf{D}\,\mathbf{E}\) (same **D** as linear). Section forces from strain: **N**, **M_y**, **M_z** (and **V_y** = **V_z** = 0 from constitutive) drive the geometric stiffness **K_σ**.

---

## Tangent stiffness

\[
\mathbf{K}_T = \mathbf{K}_\mathrm{mat} + \mathbf{K}_\sigma \quad \text{both shape } (12, 12).
\]

- **Material part**: \(\sum_g \mathbf{B}^\top \mathbf{D}\,\mathbf{B}\, w_g \det J\) with the current \(\mathbf{B}\).
- **K_σ (stress stiffness)**: the axial force times the second derivative of the mean axial strain. The sum is the exact derivative of the internal force.

---

## Operator / code reference

| Concept | Class / method |
|--------|-----------------|
| Green–Lagrange strain | `GreenLagrangeStrainOperator`, [utilities/green_lagrange_strain.py](utilities/green_lagrange_strain.py) |
| Linear / nonlinear strain | `strain_linear_part`, `strain_nonlinear_part` |
| Strain–displacement (linearized) | `linearized_strain_displacement` |
| Section forces from strain | `StressResultantOperator.section_forces_from_strain`, [utilities/stress_resultant.py](utilities/stress_resultant.py) |
| Mean axial strain with its first and second derivatives | `NonlinearEulerBernoulliBeamElement3D._membrane` |

For residual, Newton–Raphson, and logging details, see the [Total Lagrangian document](../../../../../../docs/r/R8_total_lagrangian.md).
