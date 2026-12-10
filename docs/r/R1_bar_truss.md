# R1 · Bar and Truss 3D formulation

## Stiffness

- **Bar-3D** and **Truss-3D** assemble the element stiffness as **K_e = ∫ Bᵀ D B dx** (same as beam formulations).
- Integration uses **Gauss–Legendre** quadrature. Default quadrature order is 1 (exact for constant B); it can be set explicitly or derived from `integration_orders` (axial, torsion; truss also uses shear orders) when not provided.

## Orientation: bars in space

A **Bar-3D** element may point in any direction (`supports_rotated_frame`), so bars meet at
joints and a pin-jointed space truss is an ordinary job. The bar's kernels run in its own
axes (axis = local x, torsion about it), and `framed_element` rotates their results to global
axes, as it does for the framed beams: `K = Tᵀ K_local T` (see [R6](R6_element_frames.md)).
Bars stay straight: a nonzero row of `precurvature.txt` is refused
([decision 0001](../decisions/0001-precurvature-on-frame-types-only.md)).

In a truss the joints carry no moment: hold the three rotations at every node. A bar's
torsion only stiffens the rotation about its own axis, and the bending rotations have no
stiffness at all. Point loads must sit on nodes, as on any mesh with rotated elements. The
axial force of each bar is `N_axial` in `secondary_results/gaussian/stress/`.

**Truss-3D** (axial, one transverse shear, torsion) still lies along global x.

Checks (`tests/test_bar_rotated.py`): a tripod and a two-bay triangular boom (18 bars),
member forces against the method of joints and node displacements against compatibility,
both equal to round-off.

## Strain and stress components

- **Bar:** 2 components (axial strain, torsion; stress conjugate: N_axial, T).
- **Truss:** 3 components (axial, transverse shear, torsion; stress conjugate: N_axial, V_trans, T).
- **Beam (EB / Timoshenko / Levinson):** 6 components (ε_x, κ_y, κ_z, γ_xy, γ_xz, φ_x and resultants N, Vy, Vz, T, My, Mz).

Post-processing (nodal projection, CSV export, section forces, principal stress) supports variable-length strain/stress: 2 (bar), 3 (truss), or 6 (beam). Section force and principal-stress tertiary results are only defined for 6-component beam stress; bar/truss get placeholder outputs for compatibility.

## Optional formulation features (implemented)

- B2 shape-function coefficients for consistency with beam formulation cache.
- Point loads via shape-function operator (all 6 load components).
- Distributed loads via multi-GP quadrature and `LoadInterpolationOperator`.
- Public operator names: `shape_function_operator`, `strain_displacement_operator`, `material_stiffness_operator`.

## Utilities

Bar and truss each have a `utilities` package: shape functions, B-matrix, D-matrix, load interpolation, and local frame (direction cosines; truss adds transverse). The L-matrix (local–global transformation) is no longer stored on the element; stiffness is assembled from B and D only. Reference L and K_local can be built from `build_L_matrix_*` in utilities for tests (e.g. K_e equivalence vs Lᵀ K_local L).
