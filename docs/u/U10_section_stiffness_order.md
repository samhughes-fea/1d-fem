# U10 · Section stiffness order and BeamDyn

1d-fem works in its own beam axes throughout, and so does its section provider
(`onedfem.sections`, anisotropic-section-model by default):

- beam axis **x**, section axes **(y, z)**;
- generalised strains `[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]`;
- section forces `[N, M_y, M_z, V_y, V_z, T]`.

The provider hands out its sections in the geometry kernel's blade frame **B** (section
contract 3.0, `SectionAnalysis.frame == "B"`; BeamDyn's frame, below): beam axis **Z**,
strains `[gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]` and forces
`[F_X, F_Y, N, M_X, M_Y, M_Z]`. 1d-fem's beam axes are B reflected, `(x, y, z) = (Z, Y, X)`,
so moments and rotations change sign and every map is a signed permutation
(`onedfem.sections.B_FROM_BEAM`, the same as the provider's `axes.from_engine`):

```python
from onedfem.sections import B_FROM_BEAM

# [gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z] = [gamma_xz, gamma_xy, eps, -kappa_z, -kappa_y, -phi]
K_B = B_FROM_BEAM @ K_onedfem @ B_FROM_BEAM.T
K_onedfem = B_FROM_BEAM.T @ K_B @ B_FROM_BEAM
```

A mass matrix is on `[u_X, u_Y, u_Z, theta_X, theta_Y, theta_Z] = [u_z, u_y, u_x, -theta_z,
-theta_y, -theta_x]`, section points are `(X, Y) = (z, y)`, and the mass keys `X_m`, `Y_m`,
`I_XX`, `I_YY`, `I_XY` are 1d-fem's `z_m`, `y_m`, `I_zz`, `I_yy`, `I_yz`.

1d-fem converts a section once, where it reads it (`onedfem.sections.from_provider`, exact,
and `to_provider` back). 1d-fem's beam `B` matrices have `kappa_y = -theta_y'`, so an
element also re-signs its section once, when it takes it
(`onedfem.sections.to_element_section`, `ELEMENT_SIGN = diag(1, -1, 1, 1, 1, 1)`):
`K_element = ELEMENT_SIGN @ K @ ELEMENT_SIGN`, and the copy has `frame == "element"`
(`to_engine_section` undoes the signs). Tapers and GBT alignment work on the provider's
sections in B before any element sees them; pretwist goes through `element_pretwist`,
which goes back to B around the provider's `with_pretwist` (whose rate is about +Z: 1d-fem's
rate about x with its sign changed). The provider's section solvers
(`ThinWalledSectionAnalysis`, `SolidSectionAnalysis`, `CrossSectionModes`) are outside the
contract and stay in 1d-fem's beam axes. `SectionStrength` takes B forces;
`section_force_checks` and the strength responses convert to it.

Two other frames appear where 1d-fem meets other tools. anisotropic-section-model's `axes`
module holds every conversion; the summary:

**The swapped order** (anisotropic-section-model's public frame before 0.11, and the
`swapped` frame of `section_matrix.txt` and `section_forces.txt`, formerly `public`, which is
deprecated): beam axis **z**, section axes **(x, y)** with x to the
trailing edge and y to the suction side, and BeamDyn's order `[Fx, Fy, N, Mx, My, Mz]`
against `[gamma_x, gamma_y, eps, kappa_x, kappa_y, kappa_z]`. It is a cyclic relabelling,
1d-fem (x, y, z) = swapped (z, x, y): both are right-handed, no signs change, and a 6 x 6
stiffness converts by reordering:

```python
import numpy as np

p = [3, 4, 0, 1, 2, 5]          # swapped position -> 1d-fem index (axes.FROM_ENGINE)
K_swapped = K_onedfem[np.ix_(p, p)]

q = np.argsort(p)               # [2, 3, 4, 0, 1, 5], the way back (axes.TO_ENGINE)
K_onedfem = K_swapped[np.ix_(q, q)]
```

A 6 x 6 mass matrix is on the displacements and rotations, whose relabelling is
`[2, 0, 1, 5, 3, 4]` (1d-fem's `[u_x, u_y, u_z, theta_x, theta_y, theta_z]` from the swapped
`[u_z, u_x, u_y, theta_z, theta_x, theta_y]`).

**BeamDyn's blade frame** (a BeamDyn blade file, windIO): X towards the suction side and Y
towards the trailing edge, Z root to tip. It is the geometry kernel's blade frame B, and from
0.11 anisotropic-section-model's public frame (its top-level `ThinWalledSection`,
`SolidSection`, `TimoshenkoBeam` report in B; `axes.from_engine` and `axes.to_engine` convert
to and from 1d-fem's axes). It is the mirror image of the swapped order, not a rotation of it:
going there swaps x and y and flips the sign of the moments and rotations
(`axes.from_swapped`, `axes.SWAPPED_TO_B`). `axes.to_beamdyn_frame` only takes the twist off.

BeamDyn takes the stiffness about its reference axis: move the 1d-fem stiffness there first
(`anisotropic_section_model.axes.stiffness_about(K, reference)`) and then convert.

Sections given as tables in any of the three frames can go straight into a job:
`section_matrix.txt` names the frame of each section, 1d-fem converts `engine` and `swapped`
tables to B and the provider builds the section (`SectionAnalysis.from_matrices`; [format](U6_thin_walled_section_input.md#section_matrixtxt-optional)).
