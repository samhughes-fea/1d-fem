# R24 · Thermal and moisture loads

Temperature and moisture changes of beams on 2D-meshed sections (`thermal_load.txt`,
[U6](../u/U6_thin_walled_section_input.md)).

## Problem

A composite section that cools after its cure, or takes up moisture, strains without any
load and keeps residual stresses, because its plies want to strain differently. A free beam
then stretches, bends and twists; a held one carries section forces. The beam needs the free
strains; the ply stresses need the residual stresses as well.

## Definitions and assumptions

- The change from the stress-free state is constant along an element and linear over its
  section: \(\Delta T(y, z) = \Delta T_0 + g_y y + g_z z\) about the section origin, and the
  same for the moisture content \(\Delta C\). A cure residual is
  \(\Delta T = T_{service} - T_{stress\,free}\).
- A material's free strain is \(\varepsilon_T = \alpha \Delta T + \beta \Delta C\) in its own axes.
  Stiffness does not change with temperature or moisture.
- The section provider solves the **free beam**: the state with no section forces and no
  change along the beam, with strains \(\psi_T\) of the axis (extension, curvatures, shears,
  twist rate) and warping \(g_T(y, z)\). Its stress
  \(\sigma_r = C\,(\varepsilon_{free} - \varepsilon_T)\) is the residual stress. The theory is ASM's R14.

## Derivation

**Beams with section strains** (Euler-Bernoulli, Timoshenko, Benscoter). The free beam is a
solution, and every other state differs from it by an elastic one, so

\[ F = K\,(\psi - \psi_T), \qquad
   f_e = \int B^T K \psi_T\, dx \]

with \(\psi_T\) as an initial strain of the element. The Euler-Bernoulli element has no shear
strain; its classical stiffness is that of zero shear force, for which the same \(\psi_T\) holds.

**Mode-basis beams** ([R23](R23_generalised_mode_beam.md)). The displacement is
\(U = \Phi q\), and the fields \(\Phi\) need not hold \(g_T\). Split it by projection,
\(g_T = \Phi a_T + g_\perp\), and keep \(g_\perp\) outside the amplitudes. The free beam is then the state

\[ e_T = \begin{bmatrix} q'_T \\ a_T \end{bmatrix}, \qquad
   q'_T = [\,\varepsilon, \gamma_{xy}, \gamma_{xz}, \varphi, \kappa_y, \kappa_z, 0, \dots, 0\,]_T \]

on the rates of the six plane-section motions, plus \(g_\perp\) and \(\sigma_r\), which every element
with the load carries unchanged. The virtual work of \(\sigma_r\) on a state \([q'; q]\) is
\(r^T q'\) only, with

\[ r_k = \int \Phi_k \cdot [\sigma_{xx}, \tau_{xy}, \tau_{xz}]_r \, dA , \]

because the free beam is in equilibrium over the section; \(r_k = 0\) for the plane-section
motions, since \(\sigma_r\) has no resultants. So

\[ f_e = \int G^T \left( D\,e_T - \begin{bmatrix} r \\ 0 \end{bmatrix} \right) dx,
   \qquad \sigma = \sigma(q', q) - \sigma(e_T) + \sigma_r . \]

In the interior \([q'; q] = e_T\) (plus the elastic state) for **any** basis, so the strains and
residual stresses there are the section solver's. Between equal elements \(r\) cancels. It acts at the
ends: at a free end it is the load that makes \(\sigma_r\) die out, and a held field at a clamp
restrains \(a_T\). Both end layers are as good as the basis.

`ModeBasis.loads` (contract 3.7) is the load \(f_T = \int S^T C \varepsilon_T\,dA\) of the same
field without this split. With it, a basis that does not hold \(g_T\) gets the interior wrong
too: on the box of the verification the largest stress error at mid-span was half the largest
residual and load stress.

**Second order.** The geometric stiffness uses the elastic state, \(\psi - \psi_T\) or
\([q'; q] - e_T\). The part of \(\sigma_r\) that has no section force (a Wagner term of the residual
stresses) is left out.

**Large rotations.** The load turns with the element, so the corotational elements hold it in
their internal force, \(f_{int} = K p - f_e + \dots\) in the element's frame, and leave it out of the
external loads.

## Algorithm

1. Read the expansion coefficients and the elements' loads; give the materials of the 2D
   meshes their coefficients.
2. Solve each section's free beam once per distinct load.
3. Each loaded element takes \(\psi_T\), or \(e_T\) and \(r\), into its initial strain.
4. After the solution, recover the stresses of the elastic state and add \(\sigma_r\).

## Implementation

- `pre_processing/parsing/thermal_load_parser.py`: the file.
- `pre_processing/thermal_loads.py`: `ThermalLoad` (the provider's response, its residual
  stresses and \(\int N^T [\sigma_{xx}, \tau_{xy}, \tau_{xz}]_r dA\)), and the checks.
- `Element1DBase._set_thermal_strain`, `supports_thermal_load`;
  `LinearGeneralisedModeBeamElement3D._free_amplitudes`; `CorotationalMixin.element_force_vector`.
- `post_processing/solid/element_recovery.py`: elastic state, then the residual stresses.
  `section_stresses.csv`, `interface_stresses.csv` and `ply_failure.csv` hold their sum.
- The Gauss-point strains in `secondary_results` are total; stresses, section forces and
  strain energy are those of the elastic state (the energy leaves out the residual stresses').

## Limits

- 2D sections only (`section_mesh_2d.txt` or `[Section_Mesh_2D]`). Thin-walled sections, table
  sections and `section.txt` rows are refused by name.
- Euler-Bernoulli, Timoshenko, Benscoter and mode-basis elements and their corotational versions.
  GBT and third-order elements are refused, and so are elements with a taper or with
  curvature or pretwist (`precurvature.txt`).
- Static and linear buckling jobs. In a buckling job the load factor scales the whole prebuckling
  state, temperature included. Corotational elements need a nonlinear static job, in
  which the thermal load acts in full from the first increment.
- Layup sensitivities under a thermal load are refused.
- The exposures of `ply_failure.csv` are those of the summed stress. They no longer scale
  with the mechanical load alone.

## Verification

`tests/test_thermal_load.py`:

| Check | Reference | Result |
| --- | --- | --- |
| Free isotropic box under \(\Delta T\) and both gradients | closed form: extension, constant curvature, no stress | 1e-5 in the tip displacements for every element type |
| Box held at both ends | \(\sigma = -E \alpha \Delta T\), \(N = -EA \alpha \Delta T\) | 0.2 % in the stress, 1e-6 in \(N\) and the energy |
| Free laminated box that bends both ways and twists | the section solver's \(\psi_T\) and residual stresses | 1e-6 in the tip displacements, 2e-5 in the stresses (elements with section strains) |
| The same on `beam` and `solid_gbt` bases | the same | 1.5 % at mid-span on `solid_gbt`, whose slowest end layer reaches it; 0.5 % on `beam` |
| Column held at both ends and heated | \(EA \alpha \Delta T = 4 \pi^2 EI / L^2\), less the shear flexibility | 3e-5 for Euler-Bernoulli; 1.3 % (Timoshenko) and 2.9 % (mode basis) on 16 linear elements, 0.3 % and 0.9 % on 32 |
| Large temperature gradient on corotational elements | a circular arc of half a radian, no section forces | 0.5 % |
| Corotational tangent under the load | central differences of the internal force | 1e-7 |

On the laminated box the `solid_gbt` (2 modes) and `spectral` (4 modes) bases, which share few
fields, give the same end layers to about 20 %: the stress differs from the interior's by 2 to 4 MPa in
the end elements, against a largest residual stress of 17 MPa.

## References

- ASM R14, *Thermal, moisture and residual loads on sections*.
- [R23](R23_generalised_mode_beam.md) (mode-basis element), [R10](R10_corotational.md)
  (corotational elements), [R18](R18_solid_sections.md) (stress recovery).
