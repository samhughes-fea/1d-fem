# R9 · Large-rotation beam kinematics vs Total Lagrangian (TL)

This project keeps **resultant beam strains** in **Voigt form on the line** (see `docs/d/D3_formulation_docstrings.md`). Full rank-2 Green–Lagrange storage at every Gauss point as in solid elements is **not** the default beam architecture.

## Total Lagrangian (`NonlinearTimoshenkoBeamElement3D`, `NonlinearEulerBernoulliBeamElement3D`)

- Geometry and strain are referred to the **fixed mesh** (reference chord).
- Rotations appear through **Green–Lagrange** strain and stress resultants built from that fixed reference.
- The section's rotation is **linear** in the nodal rotations, so these are moderate-rotation elements. Under a tip force, a clamped Timoshenko beam (side/length 0.1) is 0.3 % too stiff at a tip rotation of 0.05 rad, 5 % at 0.25 rad and 12 % at 0.46 rad, whatever the mesh. Use the corotational elements for larger rotations.

## Updated Lagrangian (`UpdatedLagrangianTimoshenkoBeamElement3D` and its Euler–Bernoulli, Reddy and Levinson twins)

- The reference is the chord at the last converged load step. The element keeps the nodal forces that
  state carries and turns them with the chord; a step adds the linear forces of its own displacements.
- Rotations are linear within a step, so the error is of the step's rotation squared: a cantilever
  under a tip force that turns it by 0.46 rad is 10 % off in one step, 2.6 % in 4 and 0.6 % in 16.
  Give large rotations several load steps, or use the corotational elements.

## Co-rotational (`CorotationalBeamElement3D`)

- A **moving** orthonormal basis follows the **current chord** between nodes.
- A **small-strain** linear Timoshenko or Euler–Bernoulli stiffness is formed in that basis and rotated to global DOFs.
- Distinct from TL: no TL Green–Lagrange assembly in global axes; objective split between rigid rotation of the chord and small strain in the corotated frame.

## Unshearable GEBT (`GEBTUnshearableBeamElement3D`)

- Kirchhoff (no independent shear): Battini chord map ``p(U)`` with the linear Euler–Bernoulli ``K_e``.
- Along global +X only: it refuses a tilted beam and names `CorotationalEulerBernoulliBeamElement3D`, which has the same theory.
- Not a Total Lagrangian Euler–Bernoulli alias; large rotation is carried by the live chord, not Green–Lagrange on the fixed mesh.

## Geometrically exact shear-deformable registration (`GeometricallyExactShearDeformableBeam3D`)

- **Currently** uses the **same TL Timoshenko weak form and tangent** as `NonlinearTimoshenkoBeamElement3D` for a working nonlinear path.
- **Future:** director-based classical GEBT weak form with consistent tangent; until then, compare against TL for regression in the small-strain limit.

## Known faults

The [bug log](../d/D10_bug_log.md) has three open faults of these elements. `CorotationalBeamElement3D` fails at
more than small rotations (EL-009), and it is [deprecated](../u/U8_deprecated_element_types.md). `NonlinearEulerBernoulliBeamElement3D`
is too soft (6 % at 0.24 rad), and its Newton stops near 0.4 rad (EL-015, checked against the elastica in V24).
With an integration order above 2 it is far too stiff on slender beams (EL-016): give it orders of 2. The section-based
corotational elements, such as `CorotationalTimoshenkoBeamElement3D`, have neither and are the ones
to use for large rotations. They need enough elements on a slender beam
([below](#mesh-for-slender-beams), EL-013). Two open faults of the section model reach them too: the terms of
large twist, pretwist and curvature on `section.txt` sections that are not rectangles (SC-006), and the
extension-twist coupling and torsion stiffness of a pretwist (SC-007).

## Mesh for slender beams

The section-based corotational elements lock when a slender element bends too much within itself
(EL-013). The measure is

$$ q = \frac{\Delta\theta \, h}{r}, \qquad r = \sqrt{EI / EA} $$

with $\Delta\theta$ the change of bending rotation from one end of the element to the other, $h$ its
length and $r$ the radius of gyration in the plane of bending. **Keep $q$ below 0.5.** It falls with the
square of the number of elements. Jobs of these elements log a warning after the solve when a converged
state passes 0.5; no result changes.

The limit comes from a straight cantilever rolled by a tip moment to 1 rad, against the exact circle
(equations). $L$ is its length. The Euler-Bernoulli and Timoshenko elements agree to the digits shown.

| L / r | Elements | q | Tip rotation / exact |
|---:|---:|---:|---:|
| 30 | 16 | 0.12 | 1.0000 |
| 100 | 16 | 0.39 | 0.9996 |
| 30 | 8 | 0.47 | 0.9994 |
| 300 | 16 | 1.2 | 0.996 |
| 100 | 8 | 1.6 | 0.993 |
| 30 | 4 | 1.9 | 0.991 |
| 300 | 8 | 4.7 | 0.95 |
| 100 | 4 | 6.3 | 0.92 |
| 300 | 4 | 19 | 0.69 |

These are for a rectangular section. $q$ is that of the exact answer; a job reports its own, which is lower
where it locks. A section given by `section.txt` that is not a rectangle has a second fault
(SC-006) and can be off either way: with $I = A^2 / 9$ at 30 radii of gyration and 4 elements 0.984, with
$I = A^2 / 900$ at 300 and 8 elements 1.10. Past the limit, always repeat the job on a finer mesh.

These worked examples pass 0.5 on their main mesh. Each is within its tolerance of an independent
reference: 08 (0.69, follower load), 10 (1.4, the step-loaded cantilever), 20 (0.69) and 21 (0.85, 16 elements).
The coarse meshes of the mesh studies in 20, 21 and 22 pass it by much more. The validation cases stay
below it: 0.13 or less in `validation/abaqus/shell_validation` and about 0.4 in
`validation/nonlinear_solid_box`.

## Practical comparison

| Aspect | TL nonlinear beams | Co-rotational |
|--------|---------------------|---------------|
| Reference | Fixed undeformed geometry | Current chord each iteration |
| Strain measure | Green–Lagrange on reference line | Infinitesimal in corotated frame |
| Typical use | Same TL pipeline as documented | Large rigid rotation of element with small incremental strain in local frame |

Verification tests live under `tests/test_large_rotation_beam_kinematics.py`.

## Co-rotational tangent: `finite_difference` vs `elastic_material`

[`CorotationalBeamElement3D`](../../src/onedfem/pre_processing/element_library/nonlinear/large_rotations/corotational/corotational_3D.py) exposes `tangent_stiffness_mode` (constructor / optional job setting `simulation_settings["nonlinear"]["corotational_tangent_mode"]`).

| Mode | Mechanism | When to use |
|------|-----------|-------------|
| **`finite_difference`** (default) | Central differences on `internal_force_vector` — **consistent** with the force path; includes implicit dependence of the corotated frame on `U_e` via those probes. | **Default for production.** Use when chord rotations are large, Newton stalls or diverges, or when validating against reference solutions / other codes. Full spin stiffness is captured indirectly through the force sampling. |
| **`elastic_material`** | Analytic **`Tᵀ K_local(L) K`** only (symmetrized); **no** explicit corotational **spin** stiffness. Cheaper (no 12 extra force calls per tangent). | Use when speed matters **and** incremental chord motion / strain in the corotated frame stay moderate; validate convergence on representative jobs before relying on it globally. |

If Newton iterations explode or residual stagnates after switching to `elastic_material`, revert to **`finite_difference`** for that case.

Job-level smoke (minimal `static_nonlinear`, both tangent modes, `newton_converged` in `primary_summary.csv`): [`tests/test_corotational_nonlinear_job_tangent_modes.py`](../../tests/test_corotational_nonlinear_job_tangent_modes.py).

See also [`docs/d/D2_api_standards.md`](../d/D2_api_standards.md) (simulation runners).
