# Examples

Worked examples of 1d-fem: each writes its jobs, runs them, compares the results with a
reference and draws its figures. They are grouped by what they ask of the beam, in
`examples/<group>/NN_name/`; the number is unique in the repository and does not change
when an example moves group. Each README opens with a **Repositories used** table: every
repository the example uses, its role (model, input, reference or data), the pinned version
and what the example takes from it. `tests/test_example_layout.py` checks the layout, the
numbers, and that table against the example's imports and the pins in `pyproject.toml`.

| Group | # | Example | What it shows | Reference | Needs | Run time |
|---|---|---|---|---|---|---:|
| **Beam theory** | 12 | [A thick orthotropic beam](beam_theory/12_thick_beam/README.md) | Euler-Bernoulli, Timoshenko, Levinson and Reddy elements from span-to-depth 4 to 100; axial stress through the depth | Pagano's elasticity solution; each theory's closed form | `[plot]` | 50 s |
| | 13 | [One job at every level of resolution](beam_theory/13_resolution_levels/README.md) | Beam displacement, Gauss-point and nodal section forces, wall resultants and ply stresses of one CFRP box job | unit-load integral; statics; classical laminate theory by hand | `[plot]` | 5 s |
| | 14 | [A coupled 6 × 6 stiffness table](beam_theory/14_coupled_stiffness_input/README.md) | A bend-twist coupled box given as a `section_matrix.txt` table in the `engine` and `beamdyn` frames; reciprocity | unit-load integral of the coupled beam; Maxwell-Betti | `[plot]` | 15 s |
| | 15 | [A space truss of bars](beam_theory/15_space_truss/README.md) | 36 bars in any direction meeting at pinned joints; member forces and joint displacements | method of joints; compatibility; virtual work | `[plot]` | 3 s |
| **Thin-walled composite beams** | 01 | [Composite box spar](thin_walled/01_box_spar/README.md) | Four beam theories on a CFRP box, Bredt torsion, shear lag at a restrained root, ply and interlaminar stresses | Saint-Venant beam from the same 6×6; Bredt-Batho | `[plot]` | 42 s |
| | 02 | [Three-cell blade section](thin_walled/02_three_cell_blade/README.md) | NACA 4418 three-cell section: shear centre offset, multi-cell shear flows, cap and web stresses | Saint-Venant beam; multi-cell Bredt-Batho | `[plot]`, `requirements/geometry.txt`; full lane | 80 s |
| | 03 | [Ply failure margins](thin_walled/03_ply_failure/README.md) | Maximum stress, Tsai-Wu, Hashin and Puck at every Gauss point, on thin-walled and 2D sections | thin-walled against 2D sections | `[plot]`; full lane | 101 s |
| | 04 | [Layup sensitivities](thin_walled/04_layup_sensitivity/README.md) | Exact derivatives of deflection, twist, compliance and frequencies to ply angles and thicknesses; a Newton design loop | central differences | `[plot]`; full lane | 322 s |
| **Buckling** | 05 | [Channel buckling and P-delta](buckling/05_channel_buckling/README.md) | Flexural-torsional buckling with offset shear and tension centres; P-delta | Timoshenko and Gere cubic; secant formula | `[plot]`; full lane | 75 s |
| | 06 | [GBT buckling of a lipped channel](buckling/06_gbt_buckling/README.md) | Local, distortional and global buckling from 40 mm to 3 m | finite strip (in the example) | `[plot]`; full lane | 228 s |
| | 19 | [An imperfect column](buckling/19_imperfect_column/README.md) | A bowed pin-ended column on corotational elements up to 0.95 of the Euler load; amplification and the Southwell plot | Euler; extensible elastica by shooting (in the example) | `[plot]`; full lane | 83 s |
| **Large rotation** | 07 | [Large twist with restrained warping](large_rotation/07_large_twist/README.md) | Corotational Benscoter and GBT elements on an I-beam; Wagner stiffening; what distortion adds | nonlinear Vlasov equation, the limit of GBT without distortion | `[plot]` | 85 s |
| | 08 | [Follower loads](large_rotation/08_follower_loads/README.md) | Follower against dead tip load up to P L²/EI = 6 | elastica by shooting | `[plot]`; full lane | 2 min |
| | 20 | [The 45-degree bend](large_rotation/20_curved_cantilever_45/README.md) | Bathe and Bolourchi's curved cantilever loaded out of its plane, on curved corotational elements | Cosserat rod by shooting (in the example); ten published solutions | `[plot]`; full lane | 105 s |
| | 21 | [Rolling a cantilever into a circle](large_rotation/21_roll_up_cantilever/README.md) | End moment up to a full circle on GEBT and corotational elements; mesh study | exact circular arcs | `[plot]`; full lane | 160 s |
| | 22 | [Snap-through of a toggle frame](large_rotation/22_snap_through/README.md) | Williams' toggle traced through its limit point by arc length; load control jumps over the falling branch; mesh study | extensible Kirchhoff rod by shooting (in the example) | `[plot]`; full lane | 80 s |
| **Dynamics** | 09 | [Rotating beams](dynamics/09_rotating_beam/README.md) | Rotating-frame terms and the Campbell table; what bend-twist coupling does to it | Hodges and Rutkowski; exact whirl; Ritz of the coupled rotating box | `[plot]` | 50 s |
| | 10 | [Nonlinear transient dynamics](dynamics/10_nonlinear_dynamics/README.md) | HHT on a swinging beam and a step-loaded cantilever; the undamped large-deflection step history | rigid pendulum; static elastica; discrete elastic rod | `[plot]`; full lane | 230 s |
| | 23 | [Coupled bending-torsion modes](dynamics/23_coupled_modes/README.md) | A wing with its mass centre off the shear centre: coupled frequencies and mode shapes, mesh refinement | exact coupled solution (Banerjee 1989 wing) | `[plot]` | 12 s |
| | 24 | [Harmonic response](dynamics/24_harmonic_response/README.md) | Direct sweep with Rayleigh damping and modal superposition on a cantilever; deflected shapes at resonance | exact complex-wavenumber solution; exact modal sum | `[plot]` | 9 s |
| | 25 | [Linear transient response](dynamics/25_linear_transient/README.md) | Newmark under a step load and resonant forcing; time-step refinement | exact damped modal solution | `[plot]` | 28 s |
| | 26 | [A beam in water](dynamics/26_beam_in_water/README.md) | Strip-theory added mass and pitch inertia; a column standing in water, weight less buoyancy, up to Greenhill's load | strip theory; exact column by shooting | `[plot]` | 57 s |
| **Geometry** | 16 | [Tapered composite box](geometry/16_tapered_box/README.md) | The Resal effect of a box whose depth halves along the span; layup sensitivities of tapered sections | unit-load integral of the tapered beam; Resal; central differences | `[plot]` | 50 s |
| | 17 | [Pretwisted beam](geometry/17_pretwisted_beam/README.md) | MacNeal and Harder's twisted strip: tip loads, frequencies against pretwist, untwisting under tension | twisted unit-load integral; MacNeal and Harder; Rayleigh-Ritz; Rosen | `[plot]` | 29 s |
| | 18 | [Curved beams](geometry/18_curved_beam/README.md) | Thick curved bars with and without the Winkler correction; a quarter circle loaded out of its plane | Winkler-Bach; Castigliano | `[plot]` | 23 s |
| **Design** | 27 | [Ply checks over load cases and their envelope](design/27_load_case_envelopes/README.md) | Five load cases through `section_forces.txt`: ply checks per case and station, the envelope and its layup sensitivities | each case job's own ply check; the envelope by hand; finite differences | `[plot]`; full lane | 150 s |
| | 28 | [Sizing ply thicknesses to a first-ply-failure target](design/28_strength_driven_layup/README.md) | Newton sizing of cap and web ply thicknesses on KS strength responses and their adjoint derivatives, flap and torsion | finite differences; the KS bound | `[plot]`; full lane | 130 s |
| **Blades** | 11 | [2D section stresses of a blade section](blade/11_blade_section_2d/README.md) | Ply and interlaminar stresses of an IEA 15 MW section and a sandwich panel | CalculiX `C3D20` prism | `[plot]`, `requirements/geometry.txt`, blade database | 53 s |
| | 29 | [The IEA 15 MW blade as a beam, built ply by ply](blade/29_iea15_blade_beam/README.md) | windIO file to beam through the kernel, plybook and layered sections: section properties, blade mass, first flap and edge modes, mesh study | the windIO file's published beam properties (sections and a beam on them) | `[plot]`, `requirements/geometry.txt`, plybook, blade database; full lane | 240 s |
| | 30 | [Ply failure along the IEA 15 MW blade at rated wind](blade/30_iea15_blade_ply_failure/README.md) | The blade of 29 under the rated-wind thrust and torque: Gauss-point section forces and every ply checked by four criteria along the span | statics of the applied load; classical laminated-beam theory by hand | `[plot]`, `requirements/geometry.txt`, plybook, blade database; full lane | 600 s |

Run times are one run each on 9 December 2026 (07 and 08, and 12-28, on 10 December, after SV-001). The [worked-examples part](../docs/examples/index.md) of
the documentation site has a page for each, and [V19](../docs/v/V19_worked_examples.md)
lists what each one checks.

## Running

`python examples/run_all.py` runs every example and stops with an error when one misses a check
against its reference ([V19](../docs/v/V19_worked_examples.md)); give numbers to run only those
(`python examples/run_all.py 01 07`). `EXAMPLES_LANE=fast` skips the examples marked *full lane*
in the table, and an example whose data is missing (11 without the blade database) is skipped.
One example on its own:

From the repository root, for example:

```bash
pip install -e ".[plot]"
python examples/thin_walled/01_box_spar/run.py
```

Each script writes its jobs to `jobs/` and the 1d-fem results to `results/` (neither is
tracked), then `summary.json` beside its README and the figures in `figures/`. The three blade
examples read the blade database, so theirs are git-ignored too. Example 11 also needs
`pip install -r requirements/geometry.txt` and a checkout of the blade database
(see [`_shared/`](_shared/README.md)).

## Layout

- `<group>/NN_name/`: `run.py`, its README, `summary.json` and the committed figures (none of these for `blade/`, whose
  results come from the blade database).
- [`_shared/`](_shared/README.md): code more than one example uses: the cantilever job
  writer, the blade database lookup and the IEA 15 MW stations. Nothing there runs on its own.
- A comparison that needs a second solver tool of the suite (1d-fem against shell-fem's
  shells, say) is a cross-tool study and lives in the orchestrator, not here. A comparison
  with an external code (CalculiX, Abaqus) on one case lives in `validation/`, such as the
  [2D GBT box study](../validation/gbt_2d_box/study/README.md).
