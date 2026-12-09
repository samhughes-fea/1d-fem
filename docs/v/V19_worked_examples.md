# V19 · The worked examples

Every [worked example](../examples/index.md) checks 1d-fem against a reference: a closed
form, an independent numerical solution written in the example, or an external solver's
result committed beside it. This page lists those checks, one row each, with the numbers
the example's README and `summary.json` hold. The tolerance an example asserts is in its
script.

| # | Example | Check | 1d-fem | Reference | Reference from |
|---|---|---|---|---|---|
| 01 | [Composite box spar](/examples/thin_walled/01_box_spar/README.md) | Tip deflection, Timoshenko, 24 elements | 95.08 mm | 95.12 mm | Saint-Venant beam, unit-load integral of the provider's 6×6 flexibility |
| 01 | | Torque shear flow in the walls | 13 883 N/m | 13 889 N/m | Bredt-Batho, `q = T / 2A` |
| 02 | [Three-cell blade section](/examples/thin_walled/02_three_cell_blade/README.md) | Tip twist, Timoshenko | 12.164 mrad | 12.164 mrad | Saint-Venant beam from the 6×6 |
| 02 | | Torque shear flows in all 40 walls | within 0.13 % | | multi-cell Bredt-Batho |
| 03 | [Ply failure margins](/examples/thin_walled/03_ply_failure/README.md) | First-ply-failure factor, Tsai-Wu, thin-walled | 4.75 | 4.26 | the same beam on 2D sections (stale: [EX-001](../d/D10_bug_log.md#ex-001)) |
| 04 | [Layup sensitivities](/examples/thin_walled/04_layup_sensitivity/README.md) | 63 derivatives of tip deflection, twist, compliance and four frequencies | within 1.0 × 10⁻⁵ | | central differences of re-solved jobs |
| 05 | [Channel buckling and P-delta](/examples/buckling/05_channel_buckling/README.md) | Flexural-torsional buckling load | 147 585 N | 147 682 N | Timoshenko and Gere cubic |
| 05 | | Mid-span deflection up to 0.8 `P_v` | within 0.4 % | | secant formula |
| 06 | [GBT buckling of a lipped channel](/examples/buckling/06_gbt_buckling/README.md) | Buckling stress over twelve lengths, 40 mm to 3 m | 0.999 to 1.013 × reference | | finite strip model in the example |
| 07 | [Large twist with restrained warping](/examples/large_rotation/07_large_twist/README.md) | Tip twist at 6 kN·m | 0.6327 rad | 0.6313 rad | nonlinear Vlasov equation by collocation |
| 08 | [Follower loads](/examples/large_rotation/08_follower_loads/README.md) | Tip error / L at P L²/EI = 6, follower and dead load | 1.0 × 10⁻³, 2.4 × 10⁻⁴ | | planar elastica by shooting |
| 09 | [Rotating beams](/examples/dynamics/09_rotating_beam/README.md) | Flap frequency, Ω̄ = 0 to 12 | within 0.014 % | | Hodges and Rutkowski (1981) |
| 09 | | Whirl of a spinning shaft | within 0.03 % of ω₁ | | ω₁ ∓ Ω, exact |
| 10 | [Nonlinear transient dynamics](/examples/dynamics/10_nonlinear_dynamics/README.md) | Swinging beam: largest tip-angle error | 2.2 mrad | | rigid compound pendulum |
| 10 | | Step load: final tip deflection / L | 0.30139 | 0.30172 | static elastica (Bisshopp and Drucker 1945) |
| 11 | [2D section stresses of a blade section](/examples/blade/11_blade_section_2d/README.md) | Largest interlaminar shear, pressure-side cap by the rear web | 2.75 MPa | 3.00 MPa | CalculiX `C3D20` prism of the same mesh, committed in `validation/iea15mw_sections/reference` |

A run on `main` on 9 December 2026 ([#168](https://github.com/samhughes-fea/1d-fem/issues/168))
reproduces these rows except 03, whose factors are now 4 to 13 % higher, and 11, whose
largest interlaminar shear in the 2D section is 2.74 MPa (README 2.75) and whose cap stress
difference is −4.0 % (README −5.2 %). Examples 09 and 10 have drifted by about 2 × 10⁻⁵ in
quantities these rows do not list.

Example 03 checks the thin-walled model against the 2D section model of the same beam,
both from the section provider; it has no independent reference yet.
