# V19 · The worked examples

Every [worked example](../examples/index.md) checks 1d-fem against a reference: a closed
form, an independent numerical solution written in the example, or an external solver's
result committed beside it. Each example records its checks in its `summary.json`
(`examples/_shared/checks.py`) and, when run as a script, fails when one is out of
tolerance; `examples/run_all.py` runs them all in CI. The table below is written from those
saved results by `scripts/v19_checks.py`, never by hand, and `tests/test_v19_checks.py`
fails when it is out of date. A tolerance in per cent is on `1d-fem / reference − 1`; one
with `≤` bounds a value that is already an error.

<!-- checks:start -->
| # | Example | Check | 1d-fem | Reference | Tolerance | Result | Reference from |
|---|---|---|---|---|---|---|---|
| 01 | [Composite box spar](/examples/thin_walled/01_box_spar/README.md) | Tip deflection, Timoshenko | 95.09 mm | 95.13 mm | ± 0.1 % | pass | Saint-Venant beam: unit-load integral of the section's 6×6 flexibility |
| | | Tip twist, Timoshenko | 5.071 mrad | 5.071 mrad | ± 0.1 % | pass | Saint-Venant beam: unit-load integral of the section's 6×6 flexibility |
| | | Torque shear flow in the caps | 13.88 kN/m | 13.89 kN/m | ± 0.2 % | pass | Bredt-Batho, q = T / 2A |
| 02 | [Three-cell blade section](/examples/thin_walled/02_three_cell_blade/README.md) | Tip deflection, Timoshenko | 729.7 mm | 730.1 mm | ± 0.1 % | pass | Saint-Venant beam: unit-load integral of the section's 6×6 flexibility |
| | | Tip twist, Timoshenko | 12.16 mrad | 12.16 mrad | ± 0.1 % | pass | Saint-Venant beam: unit-load integral of the section's 6×6 flexibility |
| | | Torque shear flows, largest difference over the 40 walls | 0.132 % |  | ≤ 0.2 % | pass | multi-cell Bredt-Batho |
| 03 | [Ply failure margins at the Gauss points](/examples/thin_walled/03_ply_failure/README.md) | Maximum stress exposure, rear web at the root, thin-walled | 0.1404 | 0.1421 | ± 2 % | pass | hand calculation: thin-walled shear flows and classical laminate theory |
| | | Tsai-Wu exposure, rear web at the root, thin-walled | 0.1863 | 0.188 | ± 2 % | pass | hand calculation: thin-walled shear flows and classical laminate theory |
| | | Hashin exposure, rear web at the root, thin-walled | 0.1621 | 0.1638 | ± 2 % | pass | hand calculation: thin-walled shear flows and classical laminate theory |
| 04 | [Sensitivities of a box spar to its layup](/examples/thin_walled/04_layup_sensitivity/README.md) | Largest relative difference over 63 derivatives | 8.5 × 10⁻⁶ |  | ≤ 0.0001 | pass | central differences of re-solved jobs |
| | | Twist per flap deflection reached by the design loop | -0.18 | -0.18 | ± 0.01 % | pass | the design target, deg / 100 mm |
| 05 | [Channel column, flexural-torsional buckling and P-delta](/examples/buckling/05_channel_buckling/README.md) | Flexural-torsional buckling load | 147.6 kN | 147.7 kN | ± 0.2 % | pass | Timoshenko and Gere cubic |
| | | Mid-span deflection up to 0.8 P_v, largest difference | 0.415 % |  | ≤ 1 % | pass | secant formula |
| 06 | [Local, distortional and global buckling of a lipped channel](/examples/buckling/06_gbt_buckling/README.md) | Buckling stress over 12 lengths, 40 mm to 3 m, largest difference | 1.31 % |  | ≤ 2 % | pass | finite strip model in the example (plate theory, no GBT hypotheses) |
| 07 | [I-beam large twist with restrained warping](/examples/large_rotation/07_large_twist/README.md) | Tip twist at 6 kN·m, corotational Benscoter | 0.6327 rad | 0.6313 rad | ± 0.5 % | pass | nonlinear Vlasov equation, solved by collocation |
| 08 | [Follower loads](/examples/large_rotation/08_follower_loads/README.md) | Tip position error / L at P L²/EI = 6, follower load | 0.001 |  | ≤ 0.002 | pass | planar elastica, by shooting with continuation in the load |
| | | Tip position error / L at P L²/EI = 6, dead load | 0.00024 |  | ≤ 0.0005 | pass | planar elastica, by shooting with continuation in the load |
| 09 | [Rotating beams](/examples/dynamics/09_rotating_beam/README.md) | Flap frequency, Ω̄ = 0 to 12, largest difference | 0.0045 % |  | ≤ 0.02 % | pass | Hodges and Rutkowski (1981) |
| | | Lag frequency, largest difference | 0.026 % |  | ≤ 0.03 % | pass | ω_lag² = ω_flap² − Ω², exact |
| | | Whirl of a spinning shaft, largest difference / ω₁ | 0.006 % |  | ≤ 0.05 % | pass | ω₁ ∓ Ω, exact |
| 10 | [Nonlinear transient dynamics](/examples/dynamics/10_nonlinear_dynamics/README.md) | Swinging beam: largest tip-angle error | 2.2 mrad |  | ≤ 5 mrad | pass | rigid compound pendulum, ODE solution |
| | | Step load: final tip deflection / L | -0.3014 | -0.3017 | ± 0.3 % | pass | static elastica (Bisshopp and Drucker 1945) |
| | | Step load: final tip shortening / L | -0.05631 | -0.05643 | ± 0.5 % | pass | static elastica (Bisshopp and Drucker 1945) |
| 11 | [2D section stresses of an IEA 15 MW blade section](/examples/blade/11_blade_section_2d/README.md) | Largest interlaminar shear, pressure-side cap by the rear web | 2.75 MPa | 3 MPa | ± 12 % | pass | CalculiX C3D20 prism of the same mesh (committed reference) |
| | | Interlaminar shear τxn, RMS difference over the interfaces / largest value | 0.81 % |  | ≤ 2 % | pass | the same prism |
| 23 | [Coupled bending-torsion modes of a wing](/examples/dynamics/23_coupled_modes/README.md) | Coupled frequency 1 | 49.615 rad/s | 49.615 rad/s | ± 0.1 % | pass | exact coupled bending-torsion solution (Banerjee 1989 data) |
| | | Coupled frequency 2 | 97.1 rad/s | 97.098 rad/s | ± 0.1 % | pass | exact coupled bending-torsion solution (Banerjee 1989 data) |
| | | Coupled frequency 3 | 249.01 rad/s | 248.97 rad/s | ± 0.1 % | pass | exact coupled bending-torsion solution (Banerjee 1989 data) |
| | | Coupled frequency 4 | 355.77 rad/s | 355.69 rad/s | ± 0.1 % | pass | exact coupled bending-torsion solution (Banerjee 1989 data) |
| | | Coupled frequency 5 | 451.88 rad/s | 451.7 rad/s | ± 0.1 % | pass | exact coupled bending-torsion solution (Banerjee 1989 data) |
| | | Coupled frequency 6 | 611.13 rad/s | 610.65 rad/s | ± 0.1 % | pass | exact coupled bending-torsion solution (Banerjee 1989 data) |
| | | Modes 1-3, smallest MAC with the exact mode shape | 4.2 × 10⁻⁹ |  | ≤ 0.0001 | pass | exact coupled bending-torsion solution |
| 24 | [Harmonic response of a damped cantilever](/examples/dynamics/24_harmonic_response/README.md) | Direct sweep, largest tip amplitude difference | 0.0121 % |  | ≤ 0.1 % | pass | exact Rayleigh-damped Euler-Bernoulli cantilever |
| | | Direct sweep, largest phase difference | 0.00023 rad |  | ≤ 0.001 rad | pass | exact Rayleigh-damped Euler-Bernoulli cantilever |
| | | Deflected shape near mode 1, largest difference / peak | 0.000514 % |  | ≤ 0.1 % | pass | exact Rayleigh-damped Euler-Bernoulli cantilever |
| | | Deflected shape near mode 3, largest difference / peak | 0.0227 % |  | ≤ 0.1 % | pass | exact Rayleigh-damped Euler-Bernoulli cantilever |
| | | Modal superposition, 8 modes, L2 difference | 0.0064 % |  | ≤ 0.05 % | pass | sum over 300 exact modes |
| 25 | [Linear transient response of a damped cantilever](/examples/dynamics/25_linear_transient/README.md) | Step load, Δt = 1 ms, largest difference / peak | 0.00825 % |  | ≤ 0.02 % | pass | exact damped modal solution, 300 modes |
| | | Resonant forcing, Δt = 0.5 ms, largest difference / peak | 0.06 % |  | ≤ 0.1 % | pass | exact damped modal solution, 300 modes |
| | | Newmark order of accuracy, step load (Δt 1 to 0.5 ms) | 1.94 | 2 | ± 5 % | pass | average acceleration is second order |
| | | Newmark order of accuracy, resonant forcing (Δt 1 to 0.5 ms) | 1.94 | 2 | ± 5 % | pass | average acceleration is second order |
| 26 | [A beam in water](/examples/dynamics/26_beam_in_water/README.md) | Flap frequency in water / in air, modes 1-4, largest difference | 0.0003 % |  | ≤ 0.001 % | pass | √(m / (m + mₐ)), strip theory |
| | | Twist frequency in water / in air | 0.794968 | 0.794968 | ± 0.001 % | pass | √(I_p / (I_p + Iₐ)), strip theory |
| | | Standing column, (f₁ / f₁ unloaded)², largest difference (at 97% of Greenhill) | 0.0251 % |  | ≤ 0.05 % | pass | exact column by shooting |
| | | Greenhill's load used by the reference, q L³ / EI | 7.8373 | 7.8373 | ± 0.01 % | pass | Greenhill (1881), 7.837 |
<!-- checks:end -->

Example 11 reads the blade database, so CI skips it; it was last run against
the blade database on 9 December ([#168](https://github.com/samhughes-fea/1d-fem/issues/168)):
its largest interlaminar shear in the 2D section is 2.74 MPa (README 2.75) and its cap stress
difference −4.0 % (README −5.2 %).

