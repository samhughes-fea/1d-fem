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
| 02 | [Three-cell blade section](/examples/thin_walled/02_three_cell_blade/README.md) | Tip deflection, Timoshenko | 729.6 mm | 730 mm | ± 0.1 % | pass | Saint-Venant beam: unit-load integral of the section's 6×6 flexibility |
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
| | | Tip twist at 6 kN·m, corotational GBT without distortional modes | 0.6327 rad | 0.6313 rad | ± 0.5 % | pass | nonlinear Vlasov equation, solved by collocation |
| | | Corotational GBT without distortion against corotational Benscoter, all torques, largest relative difference | 2.1 × 10⁻¹¹ % |  | ≤ 0.0001 % | pass | the same kinematics: warping alone |
| 08 | [Follower loads](/examples/large_rotation/08_follower_loads/README.md) | Tip position error / L at P L²/EI = 6, follower load | 0.001 |  | ≤ 0.002 | pass | planar elastica, by shooting with continuation in the load |
| | | Tip position error / L at P L²/EI = 6, dead load | 0.00024 |  | ≤ 0.0005 | pass | planar elastica, by shooting with continuation in the load |
| 09 | [Rotating beams](/examples/dynamics/09_rotating_beam/README.md) | Flap frequency, Ω̄ = 0 to 12, largest difference | 0.0045 % |  | ≤ 0.02 % | pass | Hodges and Rutkowski (1981) |
| | | Lag frequency, largest difference | 0.026 % |  | ≤ 0.03 % | pass | ω_lag² = ω_flap² − Ω², exact |
| | | Whirl of a spinning shaft, largest difference / ω₁ | 0.006 % |  | ≤ 0.05 % | pass | ω₁ ∓ Ω, exact |
| | | Coupled box, modes 1 to 4, Ω / ω_ref = 0 to 3, largest difference | 0.06 % |  | ≤ 0.1 % | pass | Ritz, Legendre series on six fields, with the section's 6 × 6 stiffness, mass and Wagner term |
| | | Coupled box, all ten modes (to the first twist mode), largest difference | 0.56 % |  | ≤ 1 % | pass | Ritz, Legendre series on six fields, with the section's 6 × 6 stiffness, mass and Wagner term |
| | | Ritz reference converged: 20 against 16 terms per field, largest change | 6.7 × 10⁻⁷ % |  | ≤ 0.0001 % | pass | the reference itself |
| 10 | [Nonlinear transient dynamics](/examples/dynamics/10_nonlinear_dynamics/README.md) | Swinging beam: largest tip-angle error | 2.2 mrad |  | ≤ 5 mrad | pass | rigid compound pendulum, ODE solution |
| | | Step load: final tip deflection / L | -0.3014 | -0.3017 | ± 0.3 % | pass | static elastica (Bisshopp and Drucker 1945) |
| | | Step load: final tip shortening / L | -0.05631 | -0.05643 | ± 0.5 % | pass | static elastica (Bisshopp and Drucker 1945) |
| | | Undamped step: tip deflection over 2.6 periods, largest difference / peak | 1 % |  | ≤ 1.5 % | pass | discrete elastic rod, 80 and 160 links, Richardson |
| | | Undamped step: tip shortening over 2.6 periods, largest difference / peak | 0.67 % |  | ≤ 1.5 % | pass | discrete elastic rod, 80 and 160 links, Richardson |
| | | Undamped step: first peak tip deflection / L | -0.5448 | -0.545 | ± 0.5 % | pass | discrete elastic rod, 80 and 160 links, Richardson |
| | | Discrete rod converged: Richardson correction / peak | 0.058 % |  | ≤ 0.1 % | pass | the reference itself |
| 11 | [2D section stresses of an IEA 15 MW blade section](/examples/blade/11_blade_section_2d/README.md) | Largest interlaminar shear, pressure-side cap by the rear web | 2.75 MPa | 3 MPa | ± 12 % | pass | CalculiX C3D20 prism of the same mesh (committed reference) |
| | | Interlaminar shear τxn, RMS difference over the interfaces / largest value | 0.81 % |  | ≤ 2 % | pass | the same prism |
| 12 | [A thick orthotropic beam against elasticity](/examples/beam_theory/12_thick_beam/README.md) | Euler-Bernoulli, 64 elements, against its own theory, worst over S | 2.75 × 10⁻⁹ % |  | ≤ 0.05 % | pass | Euler-Bernoulli |
| | | Timoshenko, κ = 5/6, 64 elements, against its own theory, worst over S | 0.04 % |  | ≤ 0.05 % | pass | Timoshenko |
| | | Levinson, 64 elements, against its own theory, worst over S | 0.02 % |  | ≤ 0.05 % | pass | Timoshenko (Levinson's beam, simply supported) |
| | | Reddy, 64 elements, against its own theory, worst over S | 0.02 % |  | ≤ 0.05 % | pass | Reddy, Navier solution (this example) |
| | | Reddy against Pagano, worst over S = 4 to 100 | 0.399 % |  | ≤ 0.5 % | pass | Pagano (1969), exact plane-stress elasticity |
| | | Timoshenko, Levinson and Reddy against Pagano, S ≥ 20 | 0.0432 % |  | ≤ 0.1 % | pass | Pagano (1969), exact plane-stress elasticity |
| 13 | [One job at every level of resolution](/examples/beam_theory/13_resolution_levels/README.md) | 1 beam: tip deflection | 14.878 mm | 14.891 mm | ± 0.2 % | pass | unit-load integral of the section flexibility |
| | | 2 Gauss points: M_y against P (L − x) at the element middles, / P L | 0 |  | ≤ 1 × 10⁻⁹ | pass | statics |
| | | 2 Gauss points: V_z against P, worst | 0 |  | ≤ 1 × 10⁻⁹ | pass | statics |
| | | 4 walls: N_xx around the section, worst / largest | 4.1 × 10⁻¹⁶ |  | ≤ 1 × 10⁻⁹ | pass | hoop-free wall stiffness by hand |
| | | 5 plies: σ₁₁ through the bottom cap, worst / largest | 5.99 × 10⁻¹⁶ |  | ≤ 1 × 10⁻⁹ | pass | classical laminate theory by hand |
| 14 | [A coupled section given as its 6 × 6 stiffness](/examples/beam_theory/14_coupled_stiffness_input/README.md) | flap: engine and beamdyn tables against the thin-walled section, max |ΔU| / max |U| | 0 |  | ≤ 1 × 10⁻¹² | pass | the same section |
| | | torque: engine and beamdyn tables against the thin-walled section, max |ΔU| / max |U| | 0 |  | ≤ 1 × 10⁻¹² | pass | the same section |
| | | Tip flap deflection under the flap force | 142.63 mm | 142.66 mm | ± 0.1 % | pass | unit-load integral of the table's inverse |
| | | Tip twist under the flap force (bend-twist coupling) | -10.244 mrad | -10.244 mrad | ± 0.0001 % | pass | unit-load integral of the table's inverse |
| | | Tip twist under the torque | 5.1616 mrad | 5.1616 mrad | ± 0.0001 % | pass | unit-load integral of the table's inverse |
| | | Reciprocity: twist per flap force against deflection per torque | -1.02442 × 10⁻⁶ rad/N | -1.02442 × 10⁻⁶ rad/N | ± 1e-07 % | pass | Maxwell-Betti |
| 15 | [A space truss of bars](/examples/beam_theory/15_space_truss/README.md) | Bar forces, largest |difference| / largest |N| | 6.9 × 10⁻¹¹ % |  | ≤ 1 × 10⁻⁷ % | pass | method of joints (statics alone) |
| | | Joint displacements, largest |difference| / largest |u| | 1.4 × 10⁻⁸ % |  | ≤ 1 × 10⁻⁷ % | pass | compatibility, N L / EA |
| | | Tip joint deflection along −z | 12.59 mm | 12.59 mm | ± 1e-07 % | pass | virtual work, Σ N n L / EA |
| 16 | [A tapered composite box](/examples/geometry/16_tapered_box/README.md) | Tip deflection, 16 tapered elements | 20.316 mm | 20.322 mm | ± 0.1 % | pass | unit-load integral of the tapered beam (this example) |
| | | Tip deflection, 32 tapered elements | 20.321 mm | 20.322 mm | ± 0.01 % | pass | unit-load integral of the tapered beam (this example) |
| | | Tip deflection, 32 tapered elements, Resal | 20.321 mm | 20.322 mm | ± 0.01 % | pass | Resal: V_z - M_y h'/h in the webs |
| | | Tip deflection, 32 stepped elements (no taper) | 20.944 mm | 20.945 mm | ± 0.01 % | pass | unit-load integral without the taper coupling |
| | | Layup sensitivities, worst |relative difference| | 6.1 × 10⁻⁶ % |  | ≤ 0.01 % | pass | central differences of re-solved jobs |
| 17 | [A pretwisted beam](/examples/geometry/17_pretwisted_beam/README.md) | Tip deflection under F_y, Euler-Bernoulli | 0.0017462 in | 0.00174618 in | ± 0.01 % | pass | unit-load integral of the twisted section (this example) |
| | | Tip deflection under F_y, Timoshenko | 0.00174962 in | 0.00174962 in | ± 0.01 % | pass | unit-load integral of the twisted section (this example), with shear |
| | | Tip deflection under F_y, Timoshenko, published | 0.00174962 in | 0.001754 in | ± 0.5 % | pass | MacNeal and Harder (1985), twisted beam |
| | | Tip deflection under F_z, Euler-Bernoulli | 0.00542586 in | 0.00542588 in | ± 0.01 % | pass | unit-load integral of the twisted section (this example) |
| | | Tip deflection under F_z, Timoshenko | 0.00542928 in | 0.00542932 in | ± 0.01 % | pass | unit-load integral of the twisted section (this example), with shear |
| | | Tip deflection under F_z, Timoshenko, published | 0.00542928 in | 0.005424 in | ± 0.5 % | pass | MacNeal and Harder (1985), twisted beam |
| | | Bending frequencies, 7 pretwists × 5 modes, worst |relative error| | 0.00253 % |  | ≤ 0.01 % | pass | Rayleigh-Ritz of the twisted beam (this example) |
| | | Tip untwist under tension | -0.0145511 rad | -0.0145511 rad | ± 0.0001 % | pass | Rosen (1980), extension-twist coupling of a pretwisted strip |
| 18 | [Curved beams](/examples/geometry/18_curved_beam/README.md) | Thick bar R/h = 1.5, [winkler] 1, tip rotation | 0.000881069 rad | 0.000881074 rad | ± 0.01 % | pass | Winkler-Bach, M L / (E A e R) |
| | | Thick bar, R/h = 1.5 to 20, [winkler] 1, largest difference | 0.00063 % |  | ≤ 0.01 % | pass | Winkler-Bach |
| | | Thick bar, R/h = 1.5 to 20, [winkler] 0, largest difference | 0.00063 % |  | ≤ 0.01 % | pass | M L / EI (chain of straight sub-elements) |
| | | Quarter circle out of plane, 32 elements, tip deflection | 0.0145065 m | 0.0145067 m | ± 0.005 % | pass | Castigliano (bending, torsion and shear) |
| 19 | [An imperfect column](/examples/buckling/19_imperfect_column/README.md) | Buckling job, straight column | 9211.63 N | 9211.63 N | ± 0.01 % | pass | Euler, π²EI/L² |
| | | Midspan deflection, 0.1 to 0.95 P_e, worst |relative error| | 0.0838 % |  | ≤ 0.2 % | pass | extensible elastica of the bowed rod, by shooting (this example) |
| | | Amplification up to 0.5 P_e, worst |relative error| | 0.0744 % |  | ≤ 0.3 % | pass | 1 / (1 − P/P_e) (linear theory) |
| | | Southwell estimate of the buckling load | 9231.86 N | 9211.63 N | ± 0.5 % | pass | Euler, π²EI/L² |
| 20 | [The 45-degree bend](/examples/large_rotation/20_curved_cantilever_45/README.md) | Shooting reproduces Table 8 at P = 300, |difference| / R | 0.00537 % |  | ≤ 0.02 % | pass | arXiv:2412.09146, Table 8 (values to 0.01) |
| | | Shooting reproduces Table 8 at P = 600, |difference| / R | 0.00721 % |  | ≤ 0.02 % | pass | arXiv:2412.09146, Table 8 (values to 0.01) |
| | | Tip position, 32 elements, worst of the six loads, |difference| / R | 0.0175 % |  | ≤ 0.05 % | pass | Cosserat rod by shooting, same stiffnesses (this example) |
| 21 | [Rolling a cantilever into a circle](/examples/large_rotation/21_roll_up_cantilever/README.md) | GEBT, unshearable, 16 elements, worst tip |difference| / L of five moments | 0.109 % |  | ≤ 0.2 % | pass | exact circle, M L / EI |
| | | corotational Euler-Bernoulli, 16 elements, worst tip |difference| / L of five moments | 0.2 % |  | ≤ 0.3 % | pass | exact circle, M L / EI |
| | | corotational Timoshenko, 16 elements, worst tip |difference| / L of five moments | 0.2 % |  | ≤ 0.3 % | pass | exact circle, M L / EI |
| | | Corotational Timoshenko, 32 elements, full circle, tip |difference| / L | 0.0125 % |  | ≤ 0.02 % | pass | exact circle, M L / EI |
| 22 | [Snap-through of a toggle frame](/examples/large_rotation/22_snap_through/README.md) | Load along the whole path, 32 elements, worst |P − P_rod| / P_limit | 0.201 % |  | ≤ 0.3 % | pass | extensible Kirchhoff rod by shooting, same stiffnesses (this example) |
| | | Largest load among the arc-length steps against the limit load | 33.9  lb | 33.9  lb | ± 0.1 % | pass | extensible Kirchhoff rod by shooting, same stiffnesses (this example) |
| | | Load-control states on the falling branch (load control jumps over it) | 0 |  | ≤ 0 | pass | the rod's falling branch |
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
| 27 | [Ply checks over load cases, their envelope and its sensitivities](/examples/design/27_load_case_envelopes/README.md) | Each row's exposures against the case job's own ply_failure.csv, worst relative difference | 8.27 × 10⁻¹³ |  | ≤ 1 × 10⁻¹⁰ | pass | the five case jobs |
| | | Envelope against the largest exposure over the cases by hand, worst |difference| | 0 |  | ≤ 1 × 10⁻¹⁴ | pass | section_force_checks.csv by hand |
| | | Envelope derivatives where it is smooth (42), worst relative difference | 0.000181 % |  | ≤ 0.01 % | pass | central differences |
| | | Envelope derivatives at kinks (6), worst against the closer one-sided difference | 0.663 % |  | ≤ 1 % | pass | one-sided differences |
| 28 | [Sizing ply thicknesses to a first-ply-failure target](/examples/design/28_strength_driven_layup/README.md) | KS derivatives at the start, 2 x 2, worst difference / largest entry | 3.31 × 10⁻⁸ |  | ≤ 1 × 10⁻⁶ | pass | central differences |
| | | Newton residual at the sized design, max |KS − 0.5| | 6.62 × 10⁻⁹ |  | ≤ 1 × 10⁻⁷ | pass | the target |
| | | flap: KS − f_max − ln(n) / 2ρ at the sized design, so KS − f_max lies in [0, 0.0185] | -0.003689 |  | ≤ 0.0092 | pass | the KS bound |
| | | torsion: KS − f_max − ln(n) / 2ρ at the sized design, so KS − f_max lies in [0, 0.0185] | 0.003382 |  | ≤ 0.0092 | pass | the KS bound |
| 29 | [The IEA 15 MW blade as a beam, built ply by ply](/examples/blade/29_iea15_blade_beam/README.md) | Root section mass per length | 3028 kg/m | 3026 kg/m | ± 1 % | pass | IEA 15 MW windIO elastic properties |
| | | Root section smaller principal EI | 145.1 GN m² | 145 GN m² | ± 1 % | pass | IEA 15 MW windIO elastic properties |
| | | Root section GJ | 84.95 GN m² | 84.86 GN m² | ± 1 % | pass | IEA 15 MW windIO elastic properties |
| | | Blade mass | 67.4 t | 66.92 t | ± 1.5 % | pass | IEA 15 MW windIO elastic properties |
| | | First flap frequency | 0.5115 Hz | 0.5065 Hz | ± 2 % | pass | 1d-fem beam on the IEA 15 MW windIO elastic properties |
| | | First edge frequency | 0.6893 Hz | 0.6931 Hz | ± 2 % | pass | 1d-fem beam on the IEA 15 MW windIO elastic properties |
| | | First flap frequency, 40 against 80 elements | 0.5101 Hz | 0.5115 Hz | ± 0.5 % | pass | the same blade on the finer mesh |
| 30 | [Ply failure along the IEA 15 MW blade at rated wind](/examples/blade/30_iea15_blade_ply_failure/README.md) | Flap shear at the root element's centre (z = 2.92 m) | 820.4 kN | 818.7 kN | ± 0.5 % | pass | statics of the applied load, in the section frame |
| | | Edge shear at the root element's centre (z = 2.92 m) | -79.24 kN | -79.4 kN | ± 0.5 % | pass | statics of the applied load, in the section frame |
| | | Flap moment near the root (z = 0.37 m) | 65.32 MN m | 65.15 MN m | ± 0.5 % | pass | statics of the applied load, in the section frame |
| | | Edge moment near the root (z = 0.37 m) | -6.485 MN m | -6.468 MN m | ± 0.5 % | pass | statics of the applied load, in the section frame |
| | | Torsion near the root, from the prebent axis (z = 0.37 m) | -176.5 kN m | -175.9 kN m | ± 1 % | pass | statics of the applied load, in the section frame |
| | | Flap moment at mid-span (z = 58.87 m) | 20.77 MN m | 20.71 MN m | ± 0.5 % | pass | statics of the applied load, in the section frame |
| | | Fibre stress of the most-stressed carbon ply (z = 99.60 m) | -356.2 MPa | -353.5 MPa | ± 2 % | pass | hand calculation: classical laminated-beam theory |
<!-- checks:end -->

Example 11 reads the blade database, so CI skips it; it was last run against
the blade database on 9 December ([#168](https://github.com/samhughes-fea/1d-fem/issues/168)):
its largest interlaminar shear in the 2D section is 2.74 MPa (README 2.75) and its cap stress
difference −4.0 % (README −5.2 %).

