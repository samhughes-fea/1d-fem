# V20 · Added mass as a full matrix over the span

## Scope

Checks `[AddedMass] model = matrix`, with its optional edgewise term,
([`added_mass_matrix.py`](../../src/onedfem/pre_processing/element_library/added_mass_matrix.py),
[U4](../u/U4_analysis_settings.md)): the caller's added-mass matrices over stations along
the span, `heave_kg` and `pitch_kg_m2`, put on the beam as
`M_a = G_h^T heave_kg G_h + G_p^T pitch_kg_m2 G_p`, with `G_h` and `G_p` the strip model's
heave and pitch rows read at the stations. 1d-fem checks how it uses the matrices; the
matrices themselves are the fluid-load tool's to check
([bem](https://github.com/samhughes-fea/bem), its V7).

All checks are in `tests/test_added_mass_matrix.py` and run in CI.

## Checks

| Kind | Check | Reference | Tolerance | Why that tolerance |
|---|---|---|---|---|
| Equations | Stations at every element's Gauss points with `heave_kg = diag(m_a' w detJ)` and `pitch_kg_m2 = diag(I_a' w detJ)` give the strip model's `M_a`, on the axis and with the mid-chord off the axis and the chord turned | the strip model's own quadrature (`element_added_mass`) | 1e-12 of the largest entry | the same sums in another order: round-off only |
| Equations | A rigid heave carries `sum(heave_kg)`, a rigid pitch `sum(pitch_kg_m2)`, and they do not couple | the fluid's kinetic energy, `(w heave_kg w + q pitch_kg_m2 q) / 2` | 1e-12 relative | round-off only |
| Equations, end to end | An eigen job reading a `matrix_file` of diagonal strip masses at the Gauss points gives the strip job's frequencies, and writes `added_mass_model.txt` and `added_mass_stations.csv` | the same job with `model = strip_heave` | 1e-9 relative | round-off of two eigen solves |
| Numerics | The assembled `M_a` is exactly symmetric and positive semi-definite | its eigenvalues | smallest ≥ −1e-12 of the largest | round-off |
| Numerics | The first three flap frequencies in water converge at the cubic Hermite element's rate from 10 to 20 to 40 elements | fourth order: each change 16 times smaller | each change ≥ 12 times smaller; 20 to 40 below 1e-4 | room for the first, pre-asymptotic step |
| Numerics | A station just before a node and just after it (read in different elements, at `xi` near 1 and −1) give the same `M_a` | the heave row is continuous across a node | 1e-9 of the largest entry | the two stations are 2e-12 m apart |
| Code to code | Uniform steel cantilever 5 chords long (chord 0.2032 m, 4.84 mm thick, 7830 kg/m³, water 1000 kg/m³), with bem's matrix: strip theory reads the first three bending frequencies low by 7.6, 9.3 and 12.4 % | bem V7, which gives 7.6 and 9.3 % at five chords and agrees with a doublet-panel shell model (7.6 and 9.4 %); 12.4 % for mode 3 from the same calculation | ± 0.05 percentage points | the references are given to 0.1 % |
| Measurement | The same plate: water/air frequency ratios in bending modes 1 to 3, 0.464, 0.475 and 0.492 | Lindholm, Kana, Chu and Abramson (1965), *Elastic vibration characteristics of cantilever plates in water*, Journal of Ship Research 9, 11–22. Second-hand: not read in the paper itself, but as [bem V7](https://github.com/samhughes-fea/bem/blob/main/docs/v/V7_finite_plate.md) quotes them from later papers | 3.5 % | potential flow sits 1 to 2.3 % above this test (bem V7), and the quoted values differ by up to 3 % between papers |

### Edgewise added mass (`edgewise_mass_per_length`)

| Kind | Check | Reference | Tolerance | Why that tolerance |
|---|---|---|---|---|
| Equations | The edgewise matrix is the strip operator with its normal turned onto the chord, with the mid-chord off the axis, with and without a turned chord | `element_added_mass` with `heave_local_axis = y`, or the chord turned by a right angle | 1e-12 of the largest entry | the same quadrature: round-off only |
| Equations | A rigid edgewise translation carries `m_e' L`; with the mid-chord `X` off the axis a rigid twist carries `m_e' L X²`; flap and edge do not couple | the kinetic energy | 1e-12 relative | round-off only |
| Equations | A uniform cantilever's edgewise frequencies fall by `√(m / (m + m_e'))` in every mode, and its flap frequencies do not move | closed form for a beam whose mass is all in its translation | 1e-5 relative | the section's own rotary inertia `ρ I_z` takes no water; with `I_z / A = 1e-6 m²` it moves the ratios by at most 3.6e-6, and a hundred times that at `1e-4 m²` |
| Equations | A round section (`I_y = I_z`) with the same water normal to and along the chord has the same flap and edge frequencies | symmetry | 1e-9 relative | round-off of two eigen solves |
| Numerics | Values at stations are linear between them along the span: a rigid edge translation carries their trapezoidal integral; the result is exactly symmetric and positive semi-definite; zero is the same as none | the integral; eigenvalues | 1e-12 | exact quadrature where `m_e'` is linear in each element |
| End to end | An eigen job reads `edgewise_mass_per_length` with `model = matrix`, writes it with the model, and no frequency rises | `M_a` is positive semi-definite | 1e-12 | round-off |

**Code to code (not in CI).** In review of #368 the same made-up box was run with heave
and edgewise water by 1d-fem and by the shell model of
[shell-fem PR 245](https://github.com/samhughes-fea/shell-fem/pull/245). Frequencies in Hz,
1d-fem first:

| Box | Mode 1 | Mode 2 | Mode 3, 1d-fem against the shell |
|---|---|---|---|
| Straight | 6.682, 6.685 | 14.962, 14.988 | +7.3 % |
| 40 degrees of twist | 6.912, 6.913 | 14.305, 14.203 | +6.7 % |
| Twist and 50 % taper | 8.935, 8.995 | 18.220, 18.241 | +0.5 % |

Modes 1 and 2 agree within 0.7 %. The cause of the mode 3 gap is **not known**. It is not the
edgewise term: the gap is already about 3 % in air, and as large with the flap water alone.
That the box's walls bend in that mode is a guess that has not been tested. Against the
equations, in the same review, the total added mass equals bem's to round-off, and with 40
degrees of twist, 50 % taper and an offset the added energy is within about 0.1 % at 40
elements and 1.7 % at 10.

No measurement check of the edgewise term is made. bem checks its coefficient against exact
potential flow round ellipses, Joukowski aerofoils and a square (bem V6), but compares it with
no measurement, and we know of no published measurement of edgewise frequencies in water.

The code-to-code and measurement checks of the bending need bem's matrix. It is stored as test input in
[`tests/data/finite_plate_5_chords.npz`](../../tests/data/README.md), with the bem commit
(`d5ffc235`) and the call that made it.

Input that would give a wrong number is refused with an error, each case tested: stations
not strictly increasing or not finite; a matrix of the wrong shape, not finite, not
symmetric or not positive semi-definite beyond round-off
(`tol = 100 n eps max|lambda|`); a station off the beam (beyond 1e-9 of its length); a
branched or broken chain of elements, or one whose first node is not an end; the strip
coefficients given with the matrix, or matrix input without `model = matrix`; a heave
direction that turns over between neighbouring elements (a flipped `chord_direction`, or an
element numbered backwards with `heave_local_axis = y`), and a chord that does where a
mid-chord offset along it is given (bug [EL-004](../d/D10_bug_log.md#el-004)).

## Limits

- **Outline.** The checks are on a uniform plate 5 chords long. bem's flat-plate matrix is
  meant for smooth outlines at least 5 chords long; nearer a square plate potential flow
  reads above measured frequencies (bem V7).
- **Thickness.** The matrix is that of a flat plate. On thick blades it still reads
  slightly low.
- **Pitch.** Give `pitch_kg_m2` only from bem 7af7159f (its PR 44, not yet released) or
  later, with the sections' `thickness_ratio`. Without it bem's pitch inertia is a thin
  plate's, too heavy for thick sections (bem issue 42). A pitch matrix is used with a
  `UserWarning` that says so. Leaving pitch out makes twist frequencies read high, since no
  water then resists twist. No twist frequency is checked here.
- **Edgewise.** It is off unless `edgewise_mass_per_length` is given, and goes with
  `model = matrix` only. Several values come with their stations, `edgewise_span_m`
  (bugs [JI-003](../d/D10_bug_log.md#ji-003) and [JI-004](../d/D10_bug_log.md#ji-004)).
- **Twist in the section tables.** With no `chord_direction` the water acts along the
  elements' own axes. Where the twist is in the section tables and not in the element
  frames, give `chord_direction` per element; a section turned by more than 5 degrees in its
  element warns (bug [EL-005](../d/D10_bug_log.md#el-005)). bem's coefficient (62ba7bb, its R7.7 and R7.8) is that of an
  endless blade, so it is a little too heavy where water escapes round the tip. bem's own
  comparison with a boundary-element solution of a whole blade reads edgewise frequencies a
  few per cent low. The heave-edgewise cross term of a cambered section is left out; bem puts
  it below 0.5 % of the heave mass on its test blade.
- No blade has been compared with a measurement in water.
