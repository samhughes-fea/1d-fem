# V20 · Added mass as a full matrix over the span

## Scope

Checks `[AddedMass] model = matrix`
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

The code-to-code and measurement checks need bem's matrix. It is stored as test input in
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
- **Edgewise.** There is no edgewise (chordwise) added mass, as in the strip model
  ([#354](https://github.com/samhughes-fea/1d-fem/issues/354)).
- No blade has been compared with a measurement in water.
