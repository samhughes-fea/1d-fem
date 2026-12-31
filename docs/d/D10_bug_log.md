# D10 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub Issues stays the live tracker ([D12](D12_tracker.md)). An intended
design change, such as a breaking section-contract release, is not a bug.

| ID | Area | Summary | Status | Issue |
|---|---|---|---|---|
| [EL-001](#el-001) | elements | The Euler-Bernoulli element's mass on isotropic sections was not the consistent beam mass | Fixed | [#183](https://github.com/samhughes-fea/1d-fem/issues/183) |
| [EL-002](#el-002) | elements | GBT elements joined the wrong unknowns where a section with two Saint-Venant warping fields (a circle) met one with three | Fixed | [#309](https://github.com/samhughes-fea/1d-fem/issues/309) |
| [EL-003](#el-003) | elements | Mode-basis beams took the section model's round-off on the translations as an elastic foundation | Fixed | [#342](https://github.com/samhughes-fea/1d-fem/issues/342) |
| [EL-004](#el-004) | elements | The matrix added mass cancelled water where the heave direction turned over between neighbouring elements | Fixed | [#355](https://github.com/samhughes-fea/1d-fem/issues/355) |
| [EL-005](#el-005) | elements | With the twist in the section tables and no chord direction, the matrix model's added mass acted along the element's untwisted axes | Fixed (warns) | [#354](https://github.com/samhughes-fea/1d-fem/issues/354) |
| [EL-006](#el-006) | elements | Total Lagrangian shear-deformable beams bent wrongly in the x-z plane at large displacement: a shear term had the wrong sign | Fixed | [#378](https://github.com/samhughes-fea/1d-fem/issues/378) |
| [EL-007](#el-007) | elements | `gesdb_kernel = native` is too stiff at small loads and seldom converges | Fixed | [#379](https://github.com/samhughes-fea/1d-fem/issues/379) |
| [EL-008](#el-008) | elements | Updated Lagrangian beams forgot the forces of earlier load steps | Fixed | [#381](https://github.com/samhughes-fea/1d-fem/issues/381) |
| [EL-009](#el-009) | elements | `CorotationalBeamElement3D` is stretched by a rigid rotation | Open | [#382](https://github.com/samhughes-fea/1d-fem/issues/382) |
| [EL-010](#el-010) | elements | Corotational beams took a wrong length for elements along X on a mesh with a tilted, twisted or curved element | Fixed | [#387](https://github.com/samhughes-fea/1d-fem/issues/387) |
| [EL-011](#el-011) | elements | `GEBTUnshearableBeamElement3D` solves a tilted beam as if it lay along X | Fixed (refuses) | [#388](https://github.com/samhughes-fea/1d-fem/issues/388) |
| [EL-012](#el-012) | elements | Distributed loads were too large on elements along X on a mesh with a tilted, twisted or curved element | Fixed | [#390](https://github.com/samhughes-fea/1d-fem/issues/390) |
| [EL-013](#el-013) | elements | Section-based corotational beams lock when a slender element bends too much within itself | Open | [#391](https://github.com/samhughes-fea/1d-fem/issues/391) |
| [EL-014](#el-014) | elements | Corotational elements with a pretwist rate alone ignored `[winkler] 2` | Fixed | [#433](https://github.com/samhughes-fea/1d-fem/issues/433) |
| [EL-015](#el-015) | elements | The total Lagrangian Euler–Bernoulli beam is too soft, and its tangent is not its force's derivative | Fixed | [#438](https://github.com/samhughes-fea/1d-fem/issues/438) |
| [EL-016](#el-016) | elements | The total Lagrangian Euler–Bernoulli beam is far too stiff with three or more integration points | Fixed | [#442](https://github.com/samhughes-fea/1d-fem/issues/442) |
| [EL-017](#el-017) | elements | The corotational mode-basis beam reads its section forces in the wrong order, so its twist is off when it bends in two planes | Fixed | [#456](https://github.com/samhughes-fea/1d-fem/issues/456) |
| [EL-018](#el-018) | elements | Corotational and GEBT beams never converged at small loads under the default Newton settings | Fixed | [#467](https://github.com/samhughes-fea/1d-fem/issues/467) |
| [SC-001](#sc-001) | sections | GBT local and distortional modes are too stiff where a wall's laminate sits off its reference line | Open | [#385](https://github.com/samhughes-fea/1d-fem/issues/385) |
| [SC-002](#sc-002) | sections | GBT ply-angle derivatives miss a warping field where the ply's turn breaks a symmetry of the section | Open | [#395](https://github.com/samhughes-fea/1d-fem/issues/395) |
| [SC-003](#sc-003) | sections | Thin-walled GBT without shear modes is too stiff in torsion near a clamp on open sections with angled caps | Open | [#400](https://github.com/samhughes-fea/1d-fem/issues/400) |
| [SC-004](#sc-004) | sections | A 2D section meshed from walls can leave a corner almost open where the laminates' offsets differ | Open | [#409](https://github.com/samhughes-fea/1d-fem/issues/409) |
| [SC-005](#sc-005) | sections | A 2D section solved on a twisted beam counted its taper's turning twice | Fixed | [#423](https://github.com/samhughes-fea/1d-fem/issues/423) |
| [SC-006](#sc-006) | sections | Sections given by area and inertias had wrong fourth-order and pretwist terms unless they were rectangles | Open | [#415](https://github.com/samhughes-fea/1d-fem/issues/415) |
| [SC-007](#sc-007) | sections | A pretwist's extension-twist coupling and its twist-squared torsion stiffness are too large on closed and compact sections | Open | [#416](https://github.com/samhughes-fea/1d-fem/issues/416) |
| [SC-008](#sc-008) | sections | 2D sections meshed from walls count material twice where two walls nearly touch | Open | [#424](https://github.com/samhughes-fea/1d-fem/issues/424) |
| [SC-009](#sc-009) | sections | Tapered sections have no coupling of bending with twist | Open | [#436](https://github.com/samhughes-fea/1d-fem/issues/436) |
| [SC-010](#sc-010) | sections | GBT sections built from their neighbours twist wrongly under bending where the width changes | Open | [#441](https://github.com/samhughes-fea/1d-fem/issues/441) |
| [SC-011](#sc-011) | sections | A 2D section meshed from walls counts material twice at a sharp edge drawn in short walls | Open | [#448](https://github.com/samhughes-fea/1d-fem/issues/448) |
| [SC-012](#sc-012) | sections | The SC-004 test checked a torsional stiffness that round-off sets, so it failed on some processors | Fixed | [#463](https://github.com/samhughes-fea/1d-fem/issues/463) |
| [SV-002](#sv-002) | solvers | Dense eigen solves were swamped by the 1e36 penalty when held DOFs sat away from the root | Fixed | [#185](https://github.com/samhughes-fea/1d-fem/issues/185) |
| [PK-001](#pk-001) | packaging | The `sections` and `geometry` extras pin sibling packages by tag, so they conflict with a consumer's commit lock | Fixed | [#106](https://github.com/samhughes-fea/1d-fem/issues/106) |
| [EX-001](#ex-001) | examples | `ply_failure`'s first-ply-failure factors no longer match its README | Fixed | [#168](https://github.com/samhughes-fea/1d-fem/issues/168) |
| [SV-001](#sv-001) | solvers | The runtime telemetry slept 0.2 s per snapshot, about 2.4 s per Newton iteration | Fixed | [#175](https://github.com/samhughes-fea/1d-fem/issues/175) |
| [SV-003](#sv-003) | solvers | Nonlinear buckling jobs ran clamped at their first node, dropped their `[Buckling]` continuation keys and restarted every increment from zero | Fixed | [#195](https://github.com/samhughes-fea/1d-fem/issues/195) |
| [SV-004](#sv-004) | solvers | Eigen jobs with a `[Rotation]` block were logged as failed after writing their results, and skipped the steps after the solve | Fixed | [#201](https://github.com/samhughes-fea/1d-fem/issues/201) |
| [SV-005](#sv-005) | solvers | The nonlinear static runner writes an unconverged state as the result after a failed Newton increment | Fixed | [#191](https://github.com/samhughes-fea/1d-fem/issues/191) |
| [SV-006](#sv-006) | solvers | Nonlinear static Newton never accepted a residual stalled at its round-off floor, so stiff jobs stopped at their start state after SV-005's fix | Fixed | [#298](https://github.com/samhughes-fea/1d-fem/issues/298) |
| [EX-002](#ex-002) | examples | The blade examples looked for the IEA 15 MW data at a path the blade database does not use | Fixed | [#167](https://github.com/samhughes-fea/1d-fem/issues/167) |
| [EX-003](#ex-003) | examples | `blade_section_2d` stopped with an `AttributeError` on laminate-constitutive-model 0.7.0's `MaterialCard` | Fixed | [#167](https://github.com/samhughes-fea/1d-fem/issues/167) |
| [EX-004](#ex-004) | examples | The CalculiX prism references ran multithreaded SPOOLES, which is not repeatable | Fixed | [#214](https://github.com/samhughes-fea/1d-fem/issues/214) |
| [EX-005](#ex-005) | examples | `11_blade_section_2d` and two IEA 15 MW validation tests no longer match their committed numbers | Fixed | [#168](https://github.com/samhughes-fea/1d-fem/issues/168) |
| [EX-006](#ex-006) | examples | The windIO blade binder gave a wall segment no layer reaches one stand-in ply at the kernel's whole wall thickness | Fixed | [#359](https://github.com/samhughes-fea/1d-fem/issues/359) |
| [EX-007](#ex-007) | examples | The windIO blade examples lofted a medial trailing edge, not the pinched one the changelog says they ask for | Fixed | [#365](https://github.com/samhughes-fea/1d-fem/issues/365) |
| [EX-008](#ex-008) | examples | The short-cantilever harness could read a GBT warping amplitude with the wrong sign, 95 times too high on the CFRP box | Fixed | [#273](https://github.com/samhughes-fea/1d-fem/issues/273) |
| [EX-009](#ex-009) | examples | Example 17 checks the untwist of a strip under tension against a formula with the fault it should find | Open | [#416](https://github.com/samhughes-fea/1d-fem/issues/416) |
| [EX-010](#ex-010) | examples | Example 30 sets the shear of two sub-elements' frames beside statics in one of them | Fixed | [#457](https://github.com/samhughes-fea/1d-fem/issues/457) |
| [JI-001](#ji-001) | job input | Blade jobs drop the section model's touching skins at the trailing edge | Open | [#363](https://github.com/samhughes-fea/1d-fem/issues/363) |
| [JI-002](#ji-002) | job input | Layered blade jobs leave out the trailing-edge bond and the pressed skins | Fixed | [#362](https://github.com/samhughes-fea/1d-fem/issues/362) |
| [JI-003](#ji-003) | job input | Edgewise values in `matrix_file` were ignored, and the settings took one value only | Fixed | [#354](https://github.com/samhughes-fea/1d-fem/issues/354) |
| [JI-004](#ji-004) | job input | Edgewise values per station were taken as values per element when the counts matched | Fixed | [#354](https://github.com/samhughes-fea/1d-fem/issues/354) |
| [JI-005](#ji-005) | job input | Tapered blade jobs by wall label split their taper by the cut's wall stacks, not by the laminates of `laminate.txt` | Fixed | [#371](https://github.com/samhughes-fea/1d-fem/issues/371) |
| [JI-006](#ji-006) | job input | `load_vis.py` cannot plot the tidal benchmark's load profiles | Fixed | [#419](https://github.com/samhughes-fea/1d-fem/issues/419) |
| [JI-007](#ji-007) | job input | Blade jobs from nose-down geometries take their pretwist with the wrong sign | Fixed | [#420](https://github.com/samhughes-fea/1d-fem/issues/420) |
| [JI-008](#ji-008) | job input | A line load that changes along a beam off the X axis was read as one sample's load | Fixed (refuses) | [#469](https://github.com/samhughes-fea/1d-fem/issues/469) |
| [PP-001](#pp-001) | post-processing | Curved elements wrote no ply failure rows | Fixed | [#228](https://github.com/samhughes-fea/1d-fem/issues/228) |
| [PP-002](#pp-002) | post-processing | Curved elements wrote empty Gauss-point strain, stress, energy and section-force files | Fixed | [#229](https://github.com/samhughes-fea/1d-fem/issues/229) |
| [PP-003](#pp-003) | post-processing | Ply-thickness sensitivities of a blade's skins and caps let the outer mould line move | Fixed | [#295](https://github.com/samhughes-fea/1d-fem/issues/295) |
| [PP-004](#pp-004) | post-processing | Skin ply-thickness sensitivities are wrong on kernel-meshed 2D sections where the skins press together at the trailing edge | Open | [#357](https://github.com/samhughes-fea/1d-fem/issues/357) |
| [PP-005](#pp-005) | post-processing | Wall and ply stresses of GBT beams were wrong where the section changes along the beam | Fixed | [#380](https://github.com/samhughes-fea/1d-fem/issues/380) |
| [PP-006](#pp-006) | post-processing | Positions along elements on X were wrong on a mesh with a tilted, twisted or curved element | Fixed | [#389](https://github.com/samhughes-fea/1d-fem/issues/389) |
| [PP-007](#pp-007) | post-processing | Nonlinear jobs report axial forces, stresses and energies of the linear strain, wrong once the beam turns | Fixed | [#451](https://github.com/samhughes-fea/1d-fem/issues/451) |
| [PP-008](#pp-008) | post-processing | Nonlinear static jobs wrote reactions that are not in equilibrium with the load | Fixed | [#468](https://github.com/samhughes-fea/1d-fem/issues/468) |

Areas: `EL` elements, `SC` sections, `SV` solvers, `PP` post-processing, `JI` job
input, `EX` examples, `PK` packaging and releases.

Defects found and fixed before this log was started (the Timoshenko and Levinson shear
forces, the tip-deflection investigation, the shape-function fix) are described in the
investigation reports kept under `docs/d/internal/reports/` and in the
[changelog](../../CHANGELOG.md).

## Elements (EL)

### EL-001

**Status:** Fixed, found 2026-12-10.

**Symptom.** Euler-Bernoulli cantilevers on an isotropic `section.txt` converged to their
bending frequencies at second order, the first from below: with 20 elements mode 1 was
0.04 % low and mode 4 1.35 % high; with 80, mode 4 was still 0.09 % high. Found while
building worked example 24, whose harmonic response missed the exact one by up to 80 %
near the fourth resonance.

**Evidence.** `LinearEulerBernoulliBeamElement3D.element_mass_matrix` summed
`0.5 (mu_i + mu_j) N_i · N_j` over the rows of the shape-function tensor. The Hermite slope
shapes of the rotation DOFs sit in the rotations' own columns (4 and 5), so their dot
product with the translation DOFs' shapes was zero: the rotation DOFs had no translation
mass and the translation-rotation coupling was missing. Thin-walled and 2D sections use
`_section_mass_matrix` (the field interpolation) and were right; Timoshenko elements
interpolate each field on its own, so the same sum is right for them. Issue
[#183](https://github.com/samhughes-fea/1d-fem/issues/183).

**Fix.** The isotropic path builds `M_e` from the field interpolation `Phi` with the section
mass `diag(m, m, m, I_p, I_yy, I_zz)`, through `_section_mass_matrix`, with four Gauss
points. The warping variant takes the same 12 x 12 beam block and keeps its warping rows.
`test_euler_bernoulli_mass_is_the_consistent_beam_mass` checks both bending planes against
the textbook consistent and rotary-inertia matrices. The smoke eigen job's pinned bending
frequencies move to the consistent-mass values (11.368, 28.860 and 71.260 Hz; continuum
11.369, 28.886 and 71.248 Hz).
### EL-002

**Status:** Fixed, found 2026-12-27.

**Symptom.** A GBT blade beam did not converge with its number of elements where the root
circle becomes an aerofoil. A circle-to-aerofoil tube (isotropic, 40 walls, 8 modes) did not
run: the result writers stopped on arrays of different lengths. Its assembled system, solved
on its own, gave an edgewise tip deflection of 0.366, 0.287, 0.300 and 0.304 m with 18, 36,
72 and 144 elements.
The IEA 15 MW blade with 80 elements stopped in the eigen solve ("Factor is exactly
singular"); with 40 it ran, through a script that does not use the writers.

**Evidence.** A circular tube has no torsional warping, so its section has two Saint-Venant
warping fields (`gbt_sv_modes == 2`) where other closed sections have three. A node's extra
unknowns are `[b_1..b_p, a_1, a_1', ...]` and an element takes the first of them, so with
`p = 2` beside `p = 3` one element's third warping amplitude was the other's first mode
amplitude, and each mode amplitude after it met a slope. `align_gbt_sections` skipped such a
pair without a message, since the blocks differed, so the modes were not turned to each
other either. Between two elements of the smaller count the last unknown of the node had no
stiffness. Issue [#309](https://github.com/samhughes-fea/1d-fem/issues/309).

**Fix.** `section_job.pad_gbt_sections` gives every GBT section of a job the largest number
of Saint-Venant fields any of them has: a section with fewer gets fields that displace
nothing (zero rows in the stiffness, mass, second-order and Brazier terms and the moments),
so every element has the same unknowns in the same places and every pair is aligned. The
element holds the padded field's amplitude at its two nodes (`_null_warping_projector`), in
the turned fields when the section was turned. Holding it through the section's stiffness
does not work: the amplitudes enter the strains through the element's mean, which a value
alternating from node to node escapes (3.4 % more work on the test tube). With the fix the
circle-to-aerofoil tube runs and gives 0.218, 0.233 and 0.251 m with 18, 36 and 72 elements,
rising steadily, and a tube round for part of
its length takes up the round tube's work within 2.5 % with anisotropic-section-model
0.23.0 (within 0.3 % once the provider matches neighbouring fields in their own metric, its
issue on `gbt_alignment`). `tests/test_gbt_unequal_warping.py`. Wall recovery leaves the
padded field out; layup sensitivities refuse a padded element.

### EL-003

**Status:** Fixed, found 2026-12-28.

**Affected versions.** 0.8.0, the only release with the mode-basis elements
(`LinearGeneralisedModeBeamElement3D` and its corotational version).

**Effect on results.** Displacements of long, slender mode-basis beams are wrong, by an
amount that grows with `L^4 / EI`: about 1e-5 on the 8 m box below, several per cent on a
laminated box of 100 m. The size depends on the linear algebra library.

**Symptom.** `test_a_free_isotropic_beam_expands_without_stress` on the mode-basis element
(basis `("beam", 0)` and `("solid_gbt", 2)`) failed with numpy 1.26.4 built without OpenBLAS:
the tip deflection `w` of the free, heated 8 m box was off by 1.3e-5 relative, against 1e-5.
With the ready-made numpy wheels it was off by 5.65e-6 and passed.

**Evidence.** On a straight section the rows and columns of the translation amplitudes `q` of
u, v and w in `mode_basis.stiffness` are zero by construction, since a translation strains
nothing; the section model's `D` carries round-off there, about 5e-14 of its largest entry
(-6.5e-3 against 1.4e11 for `w`), its size and sign set by the BLAS that summed it. In the beam
it is an elastic foundation on the translations, with the lever `k L^4 / EI` (5.8e-5 here): the
relative error fell from 9.6e-6 near the root to 5.7e-6 at the tip, as a foundation's does.
With the six rigid motions removed from `D` the error was 2.9e-9, the classic elements' level.
It grows with `L^4` (7 % at 100 m on a laminated box, found by the section model project).
Issue [#342](https://github.com/samhughes-fea/1d-fem/issues/342).

**Fix.** The element reads `D` through `translation_free_stiffness`, which sets those rows and
columns to zero when the basis' `rates` are zero, and refuses a `D` whose translation entries
are above 1e-10 of its largest (not round-off). On a curved or twisted section (`rates` not
zero) they are true terms (`gamma = u' + k x u`) and `D` is kept. The rotation rows and the
derivatives `q'` are kept. The free heated box is now exact to 1e-7 or better
(`tests/test_mode_basis_translation_stiffness.py`); the stored mode-basis results of
`validation/short_cantilever_modes` move by 3e-8 at most.

**Reproduce.** On 0.8.0, copy `tests/test_mode_basis_translation_stiffness.py` from the fix and
run its `test_a_free_heated_mode_basis_beam_bends_exactly` with the guard's import and unit
tests taken out: the tip is off by 6e-6 to 1.3e-5 against the closed form. All its inputs are
in the tests.

**Why the tests missed it.** The mode-basis tests used short beams, where the lever
`k L^4 / EI` is small, and the one that saw it allowed 1e-5, just above the error with the
usual numpy wheels.

**Similar code.** The corotational mode-basis element had the same fault and takes the guarded
stiffness from the linear element. The other beam elements work from strains (6 x 6, Benscoter,
third-order and GBT stiffness), which hold no translation amplitude, so they cannot have it.

**Check that catches it now.** `test_a_free_heated_mode_basis_beam_bends_exactly` holds the free
heated box to 1e-7, and `translation_free_stiffness` refuses a stiffness whose translation
entries are more than round-off.

### EL-004

**Status:** Fixed, found 2026-12-29 in review of #356, before any release.

**Affected versions.** None released: only the branch of #356 (`[AddedMass] model = matrix`).

**Symptom.** One matrix couples every station along the span, so heave measured one way in
one element and the other way in the next cancels water instead of adding it. On the
5-chord steel plate of V20 (10 Euler-Bernoulli elements, bem's matrix), `chord_direction`
alternating `(0, 1)` and `(0, -1)` gave a first flap frequency of 2.52 Hz in water against
1.86 Hz; on the review's box, 8.9 Hz against 6.9 Hz. Elements numbered backwards did the
same with `heave_local_axis = y`, since a backward element's local `y` turns over (its
local `z` does not). A backward element also turned over the chordwise mid-chord offset.

**Effect on results.** Frequencies in water too high, by as much as the water's whole share,
with no error or warning.

**Reproduce.** `tests/test_added_mass_matrix.py::test_el004_flipped_chord_directions_are_refused`
and `::test_el004_backward_elements_with_heave_along_y_are_refused`: a uniform cantilever
5 chords long with the matrix of `tests/data/finite_plate_5_chords.npz`, and either the chord
flipped on every other element or elements 3 to 5 numbered tip to root.

**Why the tests missed it.** Every check used one chord direction and elements numbered
root to tip. The strip model, element by element, is not affected: `Phi_h^T Phi_h` does not
change sign.

**Similar code.** The strip model and the hydrostatic and rotating-frame terms act element by
element and are not affected. The edgewise term (#368) is element by element too; its
mid-chord offset is checked by the same test.

**Fix.** `added_mass_stations` compares each element's heave direction, and its chord
direction where a mid-chord offset along the chord is given, with its neighbour's at their
shared node, and refuses a turn of more than 90 degrees, naming the two elements. A
chord direction flipped the same way everywhere, and backward elements with heave along `z`
and no chordwise offset, are accepted and give the forward mesh's frequencies
(`::test_el004_backward_elements_give_the_same_matrix_when_accepted`, 1e-9). The tests above
fail before the fix and pass after it.

### EL-005

**Status:** Fixed (a warning), found 2026-12-29 in review of #368, before any release.

**Affected versions.** None released: only the branch of #368 (`edgewise_mass_per_length`, on #356). The heave of #356 has the same fault.

**Symptom.** When a blade's twist is in its section tables and not in the element frames
(no `[twist]` column, elements untwisted), the elements' own `y` and `z` are not the chord's.
With no `chord_direction` the added mass acted along them anyway: on the review's box with
40 degrees of twist, the edgewise term alone gave 14.0 Hz against 12.1 Hz.

**Effect on results.** Water put in the wrong direction, so flap and edge frequencies in water
both wrong, silently.

**Reproduce.** `tests/test_added_mass_matrix.py::test_el005_sections_turned_in_their_elements_warn_without_a_chord_direction`:
a cantilever whose section mass table is a plate turned by 40 degrees, with no
`chord_direction`.

**Why the tests missed it.** Every check had untwisted sections or a twist in the element
frames, where the tables follow the frames.

**Similar code.** The strip model (`strip_heave`) and `[Hydrostatic]`'s `centre` read the same
element axes and have the same limit; they are unchanged.

**Fix.** The matrix model reads each element's section mass table and, when no
`chord_direction` is given, warns if its principal axes are turned by more than 5 degrees in
the element, naming the worst element and angle. It warns rather than refuses because a
section's principal axes can sit off its chord for other reasons (camber, an offset spar).
With a `chord_direction` per element it does not warn. The test fails before the fix.

### EL-006

**Status:** Fixed, found 2026-12-29 by checking `GeometricallyExactShearDeformableBeam3D` against
large-rotation solutions ([#378](https://github.com/samhughes-fea/1d-fem/issues/378)).

**Affected.** `NonlinearTimoshenkoBeamElement3D`, `NonlinearReddyBeamElement3D`,
`NonlinearLevinsonBeamElement3D` and `GeometricallyExactShearDeformableBeam3D`, which share one strain
operator, in 0.1.0 to 0.8.0 (the line is in every tag; measured on main).
Nonlinear jobs that bend the beam in its x-z plane, and buckling jobs with a nonlinear static
prestress on these elements. Linear, Euler-Bernoulli and corotational elements are not affected.

**Symptom.** A square section bends differently in its two planes, and Newton converges on it.
Clamped beam, L = 1, side 0.1, E = 1e7, G = E/2, 16 elements, tip force P; tip deflection against
Reissner's shear-deformable beam, integrated separately:

| P L² / EI | exact tip rotation | x-z plane, before | x-z plane, now, and x-y plane |
|---|---|---|---|
| 0.1 | 0.050 rad | +0.4 % | -0.3 % |
| 0.5 | 0.245 rad | +15 % | -4.7 % |
| 1 | 0.461 rad | +156 % | -12 % |

What is left is the limit of a moderate-rotation element ([R9](../r/R9_large_rotation.md)).

**Effect on stored results.** The `GeometricallyExactShearDeformable` column of example 21, stored
again with the fix. Its tip rotation was 23 to 87 % too small and is now exact.

**Cause.** `GreenLagrangeStrainOperator` added `theta_y u_x'` to `gamma_xz`. The shape functions
carry `theta_y` as minus the nodal rotation, so the term is `-theta_y u_x'`, as `-theta_z u_x'` is in
the x-y plane. A rigid rotation of 0.25 rad gave a shear strain of 0.0104 about y and 0.0052 about z.

**Reproduce.** `python -m pytest tests/test_nonlinear_timoshenko_shear_strain.py`: both tests fail on
the old sign. The issue has a script.

**Fix.** The sign, in the strain and in its gradient.

**Why the tests missed it.** `tests/test_green_lagrange_timoshenko_nl.py` compared the term with a copy
of the same formula, and the gradient with differences of it, so both followed the wrong sign. The
element's other checks are at small displacement, or compare it with itself. Example 21 did show the
wrong rotation, and its README put it down to the method.

**Similar code.** The Euler-Bernoulli version has no shear terms and bends alike in both planes
(checked under a tip moment and a tip force). The `u_x'` terms of the curvatures vanish for these linear shape
functions. The corotational elements take their strains in the element frame.

**Check that now catches it.** `tests/test_nonlinear_timoshenko_shear_strain.py`: both shear strains
against `F^T F` of the element's displacement field, for random displacements (equations, 1e-12), and
the forces of a square section turned by a quarter turn (numerics, 1e-9).
`tests/test_nonlinear_beams_shared.py`: every nonlinear element bends a square section alike in both planes.

### EL-007

**Status:** Fixed (this entry's fix), found 2026-12-29 ([#379](https://github.com/samhughes-fea/1d-fem/issues/379)).

**Affected.** `GeometricallyExactShearDeformableBeam3D` with `gesdb_kernel = native`, which is off by
default. The kernel is in 0.2.0 to 0.8.0; measured on main only.

**Symptom.** Clamped beam as in EL-006 with a tip moment for 0.05 rad, where the answer is the linear
one: 14 % too stiff with 16 elements, 3.9 % with 32, no convergence with 64. From 0.2 rad no
run with a tip moment converged.

**Cause.** Two faults. The kernel integrated the transverse shear with the full rule, where the other
Timoshenko elements use a reduced one, so the two-node element locked in bending (bending rows 33 %
stiffer on one test element; on a slender cantilever, side/length 0.01, the deflection was 93 % short on
16 elements, 76 % on 32 and 44 % on 64). And its tangent took the total Lagrangian beam's geometric
stiffness, which is the second derivative of another strain, not of its own chord stretch: 5.5 % off the
derivative of its internal force at displacements of 0.02, so Newton converged slowly or not at all.

**Reproduce.** Example 21's job (`write_job`) with `gesdb_kernel = native` in `[Nonlinear]` and a hundredth
of the circle's moment.

**Why the tests missed it.** They compare its strains with the default kernel's at round-off
displacements and check that its forces differ at larger ones. None compares a deflection.

**Similar code.** The default kernel and `NonlinearTimoshenkoBeamElement3D` take the shear on the reduced
rule (`_material_rules`) and their tangent is checked against their force. The Reddy and Levinson beams
have no reduced rule, and their shear is cubic.

**What catches it now.** `tests/test_elastica_cantilever.py` checks the native kernel against the elastica at
0.05 rad (within 0.5 %), and `tests/test_gesdb_milestone_kinematics.py` its tangent against central differences of
its force and, at rest, against the default kernel. Both fail before the fix.

**Fix.** The shear on the reduced rule, and the exact tangent: `B_eng^T D B_eng` plus the axial force times the chord
stretch's second derivative ([R11](../r/R11_gesdb_weak_form.md)). On the cantilever above, the deflection at
`P L^2/EI = 0.05` is now 0.1, 0.02 and 0.006 % off the linear answer on 16, 32 and 64 elements, a tip moment gives the
exact rotation, and against the elastica it is within 0.1 % at 0.05 rad and converges to `P L^2/EI = 3`. It stays a
moderate-rotation element, 10 % too stiff at 0.46 rad, like the default kernel: its curvature and shear rows are the
linear ones. **Results of jobs with `gesdb_kernel = native` move**; the option is off by default, and no example,
validation case or stored result uses it.

### EL-008

**Status:** Fixed, found 2026-12-29 while looking for the fault of EL-006 in other elements
([#381](https://github.com/samhughes-fea/1d-fem/issues/381)).

**Affected.** `UpdatedLagrangianEulerBernoulliBeamElement3D`, `...Timoshenko...`, `...Reddy...` and
`...Levinson...`, in 0.2.0 to 0.8.0, in nonlinear static, nonlinear buckling and nonlinear transient
jobs. No example, validation case or stored result uses them, and no default picks them.

**Symptom.** A load applied in `n` equal steps gives (n + 1) / 2 times the right displacement, even
for a tiny load: 1.5 times with 2 steps, 5.5 times with 10. One step, the default, is right for small
loads. In a nonlinear transient job every time step counts: a step-loaded cantilever at small load
peaked at 16 times the linear answer. Newton converges and nothing is logged.

**Cause.** After each converged step the element takes the deformed shape as its reference
(`update_reference_configuration`), but `UpdatedLagrangianChordMixin.internal_force_vector` gives the
forces of the displacements since then only. The forces the reference carries are left out.

**Reproduce.** `tests/test_nonlinear_beams_shared.py`, the tiny load, where these elements are
checked with 2 and 10 steps.

**Why the tests missed it.** They checked that the runner updates the reference and that the element's
force is zero right after an update, which was the fault itself. The one test with two increments saw
the wrong tip and put it down to a different model, so it asked for the sign only.

**Similar code.** No other element moves its reference. Every other nonlinear element passes the check
below.

**Check that now catches it.** `tests/test_nonlinear_beams_shared.py`: a tiny load in 1, 2 and 10
steps against the linear element (numerics).

**Fix.** The element keeps the forces and strains of the state its reference moves to, turned with the
chord, and adds the increment's. Its geometric stiffness takes the kept forces too. Results of a job
with one load step do not change. A cantilever at 0.46 rad is now 0.6 % off with 16
steps, and a compressed column deflects as the beam-column formula says (1 %).

### EL-009

**Status:** Open, found 2026-12-29 with EL-008 ([#382](https://github.com/samhughes-fea/1d-fem/issues/382)).

**Affected.** `CorotationalBeamElement3D`, the older 12-DOF beam, in 0.1.0 to 0.8.0. The section-based
corotational types (`CorotationalTimoshenkoBeamElement3D` and its family) are not affected. No
example, validation case or stored result uses it.

**Symptom.** Turned as a rigid body it develops an axial force of about `EA theta^2 / 2`, where the
answer is zero. A cantilever under a tip force is 0.35 % too stiff at 0.05 rad with 16 elements, and
at 0.25 rad Newton does not converge: the job stops with an error and a result marked partial.

**Cause.** `internal_force_vector` turns the whole displacement into the axes of the current chord,
`T^T K_local (T U_e)`, and does not take the chord's own motion out of it.

**Reproduce.** `tests/test_nonlinear_beams_shared.py`, the symmetric section, where it is an expected
failure.

**Why the tests missed it.** They check its tangent at zero and small displacement and that a small
job converges. None turns the element as a rigid body.

**Similar code.** The updated Lagrangian elements carry the same error within one load step, of the
size of the step's rotation squared, so it falls as steps are added.

**Check that now catches it.** `tests/test_nonlinear_beams_shared.py`.

**Fix.** None: the element is deprecated in favour of the section-based types, and a job that uses it
says so ([U8](../u/U8_deprecated_element_types.md)). It goes not before 0.10.0.

### EL-010

**Status:** Fixed, found 2026-12-29 with Lee's frame ([#387](https://github.com/samhughes-fea/1d-fem/issues/387)).

**Affected.** `CorotationalEulerBernoulliBeamElement3D`, `...Timoshenko...`, `...Benscoter...`, `...GBT...`,
`...Reddy...` and `...Levinson...`, in 0.1.0 to 0.8.0, on a mesh where some element is tilted, twisted or
curved and another is not: it lies along global +X, without twist, and starts away from `x = 0`. A
straight blade whose twist starts partway along is one, with no prebend or sweep. No
example, validation case, stored result or committed job uses these elements on such a mesh.

**Symptom.** Far too soft at any load, with no warning. Under a tiny tip load, against the linear element
on the same mesh of three equal elements, the tip moves

- 1.88 to 1.89 times as far with two elements along X, then a 5 degree kink;
- 2.31 to 2.46 times as far on an L frame;
- about 370 times as far, or for GBT not at all, with the first beam moved to `x = 10`.

**Cause.** On such a mesh a tilted element's coordinates are written in its own axes, node 1 at the
origin, but the others' stayed global. `CorotationalMixin._cr_setup` read the length as node 2's `x`,
which for them is the global `x`. EL-012 and PP-006 are the same mistake in other places.

**Fix.** `Element1DBase` writes the coordinates of every element of such a mesh in its own axes, so no
kernel can make the mistake.

**Reproduce, and the checks that now catch it.** `tests/test_rigid_motion_of_the_model.py`: turning and
moving the whole model must not change its answer, for every beam type that takes tilted elements
(numerics). `tests/test_arc_length.py`: Lee's frame, two hinged members at a right angle, against a rod
solution (equations) and a published limit load (published study; [V11](../v/V11_nonlinear_buckling_benchmarks.md)).

**Why the tests missed it.** The tests of tilted corotational beams tilt every element, or have no
element that starts away from `x = 0` along X. The published frame they used, Williams' toggle, has two
tilted members.

**Similar code.** Mass, added mass, rotation, weight and buoyancy, linear buckling and wall loads were
checked the same way and were right. Distributed loads (EL-012) and positions (PP-006) were not.

### EL-011

**Status:** Fixed (refuses), found 2026-12-29 with EL-010 ([#388](https://github.com/samhughes-fea/1d-fem/issues/388)).

**Affected.** `GEBTUnshearableBeamElement3D` in 0.1.0 to 0.8.0, on any beam that is not along global +X.
A beam along X is right, twisted or not. Only example 21 uses it, along X.

**Symptom.** A cantilever with a small tip load across it, tilted in the x-z plane, moves too far, with no
warning: by 0.8 % at 5 degrees, 13 % at 20 degrees and 100 % at 45 degrees (`UZ`, against the linear
element).

**Cause.** The class inherits `supports_element_frame` from the linear Euler-Bernoulli element, so a tilted
element's coordinates are written in its own axes. Its kinematics read them as global, and never turn the
displacements.

**Fix.** The element stops with an error on a tilted beam and names the replacement,
`CorotationalEulerBernoulliBeamElement3D`, which has the same theory.

**Reproduce, and the check that now catches it.** `tests/test_rigid_motion_of_the_model.py`: it refuses a
tilted beam, and a tiny load on a beam along X with twist gives the linear answer (numerics).

**Why the tests missed it.** They all lay the beam along X.

**Similar code.** The other nonlinear types either refuse tilted elements or pass the check.

### EL-012

**Status:** Fixed, found 2026-12-29 while looking for the mistake of EL-010 in other code
([#390](https://github.com/samhughes-fea/1d-fem/issues/390)).

**Affected.** `distributed_load.txt` on every element that takes tilted elements, linear beams and bars
too, in 0.1.0 to 0.8.0, on the meshes of EL-010. Point loads, wall loads and weight were right. No
example, validation case, stored result or committed job has such a load on such a mesh.

**Symptom.** Too much load, with no warning. On the test's mesh, three elements 0.3 long that start at
`x = 1`, the last one tilted, a uniform load adds up to 3.5 times what it should, and a linear beam's tip
moves 1.8 to 2.4 times as far. A straight beam whose twist starts partway along has the fault too.

**Cause.** `framed_element._straight` spread the load over the global `x` of node 2, as in EL-010.

**Fix.** That of EL-010.

**Reproduce, and the check that now catches it.** `tests/test_rigid_motion_of_the_model.py` (numerics):
the moved model, and the sum of the nodal loads against load times length.

**Why the tests missed it.** The tests of distributed loads on tilted beams tilt every element.

### EL-013

**Status:** Open, with a warning since the next release, found 2026-12-29 with the deep arch of
`tests/test_arc_length.py` ([#391](https://github.com/samhughes-fea/1d-fem/issues/391)).

**Affected.** The section-based corotational beams (`CorotationalEulerBernoulliBeamElement3D`,
`CorotationalTimoshenkoBeamElement3D`, Benscoter, GBT, generalised-mode, Reddy, Levinson) in 0.1.0 to 0.8.0 (0.1.0 and 0.8.0 run).
Measured on the first two; the others share the code.

**Symptom.** On a coarse mesh of a slender beam that bends a lot the answer is too stiff. A cantilever of
rectangular section, 300 radii of gyration long, rolled by a tip moment to 1 rad, turns 0.69 rad with 4
elements, 0.95 with 8 and 0.996 with 16. It tends to the right answer as the mesh is refined. This entry
first gave 0.27, 1.10 and 1.005: those runs had a section that is no rectangle, so SC-006 was in them
too, and "too soft" was SC-006 alone.

**Cause.** Membrane locking. The local axial strain has terms quadratic in the local rotations over a
linear axial displacement, so an element that bends carries an axial force that is not there.

**Reproduce.** `tests/test_bending_mesh_check.py`; the table in
[R9](../r/R9_large_rotation.md#mesh-for-slender-beams).

**Why the tests missed it.** The tests of large bending used enough elements, and the mesh studies of
worked examples 20, 21 and 22 took the poor coarse meshes for ordinary convergence.

**Similar code.** `GEBTUnshearableBeamElement3D` leaves the quadratic terms out and does not lock. The
total Lagrangian beams were not measured.

**Until it is fixed.** Static, nonlinear buckling and nonlinear transient jobs warn when an element
passes the limit of R9: use more elements, and check that the answer stays the same. Our own examples
and validation cases that pass it are listed there.

**Fix.** Not decided. The usual one takes the mean of the quadratic strain over the element. Tried on a
branch: with SC-006 fixed too, the cantilever turns 1 rad to 1e-6 with 2 elements, at 30, 300 and 1000
radii of gyration. Without SC-006's fix it does not help on such sections. It would move results on coarse meshes.

### EL-014

**Status:** Fixed, found 2026-12-30. Affects 0.8.0 to the fix (`[winkler] 2` came in #152). Only
corotational elements whose precurvature is a pretwist rate alone (`k_x0` in `precurvature.txt`,
no `k_y0` or `k_z0`) with `[winkler] 2`.

**Symptom.** Such an element ignored `[winkler] 2` without a word and keeps the first-order
modifiers (`with_pretwist`), as `[winkler] 1` does. A curved corotational element and every
linear element take mode 2. Made-up check: a 2 m cantilever of a solid 2:1 aluminium rectangle,
0.1 x 0.05 m, meshed in 2D, four elements, pretwist 0.05 rad/m, 100 kN tension at the tip. Tip
twist:

| Element | `[winkler] 1` | `[winkler] 2` |
|---|---:|---:|
| `LinearTimoshenkoBeamElement3D` | -1.353e-4 | -6.105e-5 (the closed form, V23) |
| `CorotationalTimoshenkoBeamElement3D` | -1.353e-4 | -1.353e-4 |

**Evidence.** A straight pretwisted corotational element builds no chain of sub-elements
(`corotational_section._apply_cr_reference_curvature`), and only the chain passes
`section_curvature_mode` on (`framed_element`), so the element reads the default 1.

**Reproduce.** The job of `tests/test_pretwisted_axial_load.py` with
`CorotationalTimoshenkoBeamElement3D` and `[winkler] 2`: the tip twist is that of `[winkler] 1`.

**Why the tests missed it.** The `[winkler] 2` tests (`tests/test_solved_section_curvature.py`)
use linear elements, and the corotational precurvature tests (`tests/test_corotational_precurvature_job.py`)
leave `[winkler]` at its default 1; nothing compared the two modes on a corotational element. No
stored result, example, validation case or test uses a corotational element with `[winkler] 2`
and a pretwist rate alone, so nothing stored moves with the fix.

**Similar code.** Curved corotational elements build the chain and take the mode. The new
`[winkler] 3` (#430) is refused on such elements until this is fixed.

**What catches it now.** `test_a_corotational_element_with_a_pretwist_alone_takes_winkler_2`
(`tests/test_pretwisted_axial_load.py`) pulls the rectangle above with
`CorotationalTimoshenkoBeamElement3D` and `[winkler] 2` and checks the closed form to 0.5 %, and
`test_a_corotational_element_with_a_pretwist_alone_takes_winkler_3` (`tests/test_winkler_thin_walled.py`)
does the same for a thin-walled box with `[winkler] 3`. Both fail before the fix.

**Fix.** The element reads `[winkler]` itself when it builds no chain
(`corotational_section._apply_cr_reference_curvature`), so `[winkler] 3` is no longer refused there
either. Corotational jobs that ask for `[winkler] 2` or 3 with a pretwist rate alone change: the
rectangle above now untwists by -6.105e-5, the closed form. Nothing stored moves. Issue
[#433](https://github.com/samhughes-fea/1d-fem/issues/433).

### EL-015

**Status:** Fixed on `main`, found 2026-12-30 by the elastica check (V24,
[#438](https://github.com/samhughes-fea/1d-fem/issues/438)).

**Affected.** `NonlinearEulerBernoulliBeamElement3D` (total Lagrangian Euler–Bernoulli), in static,
nonlinear buckling and nonlinear transient jobs. The code is the same since its module first appears,
in 0.2.0, but no release tag was run.

**Symptom.** There are two faults.
- *Too soft, whatever the mesh.* A made-up cantilever of square section (side/length 0.01, 16 elements)
  under a dead tip force has tip deflection too large by 0.23 % at `P L^2/EI = 0.1` (tip rotation 0.05
  rad), 1.4 % at 0.25 (0.12 rad), 6.1 % at 0.5 (0.24 rad), 15 % at 0.75 (0.36 rad) and 39 % at 1 (0.46
  rad). It is the same within 0.1 % on 4 and 64 elements. On the same beam the total Lagrangian
  Timoshenko element is too stiff (1.4 % at 0.12 rad, 4.7 % at 0.24 rad), as R9 says.
- *The tangent is not the derivative of the internal force.* Against central differences of
  `internal_force_vector`, it is off by 7e-5 of the tangent at a tip rotation of 0.01 rad, 7e-4 at 0.1 rad
  and 2e-3 at 0.3 rad. The geometric part (`GeometricStiffnessOperator.assemble_K_sigma`) does not match
  the strain the force uses: its bending blocks take `(N + M/L)` on the slopes of the Hermite shapes,
  where the strain takes the slope from the end displacements alone and has the term `u' v''`. Newton
  converges only linearly, so its iterations grow with the load (9 to 60 per step, against 5 to 6 for
  the Timoshenko twin). Above about 0.4 rad it stops after 60 iterations, and the job ends with
  `PARTIAL RESULT`. At `P L^2/EI = 1` that happens at load factor 0.8.

**Cause.** Of the softness, two parts, both of the theory the element takes.
- *Its curvature correction has the wrong sign.* The exact curvature of a beam that does not stretch is
  `v'' (1 + v'^2/2 + ...)`. In the Green–Lagrange form it is `v'' (1 + u') - u'' v'`, with `u' = -v'^2/2`
  and `u'' = -v' v''`. The element has the first term, but its `u` is linear, so `u''` is zero and what is
  left is `v'' (1 - v'^2/2)`. That is one whole `v'^2` below the exact curvature, where a linear curvature
  is half of one below.
- *The rest is what a linear curvature leaves.* Without the term the element gives the linear beam's tip
  (0.7 %, 2.8 % and 10.5 % too large at 0.12, 0.24 and 0.46 rad), as von Kármán's theory does. A planar
  element with the exact curvature, tried in a script, follows the elastica to 0.001 % in deflection.

Of the tangent, the mismatch above. The old tangent's block for the x-z plane also has the wrong sign on
the nodal rotations. With three integration points a column of these elements pushed along its axis then
looks unstable at 0.56 of its Euler load in that plane (1.00 in x-y, and 1.00 in both with two points).

**Reproduce.** `tests/test_elastica_cantilever.py`: a cantilever under a dead tip force with
`P L^2/EI = 0.5`, and the tangent against central differences at 0.3 rad.

**Why the tests missed it.** Its tests check the internal force at zero, the tangent's symmetry, the
linear answer under a tiny load and the same bending in both planes. None compared it with a large
deflection solution, and the stop at 0.4 rad is reported as a partial result, which no test reached.

**Similar code.** The other nonlinear beams converge quadratically on the same job, so their tangents fit
their forces. The total Lagrangian Timoshenko, Reddy and Levinson beams have a like term, `u'` times the
second derivative of the rotation, which is zero for their linear rotation. They are too stiff instead, as
R9 says.

**What catches it now.** `tests/test_total_lagrangian_euler_bernoulli.py`: the deflection and pull-in of the
element's own theory, and the tangent against central differences. Jobs of total Lagrangian beams warn above 0.1 rad.

**Fix.** A linear curvature, and a tangent that is the exact derivative of the force. The error left is the
theory's, 2.8 % at 0.24 rad. A cubic curvature term would follow this load better but a tip moment worse,
because the nodal rotation is a slope. Use the corotational elements for large rotations.

### EL-016

**Status:** Fixed on `main`, found 2026-12-30 while checking the cause of EL-015
([#442](https://github.com/samhughes-fea/1d-fem/issues/442)).

**Affected.** `NonlinearEulerBernoulliBeamElement3D` with any integration order above 2, in static, nonlinear
buckling and nonlinear transient jobs, in 0.1.0 to 0.8.0 (0.1.0 and 0.8.0 run, on one element). The
element takes the largest of its orders for all its terms.

**Symptom.** Far too stiff on a slender beam, and the job says `converged`. On EL-015's cantilever with
three points the tip deflection is 72 % too small at a tip rotation of 0.05 rad and 89 % too small at 0.24
rad. With two points it is right but for EL-015. The error grows with slenderness and rotation: the
benchmark jobs in `jobs/`, which have three points and turn by 0.002 rad or less, are off by less than 0.2 %.

**Cause.** The axial strain `u' + v'^2/2` takes the slope `v'` from the end displacements alone, without
the nodal rotations' part of the Hermite shapes. When the element turns rigidly by `t` that slope is 1.5 `t`
at mid-length and 0.6 `t` at the outer points of a three-point rule, so turning stretches it. At the points
of a two-point rule the missing part happens to be zero for a rigid turn. With the whole slope at three
points the element still locks (29 % too small at 0.24 rad), because a linear `u` cannot follow `v'^2` from
point to point, as in EL-013.

**Reproduce.** `tests/test_elastica_cantilever.py`, with the axial and bending orders in `element.txt` set to 3.

**Why the tests missed it.** The large-displacement checks (`tests/test_nonlinear_beams_shared.py`, V24) use two
points. The jobs and tests with three turn by so little that the error does not show, or check only
symmetry and that a job runs.

**Similar code.** The other 14 nonlinear beams that take a plain section give the same tip with two and
three points, on the same cantilever (`CorotationalBeamElement3D` at a tenth of the load, where it converges).

**What catches it now.** The same file runs 2, 3 and 4 points, a rigid rotation and an axially loaded column.

**Fix.** The whole Hermite slope, and the mean of the axial strain over the element. The answer is the same with 2,
3 or 4 points.

### EL-017

**Status:** Fixed on `main`, found 2026-12-30 while working on PP-007
([#456](https://github.com/samhughes-fea/1d-fem/issues/456)).

**Affected.** `CorotationalGeneralisedModeBeamElement3D` in 0.8.0, the first release with it.

**Symptom.** Bending in one plane is right. The twist of a beam that bends in two planes is off: a box cantilever of 8
elements on the plane-section basis twists 3.8 % less than the corotational Timoshenko beam on the same 2D section when
its tip turns by 0.7 rad, and 5.6 % less at 1.2 rad (code to code, inside this package). Lateral buckling is far off,
and unsafe: a fork-supported strip (0.02 x 0.2 m, 4 m, 16 elements) under equal end moments buckles in a linear buckling
solve at 1.81 times `M0 = pi / L sqrt(EI_z GJ)` (equations). Linear buckling jobs with this element take the same
`_geometric_state`, so their loads are wrong wherever bending moments carry the buckling.

**Cause.** `_geometric_state` multiplies the section's second-order terms, which take `[N, M_y, M_z, V_y, V_z, T]` in
the element's signs, by the mode basis' `[N, V_y, V_z, T, M_y, M_z]`. Only `N` is in its place.

**Reproduce.** `tests/test_mode_basis_corotational.py`, on 0.8.0.

**Why the tests missed it.** The comparison with the Timoshenko beam bends in one plane, where only `N` matters. The
tangent and rigid-motion tests check the element against itself.

**Similar code.** Checked by reading: the other corotational beams, GBT included, hold their section forces in the
section's order. The linear mode-basis beam uses the provider's geometric tensor of its own basis.

**What catches it now.** The same test gives the section one force at a time and checks where it lands, and
`test_lateral_torsional_buckling_under_uniform_moment` there compares the strip above with `M0` (1 %).

**Fix.** The forces are put in the section's order. The two twists above are then 0.3 % less and 1.8 % more than the
Timoshenko beam's, and the strip buckles at 1.004 `M0`. Bending in one plane does not move.

### EL-018

**Status:** Fixed, found 2026-12-31 in a search for new faults
([#467](https://github.com/samhughes-fea/1d-fem/issues/467)).

**Affected.** Nonlinear static jobs in 0.2.0 to 0.8.0 with the section-based corotational beams
(`CorotationalEulerBernoulliBeamElement3D`, `CorotationalTimoshenkoBeamElement3D` and the rest of that family) or
`GEBTUnshearableBeamElement3D`, at loads small enough that the displacements are a small fraction of the element
length, under a Newton tolerance below about `eps EA` per element. The default settings (no `[Newton]` block: absolute
1e-8 N, no relative tolerance) are such a tolerance for any steel section above about 2e-5 m^2. Jobs that converged
are right; nonlinear transient jobs accept the stall (SV-006) and are not affected.

**Symptom.** The job never converges and is written at its start state, marked partial (SV-005): every displacement,
section force and stress is zero. A 2 m steel cantilever (A = 1e-3 m^2, 8 elements) under a 1 N tip load stalls at a
residual of 3.4e-7 N for all 50 iterations; at 500 N it converges.

**Cause.** The chord stretch is `l - l0` (`battini_p_batch`), whose rounding error `eps l0` gives every element an
internal force error of about `eps EA` whatever the load: 5e-8 N per element here. SV-006's round-off rule accepts a
stalled residual only when the correction is below `100 eps ||U||`, 1e-18 m at 1 N, while the correction the floor
drives is 2e-16 m.

**Reproduce.** `tests/test_corotational_small_load_convergence.py`.

**Why the tests missed it.** Every nonlinear test sets its own `[Newton]` tolerances with a relative part, or loads the
beam far into its nonlinear range, where `||U||` is large enough for the round-off rule.

**Similar code.** The total Lagrangian, updated Lagrangian and geometrically exact shear-deformable beams take their
strains from the displacements, without the cancellation, and converge on the same job in 3 iterations. The deprecated
`CorotationalBeamElement3D` multiplies its local stiffness by the displacements, so it has no such floor (it has EL-009).
The curved, Benscoter, GBT, Reddy, Levinson and mode-basis corotational beams take the same `battini_p_batch` and are
fixed with it.

**What catches it now.** `tests/test_corotational_small_load_convergence.py` stretches twenty skew chords by 1e-12 m and
asks for the stretch to 1e-12 of itself (it was up to 9e-5 off), and runs the cantilever above at 1 N under the default
settings for three of the beams against the linear beam of the same theory (1e-4 of the tip motion; the nonlinear terms
are 3e-5 there). Both fail before the fix.

**Fix.** The stretch is `(2 d0·du + du·du) / (l + l0)`, with `d0` the undeformed chord and `du` the relative
displacement of its ends: the same number without the cancellation, and complex-step safe. Jobs that converged before
move by round-off only: the stored values of examples 07, 19, 20, 21 and 22 by at most 2.4e-10 of themselves, and 08 not
at all. Example 10 (nonlinear transient) converges sooner where it stalled at the floor: its stored mean Newton iterations
per step fall from 4.594 to 4.579, its results by at most 2.5e-10. Jobs that stalled now converge.

## Sections (SC)

### SC-001

**Status:** Open, a known limit of the pinned section model (its D6 GB-025, issue 602 there),
found 2026-12-29. Affects 0.2.0 to 0.8.0 and main as far as known: the section model has it in
0.18.0, 0.22.0 and 0.25.0, and its earlier releases were not run (0.1.0 had its own section code,
not checked). Only thin-walled sections with GBT modes
(`[modes]` > 0 in `element_section.txt`) whose laminates sit off the walls' lines: a
`[Laminate_Offset]`, or a blade job's stacks put on a surface (`blade_beam_job` with wall
labels puts its caps on the skin; layered jobs put their stacks on the outer mould line).

**Symptom.** The section model bends a wall that sits off its line too stiffly in the GBT
distortional and local modes, so local buckling loads, and the frequencies and static
deformation of those modes, come out too high, on the unsafe side. Classical, Timoshenko and
Benscoter stiffnesses and the beam results that use only them are right. Through a 1d-fem
`LinearGBTBeamElement3D` column (10 modes, pinned ends), a 0.6 x 0.4 m aluminium box with 12 mm
walls buckles locally at 127.3 MPa (half-wave 0.6 m) with its lines on the mid-planes; drawn on
the outer faces, with the laminates offset by half a thickness, the same box gives 190.0 MPa,
1.5 times too high. The section model's own checks give 1.5 times on outer faces and 1.7 times
on inner faces. 0.25.0 gives no warning.

On the made-up NACA 0024 test wing of `tests/test_blade_beam_job.py` (chord 1 m, a wall-label
job whose 8 mm caps sit 4 mm off the skin's line), a 1 m pinned column of 20
`LinearGBTBeamElement3D` elements with 12 modes buckles at 840 kN; with the offsets set to zero,
which moves the caps 4 mm but puts every laminate on its line, at 605 kN, so 1.39 times. Four
shear modes (`[shear_modes]` 4) give 758 kN against 586 kN, still 1.29 times, so they are not
a workaround.

No example, validation case or stored result has an offset laminate on a GBT section. One test
does, `test_gbt_blade_job_of_sections_that_change_shape` (caps 4 mm off the skin's line, a
static twist): its taper-to-prism twist ratio is 1.0153 against 1.0196 with the offsets dropped,
and it asserts only more than 1.01. Issue [#385](https://github.com/samhughes-fea/1d-fem/issues/385).

**Evidence.** In the section model a mode's wall neither stretches round the section nor
shears at its reference line, when both belong at the laminate's own planes. Set at a line off
them, the layers slide as the wall bends, and it resists bending along the beam with
`D + A e^2` in place of `D`. With the two conditions at the laminate's planes, a trial there
gave one body the same modes on either set of lines. The cause is in the section model.

**Reproduce.** `python -m pytest tests/test_blade_beam_job.py -k "off_their_lines or caps_on_the_skin"`
shows the warning on a made-up box and a made-up blade job. The box above is example 06's
column job (`examples/buckling/06_gbt_buckling`) with the section's points moved out by half a
thickness and `[Laminate_Offset]` set to half a thickness.

**Workaround.** Draw the lines on the walls' mid-planes. For blade jobs, which put stacks on a
surface by design, treat GBT local buckling loads and the frequencies of local modes as too
high until the fix is pinned; the beam's own stiffness and the global results are right.

**Why the tests missed it.** The GBT buckling checks (square tube, lipped channel against a
finite strip) all have their lines on the mid-planes. No check compared a section with offsets
against the same section drawn on its mid-planes.

**What catches it now.** When the section model gives no warning of its own (0.25.0),
`attach_section_analyses` warns of every thin-walled GBT section with such walls, naming the
section and walls (`warn_off_line_gbt`). The mark is the section model's: a wall whose bending
about its line is more than 1.12 times its own, which a uniform wall reaches a tenth of its
thickness off the line. `test_gbt_modes_on_walls_off_their_lines_warn` and
`test_gbt_blade_job_with_caps_on_the_skin_warns` check it. The warning is silent, and the tests are
skipped, once the pinned section model has its own warning (`CrossSectionModes._slid_walls`) or
its fix (`free_planes` in `thin_walled.cross_section_modes`). The warning and the tests go when
a section model with the fix is pinned.

**Similar code.** 2D (solid) sections are meshed on the walls as they are and have no offsets.
The corotational and rotating-frame GBT elements and GBT layup sensitivities use the same
section matrices and have the same fault; the warning covers them, since it is given when the
sections are built.

**Fix.** None here: it belongs to the section model.

### SC-002

**Status:** Open, a known limit of the pinned section model (its D6 GB-027, issue 607 there),
found 2026-12-29. Affects 0.1.0 to 0.8.0 and main: every release has GBT layup sensitivities,
and the section model has the fault in 0.18.0 and 0.21.0 to 0.25.0 (other releases: not known
yet). Only `LinearGBTBeamElement3D` jobs with `layup_sensitivity.txt`; Timoshenko and Benscoter
jobs are right.

**Symptom.** In `layup_sensitivity.csv`, the derivative with respect to a ply's angle misses part
of its rate when turning that ply breaks a symmetry of the section and its laminates: a ply at
0 degrees in a laminate without extension-shear coupling, or a part of a wall turning alone. 0.8.0
gives no warning. Made-up checks: a 4 m cantilever of 4 GBT elements with 2 modes under static tip
loads, on the 0.6 x 0.3 m carbon box of `tests/test_layup_sensitivity.py`, the same box without its
top wall (a channel), and a 0.3 x 0.3 m I-section whose top flange's right half has a laminate of
its own. Each derivative by a 0 degree ply's angle is compared with central differences of jobs
built again with steps of 1e-2 to 1 degree:

| Section, laminate of the ply | Fields at 0 and 0.1 degrees | Error |
|---|---|---|
| channel, cap [45,-45,0,0,10,0,-45,45] | 4, 4 | below 1e-6 |
| channel, cap [45,45,0,0,0,0,45,45] | 4, 4 | below 1e-6 |
| channel, cap [0,0,0,15,15,0,0,0] | 4, 4 | below 1e-6 |
| channel, cap [45,-45,0,0,0,0,-45,45] | 3, 4 | 0.34 to 0.44 % |
| channel, cap [45,-45,0,0,0,0,45,-45] | 3, 4 | 0.3 to 0.8 % |
| channel, cap [0,90,0,0,90,0,90,0] | 2, 3 | 2.1 to 2.5 % |
| box, cap [0,90,0,0,90,0,90,0] | 2, 4 | 0.13 % |
| channel, side walls [45,-45,0,0,-45,45] | 3, 4 | 18 to 22 % |
| I-section, half a flange [45,-45,0,0,0,0,-45,45] | 3, 5 | 1.6 % (UZ), 46 % (RX), 56 % (compliance) |

"Fields" is the section model's count of Saint-Venant warping fields (`n_sv_warping`), for the
section as it is and with the ply turned by 0.1 degrees. The section model's report adds an
I-section with one of its equal flanges turned at 30 degrees, 0.6 % off. Blade caps of 0 degree
plies and triax skins are of the affected kind. No example, validation case, stored result or
test is affected. Issue [#395](https://github.com/samhughes-fea/1d-fem/issues/395).

**Evidence.** A warping field that vanishes by the symmetry is left out of the section, and
appears as soon as the ply turns; the derivative does not see it come in. The count above grows
in every case that is off at 0 degrees; of the cases that are right, it grows only for the 90
degree ply of the cross-ply cap. The derivatives at 0.5 and 2 degrees of
the side walls agree with central differences within 0.14 % and 0.04 %, and a line through them
meets the differences at 0 degrees, not the derivative. The cause is in the section model.

**Reproduce.** `python -m pytest --runxfail tests/test_layup_sensitivity.py -k cross_ply_cap`,
the cross-ply channel.

**Workaround.** A central difference of two jobs with the ply turned by -0.3 and +0.3 degrees.
On the side walls it agrees with the differences over 1 degree within 0.4 %, on the I-section
with those over 0.1 degree within 1e-4. The mean of the derivatives at -0.1 and +0.1 degrees,
which the section model's report found within 0.06 % on its cases, is within 0.01 % on the
I-section and the cross-ply channel but 2 to 4 % off in the twist and compliance of the side
walls, whose derivative at 0.1 degrees is still 1.4 to 1.7 % off.

**Why the tests missed it.** The GBT job test differentiates a 10 degree ply of a coupled
laminate. Its step, 1e-3 degree, would not have shown the fault either: at exactly 0 degrees a
difference over -+1e-3 degree agrees with the wrong derivative or scatters, while steps of
1e-2 degree and more agree with each other.

**What catches it now.** The layup sensitivities of a GBT job build its section again with each
angle parameter's ply turned by 0.1 degrees, and warn of every parameter whose section gains a
warping field (`warn_missing_warping`); no number changes. It also warns of the 90 degree ply of
the cross-ply cap, whose derivative is right, and it does not catch the side walls' 0.14 % at
0.5 degrees, which the section model's report puts down to a second fault: a weak warping field
just under its size cut-off is dropped (its PR 596 fixes that one). A field that is dropped, not
missing by symmetry, does not change the count. It is silent once the section model counts the fields itself
(`thin_walled.missing_warping_fields`). `test_gbt_angle_of_a_ply_that_breaks_a_symmetry_warns`
checks the warning, and `test_gbt_angle_derivative_of_a_cross_ply_cap_matches_central_differences`
is a strict expected failure: when a fixed section model is pinned it passes, which fails the run
until the mark and the warning are removed and this entry is closed.

**Similar code.** Timoshenko and Benscoter jobs on the cross-ply channel are right to 1e-7. The
other angle-derivative tests difference over 1e-3 degree on coupled laminates.

**Fix.** None here: it belongs to the section model.

### SC-003

**Status:** Open, a known limit of the pinned section model (its D6 GB-029, issue 612 there),
found 2026-12-29. Warned of since this entry. Affects 0.1.0 to 0.8.0 and main as far as known: the section model has it in
0.18.0 to 0.25.0, and its other releases were not run. Only thin-walled sections with GBT
(`LinearGBTBeamElement3D`, `CorotationalGBTBeamElement3D`) and `[shear_modes]` below the
section's `n_shear_modes` (0, the default), on open sections whose caps have angled plies only.

**Symptom.** Near a clamp (warping held), such a beam is too stiff in torsion. 0.8.0 gives no
warning. Made-up checks: a `LinearGBTBeamElement3D` cantilever 1.5 m long, 12 elements, all
warping held at the root, under a tip torque. The sections are 0.3 x 0.3 m carbon, with four
0.5 mm plies in each wall and 0 degree webs. Tip twist with no shear modes over the twist with
all of the section's shear modes:

| Section, caps | Twist ratio |
|---|---|
| channel, caps [30]₄ | 0.718 (the same with 2 distortional modes) |
| I-section, flanges [30]₄ | 0.538 |
| channel, caps [0]₄ | 0.960 |
| channel, caps [0,0,0,0.01] | 0.967 |
| channel, caps [15]₄, [45]₄, [60]₄ | 0.724, 0.913, 0.990 |
| channel, caps [30,30,30,0], [30,30,0,0] | 0.952, 0.971 |
| channel, caps [30,-30,-30,30], [45,-45,-45,45] | 0.981, 0.995 |
| I-section, all walls [45,-45,-45,45] | 0.999 |
| aluminium channel, I-section | 0.994, 0.995 |

The section model's report gives 0.76 (channel) and 0.53 (I-section) against a laminated
folded-plate model, with all shear modes within 1 % of the plates, and other cap layups within
3 %. With both ends held, one 0 degree side-wall ply turned 0.01 degrees moves its 1.5 m channel
by 29 %. Its 6 x 6 stiffness is right. Blade jobs build closed cells and do not reach it. No
example, validation case, stored result, golden value or documented figure is affected: every
open GBT section among them, and in the tests, is isotropic or 0/90 (checked by recording every
GBT section the GBT tests build). Issue [#400](https://github.com/samhughes-fea/1d-fem/issues/400).

**Evidence.** All shear modes bring the twist to the section model's plate reference; the
isotropic channel and I-section move by 0.5 %, the ordinary shear lag.

**Reproduce.** A GBT cantilever on a channel with `[30]` caps, with `[shear_modes]` 0 and then
with the section's `n_shear_modes` in `element_section.txt`.

**Workaround.** Set `[shear_modes]` to the section's `n_shear_modes`
(`CrossSectionModes(analysis).n_shear_modes`), at that many more warping DOFs per node: 30 to
55 on the sections above.

**Why the tests missed it.** The open GBT sections of the tests and examples are isotropic or
0/90, where the shear modes move the twist by
0.5 % or less.

**What catches it now.** A job warns when it builds such a section
(`onedfem/pre_processing/open_section_torsion.py`, `tests/test_open_section_torsion.py`): an
open thin-walled GBT section with fewer than all its shear-lag modes, on a wall whose laminate has
`|A16| / A66` above 0.75. That catches the uniform 15, 30 and 45 degree caps above (0.72 to 0.91)
and lets through balanced walls and 60 degree walls (0.98 to 0.99). The section model's own
warning (`CrossSectionModes.clamp_excess`, a beam number with one more warping solve) is to come;
this one stays quiet once it does. Being simpler, ours can warn on sections the section model's
passes, such as caps with half their plies at 30 degrees (0.97), and works only from the walls'
laminates.

**Similar code.** Closed sections (boxes) and L-sections are within 1 % in the section model's
report.

**Fix.** None here: it belongs to the section model, and it moves results.

### SC-004

**Status:** Open, a fault of the pinned section model (its D6 SM-048, issue 622 there), found
2026-12-29. Refused since this entry. It affects 0.5.0 to 0.8.0 and main: every release with `[Section_Mesh_2D]`. The
section model has the fault in 0.8.1 to 0.25.0. Only sections meshed in 2D from their walls
(`[Section_Mesh_2D]`, `SectionMesh.from_thin_walled`), with laminates offset from their lines
(`[Laminate_Offset]`).

**Symptom.** A corner where exactly two walls meet, one ending and one starting, both with the
same ply thicknesses and with laminates at different offsets, is meshed with its ply rows
almost apart. That happens with `junctions="auto"`, the default and the only option 1d-fem
uses, or `"mitre"`. The section is then too soft in torsion, and 0.8.0 gives no warning. Made-up
check: a 0.3 x 0.2 m carbon box, every wall [45,-45,-45,45] with 1 mm plies, its two side walls
offset. 2D GJ over the thin-walled GJ:

| Side-wall offset | 2D / thin-walled GJ |
|---|---|
| 0 | 1.003 |
| 0.3 mm | none: the mesh falls apart into the four walls (round-off gives 0.0000045 to 0.21, SC-012) |
| 0.5, 1, 2 mm | 1.003, 1.001, 0.993 |
| 3 mm | 0.978 |
| 4 mm (one wall thickness) | 0.946 |
| 6 mm | none: four parts, as at 0.3 mm |

The section model's example is 31 to 51 % low, and thousands of times low where the rows share
no node. Offsets that differ by whole plies lose less torsional stiffness, so they are harder to
notice, but they are no safer: there the section model finds the twist under a pressure load
several times wrong, sometimes of the wrong sign. The error below refuses every difference,
whole plies included. `"tie"`
junctions are not affected, nor are `"butt"` corners that turn by more than 17 degrees. Any
result of such a section is affected: stiffness, frequencies, buckling loads, stresses and
sensitivities.

**Reproduce.** A job with the box above: two laminates with the same plies and different
`[Laminate_Offset]`, and a `[Section_Mesh_2D]` row for the section.

**Not affected.** No example, validation case, stored result, golden value or test has such a
corner. A probe recorded every mesh built in the 31 test files that mesh walls in 2D (177
meshes in 71 tests, slow tests included). The examples, validation cases and screen scripts
pass no offsets. Blade jobs with `kind="2d"` mesh their cuts with the geometry kernel's mesher,
not this one. Shell meshes of thin walls (`WallMesh`, the thin-walled mode basis) are a
different mesher.

**Workaround.** Equal offsets on the two walls of a corner, or the thin-walled section without
`[Section_Mesh_2D]`.

**Why the tests missed it.** The 2D meshes of the tests and examples have no offsets, or one
offset on every wall.

**What catches it now.** A job refuses such a `[Section_Mesh_2D]` section with an error that
names the points and walls, once the section model has meshed it
(`onedfem/pre_processing/open_corners.py`, `tests/test_open_corners.py`). The test is the
section model's own: the walls' ends, ply thicknesses and offsets, so it needs no solve. Jobs
with such a corner stop where they ran before; no job, test or example here has one. The
section model's next release refuses these corners itself (its PR 623), first, so this error
stays silent then. `test_the_section_model_meshes_the_open_corner_without_a_word` fails once a
section model that refuses or fixes them is pinned: remove the error then.

**Similar code.** Not known yet beyond the section model's own list above.

**Fix.** None here: it belongs to the section model.

### SC-005

**Status:** Fixed, found 2026-12-30 from a reading of the code by the section
model's maintainers (their SA-005, public issue 628 there). Affects 0.8.0 to the fix: every release
with `[winkler] 2`. Only elements with a pretwist rate in `precurvature.txt`, `[winkler] 2`, a 2D
section, and a taper in `section_taper.txt`.

**Symptom.** `[winkler] 2` solves the 2D section again on the twisted beam
(`element_solved_section`), which already turns it at the pretwist rate, and then adds the
element's taper. A `[Section_Taper_2D]` taper comes from two meshes in fixed axes, so on a twisted
member its node rates carry that same turning, `rate x (-z, y)`, and the turning was counted
twice: once in the solve, once as extra shear-bending coupling and shear stiffness. Made-up
check: a steel box 0.4 x 0.2 m with 10 mm walls, cuts of the prismatic twisted box 1 mm apart.
What the taper added, which should be nothing:

| Pretwist rate | Shear-bending couplings / sqrt(EI GA) | Shear stiffnesses |
|---|---|---|
| 0.05 rad/m | 0.9 %, 2.5 % | +0.01 %, +0.06 % |
| 0.2 rad/m | 3.6 %, 10 % | +0.13 %, +1.0 % |
| 1 rad/m | 18 %, 50 % | +3.3 %, +25 % |

The couplings grow with the rate and the shear terms with its square. `[winkler]` 1 (the default),
thin-walled sections and untwisted elements are not affected. How much a beam result moves
depends on the loads and was not measured.

**Reproduce.** `tests/test_twisted_taper.py` without the fix: the taper of a prismatic twisted
box, in fixed axes, changes the solved section.

**Why the tests missed it.** No test combined `[winkler] 2` with a taper; the `[winkler] 2` tests
are of prismatic members and the taper tests are of untwisted ones.

**Similar code.** `[winkler]` 1 adds the pretwist as the section model's `with_pretwist`
(extension-twist only), and a taper of cuts in fixed axes brings the turning's shear rows once:
no double count, but a first-order model of the same physics (the section model's SA-005 is about
that path). A blade job's 2D taper (`section_taper_from_geometry` with `ply_laminates`) is in fixed
axes too, but carries no meshes; the fix refuses it on a twisted `[winkler] 2` element.

**What catches it now.** `tests/test_twisted_taper.py`: the prismatic twisted box's taper adds
nothing (1e-12 of the largest entry), a tapering twisted box gets exactly its untwisted taper,
and a taper without meshes is refused on a twisted element. All three fail before the fix.

**Fix.** `element_solved_section` makes the taper again from its two meshes turned back by half
the twist between them each (`_untwisted_taper`), so only the taper itself is added, and refuses
a taper with no meshes when the element twists. **It moves the results of `[winkler] 2` jobs with
twisted, tapered 2D elements.** Issue
[#423](https://github.com/samhughes-fea/1d-fem/issues/423).

### SC-006

**Status:** Open, found 2026-12-29 while looking for the cure of EL-013. It is a fault of the section
model (its D6 SA-004, [issue 625 there](https://github.com/samhughes-fea/anisotropic-section-model/issues/625), 0.2.0 to 0.25.0). Affects 0.1.0, which had the
same code of its own, to 0.8.0 and main.

**Symptom.** A section given by `section.txt` reaches the beams as nine axial points `[y, z, E dA]`.
Their weights sum to `E b h`, the rectangle with the section's radii of gyration, and not to `E A`. So
every moment of the points is out by `12 sqrt(I_y I_z) / A^2`:

| Section | Factor |
|---|---:|
| rectangle | 1 |
| solid circle | 0.955 |
| `I_y = I_z = A / 900` (m²), `A` = 0.01 m² | 1.33 |
| `I_y = I_z = A / 90000` (m²), `A` = 0.01 m² | 0.0133 |
| round tube, radius 20 times the wall | 19.1 |

**Effect on results.** Three paths, with `section.txt` sections only:

- the fourth-order (Wagner) energy of the section-based corotational beams. In bending the error goes
  away as the mesh is refined; in large twist it does not;
- the extension-twist coupling and twist stiffness that a pretwist adds (`k_x0` in `precurvature.txt`);
- the Winkler correction of a curvature (`k_y0`, `k_z0`).

Linear straight beams are right, and so are thin-walled and 2D sections, which make their own points.
Of the stored results examples 08 and 22 move with right weights, and every check of theirs still
passes: 08's tip errors go from 0.103 % to 0.100 % of the length (follower load) and from 0.0244 % to
0.0226 % (dead load), 22's worst load along the path from 0.20 % to 0.035 % of the limit load.

**Reproduce.** `SectionAnalysis.from_isotropic(E=1e7, G=4e6, A=1e-2, I_YY=1e-2/900, I_XX=1e-2/900,
J_t=2e-2/900).axial_points[:, 2].sum()` gives 1.333e5; `E A` is 1e5.

**Why the tests missed it.** The tests of the points and of pretwist use rectangles, or take the points
themselves as the reference (`test_pretwist_coupling_in_the_section`). The large-bending tests on other
sections pass on their fine meshes.

**Similar code.** The thin-walled and 2D sections do not have it (the section model checked).

**Workaround.** For large twist, pretwist or strong curvature give the section as a thin-walled or 2D
one. For large bending refine the mesh until the answer stays the same.

**Fix.** Weights that share out `E A`, in the section model. Area and inertias do not fix a section's
fourth moments, which stay a rectangle's: `int r^4 dA` is then 5 % too large on a solid circle and 40 %
on a thin round tube (the section model's figures). With right weights alone Lee's frame in
`tests/test_arc_length.py` is 0.95 % off on its mesh, over its 0.5 % tolerance: the low weight hid part of the locking of
EL-013. So the two fixes belong together.

### SC-007

**Status:** Open, found 2026-12-29. It is a fault of the section model (its D6 SA-005,
[issue 628 there](https://github.com/samhughes-fea/anisotropic-section-model/issues/628), 0.2.0 to 0.25.0). Affects 0.1.0 to 0.8.0 and main: 0.1.0 had the same
formula of its own.

**Symptom.** A pretwist rate `k` (`k_x0` in `precurvature.txt`, which `blade_beam_job` writes from the
blade's twist by default) couples extension and twist by `k E I_p`. For an isotropic section it should
be `k E (I_p - J_t)`: the section's warping takes the rest. The section model's report gives how many
times too large it is:

| Section | Times too large |
|---|---:|
| square bar | 6.4 |
| 2:1, 5:1 and 10:1 rectangle | 2.2, 1.16, 1.04 |
| thin strip | 1.00 |
| square, 2:1 and 4:1 thin box | 4.0, 2.4, 1.4 |
| round bar or tube | should have none |

Solving the 2D sections here with their twist gives 6.39 for the square, 2.22 for 2:1, 1.34 for the 1.1 x 0.32
strip of example 17 and 1.004 for 30:1 (numerics).

The torsion stiffness the pretwist adds is wrong too. The code adds `k^2 E` times the integral of `r^4`. For a
uniform isotropic section it should be about `k^2 E W`, with `W` the integral of the squared warping rate, the
derivative of the warping function (per unit twist rate) with respect to the angle about the shear centre. Both
right forms are in Shorr's equations 3.1 and 3.2
([NASA TM-75758](https://ntrs.nasa.gov/citations/19800011285), pages 7 and 8, a translation of a 1960 paper);
its page 13 gives the thin-strip limit, in which the code's forms hold. Against the 2D sections solved with
their twist, at `k` = 0.03 over the width (numerics):

| Rectangle | Coupling, code | Twist-squared term, code | Twist-squared term, `k^2 E W` |
|---|---:|---:|---:|
| square | 6.39 | 7.5 | 1.16 |
| 2:1 | 2.22 | 3.6 | 1.17 |
| 1.1 x 0.32 (example 17) | 1.34 | 1.69 | 1.04 |
| 5:1 | 1.16 | 1.31 | 1.01 |
| 10:1 | 1.04 | 1.08 | 1.00 |
| 25:1 | 1.01 | 1.01 | 1.00 |

All are times the solved value. So `k^2 E W` is itself up to 17 % high on compact sections, and neither form
is for laminates: use the solved section there.

**Effect on results.** A pretwisted beam untwists too much under tension, and stretches too much under
torque, by about the coupling's factor. The twist-squared term makes it too stiff in torsion, by much less: that
term is 3.0 % of `GJ` in the code, and 1.8 % solved, on example 17's strip, which twists 90 degrees over its length. `section.txt`, thin-walled and 2D sections are all affected.
1d-fem does not form the coupling itself. A side load is much less sensitive: the twisted hollow wing of
`tests/test_blade_beam_job.py` turns within 0.3 % of a shell model under an edgewise tip load (code to code). The one stored
result that moves is example 17's untwist under tension (EX-009).

**Reproduce.** `python -m pytest tests/test_solved_section_curvature.py -k thin_strip`, with a square in
place of the strip.

**Why the tests missed it.** They put axial load on thin strips only (25:1 in
`tests/test_element_frames.py`), where the formula holds; example 17's reference has the same fault.
`tests/test_solved_section_curvature.py` says that a thick section's warping lowers the coupling, but
nobody followed it up.

**What catches it now.** `tests/test_pretwisted_axial_load.py` ([V23](../v/V23_pretwisted_axial_load.md)) checks a
solid 2:1 rectangle and a closed 2:1 box under tip tension and centrifugal tension against the closed form `k E (I_p -
J_t)`. `[winkler] 2` agrees within 0.25 %; the `[winkler] 1` and `with_pretwist` checks are strict expected failures
(2.2 and 2.6 times too much), so the run fails when a fixed section model is pinned (#428).

**Workaround.** `[winkler] 2` in `precurvature.txt` solves a 2D section with its twist, and is right for both
terms. Use it for compact sections and laminates.

**Fix.** In the section model.

### SC-008

**Status:** Open, found 2026-12-30 by the section model's maintainers (their SM-049, public issue
633 there). Inherited: every 1d-fem release that meshes 2D sections from walls with the section model
(its 0.6.0 to 0.25.0 have the fault). Only `[Section_Mesh_2D]` sections, which 1d-fem always
meshes with `junctions="auto"`.

**Symptom.** Where two walls that share no point come close between joints,
`SectionMesh.from_thin_walled` counts the material where their strips meet twice, whatever the
`junctions` option. The section model's made-up box with 20 mm walls whose lines come within 6
mm has EA 2.2 % too high; `junctions="butt"`, which 1d-fem never passes, is worse. A user's
walls reach it when two strips come within a thickness of each other, for example a web placed
next to a skin, or thick skins near a trailing edge that is not pinched.

**Reproduce.** The section model's issue 633 gives the made-up box: walls 20 mm thick whose lines
come within 6 mm, meshed with `SectionMesh.from_thin_walled`.

**Why the tests missed it.** No test builds walls that close: across the 178 meshes the test
suite builds, the smallest clear gap between the strips of two walls that share no point is 6
times their summed thickness (a Brazier tube); the examples and validation cases are at 12 to
30. No stored result is affected.

**Similar code.** The thin-walled section analyses mesh no strips, so this fault does not apply to
them. SC-004 is the other fault of the same mesher, at corners.

**What catches it now.** The section model's own warning, which its draft fix gives by default;
1d-fem filters no warnings, so it reaches users. 1d-fem adds none of its own.

**Fix.** In the section model. To be closed when a fixed section model is pinned. Issue
[#424](https://github.com/samhughes-fea/1d-fem/issues/424).

### SC-009

**Status:** Open, found 2026-12-30 by the section model's maintainers (their SA-006, public issue
644 there). Inherited: the section model's `thin_walled.taper.section_taper` and
`SectionAnalysis.with_taper` (its 0.2.0 to 0.25.0 and main) and `solid.solid_section_taper` (from
its 0.5.0) have the fault. In 1d-fem it reaches every tapered element from 0.1.0
(`[Section_Taper]` rows), and from 0.7.0 also `[Section_Taper_2D]` rows.

**Symptom.** The taper coupling these functions give has no coupling of bending with twist. Where
the section or its taper is not symmetric, a tapered beam bends without the twist that goes with
it. Its deflection barely changes. Sections solved on the tapered beam
(`SolidSectionAnalysis(taper_rates=)`) are right, and so are symmetric sections with a symmetric
taper. On the section model's made-up boxes tapering 2 % per metre, twist per unit bending moment
is 3.8, 3.7 and 46 times too small. On its made-up 10 m cantilevers the tip deflection is within
0.1 %, but the tip twist is 0.001 mrad instead of 0.105 mrad when the depth halves, and 0.50 mrad
instead of 0.77 mrad when the depth and width halve.

**Routes affected.** All of these use the faulty couplings:
- blade jobs on label, layered and kernel-jet sections (`blade_beam_job`, where `taper=True` is
  the default);
- hand-written `[Section_Taper]` rows;
- `[Section_Taper_2D]` rows;
- `[winkler] 2` on a tapered 2D element, which solves the section with its rates and then applies
  `with_taper` again.

No 1d-fem route solves a section with `taper_rates`. `[Section_Taper_GBT]` rows build GBT
sections from their neighbours rather than through `with_taper`, and the section model says they
do not have this fault. They have another one where the width changes: [SC-010](#sc-010).

**Reproduce.** A made-up isotropic box, 0.3 m wide and 0.2 m deep with 4 mm walls
(`E = 70 GPa`, `nu = 0.3`), meshed with `SectionMesh.from_thin_walled` (16 elements along each
wall, 2 rows per ply). The top of its right web drops 0.01 m per metre along the beam, and the
other corners stay put. In the normalised compliance of the section solved with `taper_rates`
(the corners' rates), twist couples to the shear strains by -0.020 and 0.011, to bending about
the width axis by -2.4e-3 and to bending about the depth axis by 1.7e-3. With `with_taper(solid_section_taper(...))` of meshes 1 mm
either side, the twist row is the prismatic section's: those couplings are 0.

**Why the tests missed it.** Only two checks compare a tapered beam's twist with an independent
model:
- `test_tapered_twisted_wing_against_the_shell` checks the edgewise tip twist of a made-up
  tapered NACA 0024 wing against a shell, within 6 %. It is 1.028 times the shell with taper and
  1.044 without. The same wing's stored flapwise tip twist is not checked: the beam gives 1.51
  times the shell with taper and 1.97 without, and SA-006's share of that gap is not known yet.
- `validation/short_cantilever_modes`' `torque_tapered` case checks twist against a 3D solid.
  Its box is symmetric with a symmetric taper, so it is outside this fault.

Example 16 (a symmetric box tapering in depth) checks only deflection. The layup and strength
sensitivity tests on tapered jobs compare derivatives with central differences of the same
model, so they agree with or without the coupling. Examples 29 and 30 pass `taper=False`.

**Similar code.** The coupling 1d-fem applies is the section model's alone; 1d-fem builds no taper
terms of its own.

**What catches it now.** Nothing. The section model has no fix open yet, and 1d-fem gives no
warning.

**Fix.** In the section model. To be closed when a fixed section model is pinned. Issue
[#436](https://github.com/samhughes-fea/1d-fem/issues/436).

### SC-010

**Status:** Open, found 2026-12-30 by the section model's maintainers (their GB-030, public issue
653 there), and confirmed by them against a shell. Inherited: seen on the section model's main. The
option came in its 0.22.0, and its releases were not run. In 1d-fem it reaches `[Section_Taper_GBT]`
rows and blade jobs with `taper="shape"`, both since 0.8.0.

**Symptom.** A GBT section built from its neighbouring sections twists wrongly under bending where
its width changes along the beam. On the section model's three made-up boxes, with the width falling
2 % per metre, the twist per unit bending moment (in 1e-10) is:

| | box 1 | box 2 | box 3 |
|---|---:|---:|---:|
| shell, ribs every 1 m | -3.5 | -4.6 | -1.8 |
| shell, no ribs | -3.1 | -3.6 | -3.3 |
| section solved on the tapered beam | -3.6 | -4.8 | -2.4 |
| GBT, no distortional modes | -1.7 | -2.6 | +1.0 |
| GBT, one mode | -2.2 | -2.9 | 0.0 |

A taper of depth alone agrees. The third box is less certain, since its shell value moves with the
rib spacing. The effect on deflections and frequencies has not been measured.

**Reproduce.** The section model's issue 653 gives the three made-up boxes.

**Why the tests missed it.** Every 1d-fem check of a GBT beam with neighbouring sections tapers the
depth alone: the short-cantilever validation's `gbt_m8_shape` model and
`test_gbt_sections_that_change_shape_follow_the_tapered_solid` (tip twist under a torque against a
solid), and the two GBT tests of `tests/test_section_taper.py`. The one test whose width changes,
`test_gbt_blade_job_of_sections_that_change_shape` (a made-up wing whose chord halves), applies a tip
torque, not bending, and checks only that the tapered blade twists more than the prisms. No example
uses this route, and no stored result reads a twist under bending from it.

**Similar code.** 1d-fem builds no GBT taper terms of its own. The thin-walled and 2D taper
couplings have their own fault (SC-009).

**What catches it now.** Nothing. The section model has no fix yet, and 1d-fem gives no warning.

**Fix.** In the section model. To be closed when a fixed section model is pinned. Issue
[#441](https://github.com/samhughes-fea/1d-fem/issues/441).

### SC-011

**Status:** Open, found 2026-12-30 by the section model's maintainers (their SM-033). Inherited:
the section model has it in 0.22.0 to 0.25.0, and fixed it on its main (its PR 534, in no release
yet). In 1d-fem it reaches only `[Section_Mesh_2D]` sections, since this repository pinned 0.22.0.

**Symptom.** `SectionMesh.from_thin_walled` counts material twice, with no warning, where two skins
meet at a sharp edge of about 18 to 37 degrees and are drawn as walls shorter than the joint (the
skin thickness over the tangent of half the angle). The section model reports, on its own made-up
edge with 20 mm skins 0.4 m long, area 7 % high, flapwise shear stiffness about 40 % low and torsion
about 20 % low. Made-up check here: two 20 mm skins 0.4 m long, closed by a third wall, each skin
drawn as k straight walls. Mesh area over the walls' area:

| Angle | Joint length | k = 1 | k = 4 | k = 8 | k = 16 |
|---|---:|---:|---:|---:|---:|
| 15 degrees | 0.152 m | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 20 degrees | 0.113 m | 1.0000 | 1.0000 | 1.0311 | 1.0311 |
| 25 degrees | 0.090 m | 1.0000 | 1.0000 | 1.0243 | 1.0243 |
| 30 degrees | 0.075 m | 1.0000 | 1.0000 | 1.0000 | 1.0199 |
| 37 degrees | 0.060 m | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 45 degrees | 0.048 m | 1.0000 | 1.0000 | 1.0000 | 1.0000 |

Any result of such a section is affected: stiffness, mass, frequencies, buckling loads, stresses and
sensitivities.

**Reproduce.** A `[Section_Mesh_2D]` job whose section has two skins of [0,45,-45,0] 5 mm plies
meeting at 20 degrees, each drawn as eight 0.05 m walls, and a closing wall. Compare the mesh's
`properties()["A"]` with the sum of wall length times thickness.

**Not affected.** No example, validation case, stored result or test. A probe recorded every mesh
built in the test files that mesh walls in 2D: 201 meshes in 91 tests of 27 files, slow tests
included, with no joint under 60 degrees; mesh areas were within 0.6 % of the walls' area, below it,
where T-joints overlap. Example 03 and the validation cases mesh boxes and channels with right
angles. Blade jobs with `kind="2d"` mesh their cuts with the geometry kernel's mesher, not this one.

**Workaround.** Draw each skin at a sharp edge as walls longer than the joint, or analyse the
section as thin walls without `[Section_Mesh_2D]`.

**Why the tests missed it.** No test, example or validation case meshes an edge sharper than
90 degrees from walls.

**Similar code.** 1d-fem meshes no walls itself. The section model's main refuses some sharp edges
between curved skins drawn in short walls (its SM-053); that is the section model's to fix.

**What catches it now.** Nothing in 1d-fem. A fixed section model meshes the joint once.

**Fix.** In the section model. To be closed when a fixed section model is pinned. Issue
[#448](https://github.com/samhughes-fea/1d-fem/issues/448).

### SC-012

**Status:** Fixed (this entry's fix), found 2026-12-31 when the geometry kernel's consumer check
failed on it. It affects main from 15919f5 (#411) only; no release has the test. It is a fault
of a test, not of a result: no result, stored value or example moves.

**Symptom.** `test_the_section_model_meshes_the_open_corner_without_a_word` asserted that the 2D
GJ of SC-004's box with 0.3 mm offset side walls is under 0.1 of the thin-walled GJ. That box's
mesh is not almost open but in four parts, one per wall (`SectionMesh.n_parts()` is 4), so the
solid analysis has a free rigid warping and slip in each part and its GJ is round-off. By OpenBLAS
kernel (`OPENBLAS_CORETYPE`, same machine, numpy 2.5.5 with scipy-openblas 0.3.34):

| Kernel | 2D / thin-walled GJ |
|---|---|
| SkylakeX | 0.035 |
| Haswell, Zen | 0.208 (fails) |
| Prescott | 0.0003 |
| Sandybridge | 0.0000045 |

The box with equal offsets is one part and gives 1.003 on every kernel. SC-004's table quoted the
SkylakeX value for 0.3 mm and 6 mm (also four parts); it now says there is no number there.
Issue [#463](https://github.com/samhughes-fea/1d-fem/issues/463).

**Reproduce.** `OPENBLAS_CORETYPE=Haswell python -m pytest tests/test_open_corners.py -k without_a_word`
before this fix.

**Why the tests missed it.** The test was written and run on SkylakeX machines only, and a
threshold on a singular solve looks like a check of a soft section.

**Similar code.** No other test here bounds a stiffness from above (searched for `stiffness[i, j] <`
and `n_parts`). No 1d-fem result is hit: the SC-004 error refuses such a section before it is
solved. Whether a 2D mesh in more parts than its walls make should be refused in general is not
known yet. The 4 mm row, one part, differs by 0.1 % between the kernels (0.947 and 0.946); not
known yet whether it is ill-conditioned too.

**What catches it now.** The test counts the mesh's parts (4, with no warning), which does not
depend on the linear algebra, and a new test checks that the box with no offset is one part. Both
pass on all five kernels above.

**Fix.** The test only (`tests/test_open_corners.py`); the tolerance is not changed but replaced
by a count.

## Solvers (SV)

### SV-001

**Status:** Fixed, found 2026-12-09.

**Symptom.** Nonlinear static jobs spent most of their wall time asleep: every Newton
iteration took about 2.4 s more than its arithmetic, whatever the model size.
`examples/large_rotation/08_follower_loads` took 21 min for 1 min 20 s of CPU.

**Evidence.** `py-spy` on the running example showed the main thread idle in
`psutil.cpu_percent` under `RuntimeMonitorTelemetry._current_usage`, which asked for a
0.2 s measuring interval (`CPU_INTERVAL = 0.2`). Each `with monitor.stage(...)` takes two
snapshots, and the nonlinear static runner opens six stages per Newton iteration. Issue
[#175](https://github.com/samhughes-fea/1d-fem/issues/175).

**Fix.** `CPU_INTERVAL = None`: `cpu_percent` returns the use since the previous call
without sleeping (the constructor already primes it). `tests/test_runtime_telemetry.py`
fails when a snapshot takes 50 ms or more. Example 08 now takes 2 min (was 21 min) and example 07 33 s (was 405 s), with the same
results.
### SV-002

**Status:** Fixed, found 2026-12-10.

**Symptom.** A cantilever with its lag plane held at every node (`UY` and `RZ` prescribed
zero at nodes 1 to 40) gave eigen frequencies of about 5 × 10⁹ Hz. Its modal-superposition
harmonic response was wrong by orders of magnitude. Found while building worked example 24.

**Evidence.** The eigen boundary conditions eliminate a held DOF by zeroing its row and
column, with `K_ii = 1e36` and `M_ii = 1`. For up to 512 DOFs,
`smallest_generalized_eigenpairs` passed the whole pencil to dense `scipy.linalg.eigh`,
whose errors scale with the largest entry. Once the penalty rows are spread through the
matrix, 1e36 swamps every physical eigenvalue: on a coupled 120-DOF pencil with every third
DOF held, the lowest eigenvalue came back as −4.5 × 10²⁰ instead of 8.6. Jobs held only at
the root (the first six DOFs) happened to be right. Issue
[#185](https://github.com/samhughes-fea/1d-fem/issues/185).

**Fix.** The dense solve (`_dense_eigh`) splits off the decoupled DOFs, those with no
off-diagonal entry in `K` or `M`, as eigenpairs of their own (`K_ii / M_ii`, unit vector),
and solves the rest at its own scale. `tests/test_eigen_penalty_dofs.py` holds every third
DOF of a coupled pencil and checks the reduced eigenvalues, the held DOFs and the mass
normalisation. It fails without the fix.

### SV-003

**Status:** Fixed, found 2026-12-10.

**Symptom.** A nonlinear buckling job (`[Buckling] nonlinear_buckling = true`) did not
run the model in its files. It was clamped at its first node whatever its supports said;
`num_increments`, `load_factors`, `continuation_method`, `arc_length_*`,
`imperfection_*` and `line_search*` (all in U13) were dropped without a warning; and
under load control every increment started again from zero displacement, so
`continuation_history.csv` showed a tip displacement of zero at every load.

**Evidence.** `NonlinearBucklingSimulationRunner` never gave its static runner the job's
`prescribed_displacement.txt`, and `ModifyGlobalSystem` clamps DOFs 0 to 5 when it has
none. The `[Buckling]` parser kept only six keys. The load-control step returned no
displacement, so the runner kept the one it started with. `jobs/job_smoke_buckling` with
`num_increments = 2` reported `increments_requested: 1`. Found building worked example
22. Issue [#195](https://github.com/samhughes-fea/1d-fem/issues/195).

**Fix.** The runner passes the job's prescribed displacements, the parser keeps the U13
keys (they win over the `[Nonlinear]` defaults), and the load-control step returns its
displacement. `tests/test_nonlinear_buckling_job_input.py` checks a column clamped at its
last node, the parsed keys, and that the path accumulates. The imperfect-column smoke
test put its mode-shape file in the job folder instead of the results; it only passed
because `imperfection_*` was dropped.

### SV-004

**Status:** Fixed, found 2026-12-10.

**Symptom.** Every eigen job with a `[Rotation]` block ended with
`Error in job ...: no blade vibration modes on this solve; run that analysis first`, after
writing `primary_results/rotation/` (Campbell table, modes, centrifugal state). The job left
a `logs/traceback.log` and skipped everything after the solve: stress files, layup
sensitivities, section-force checks, the performance log and the run manifest. Found while
building the composite variant of worked example 09.

**Evidence.** `_run_vibration_analysis` sends rotating jobs through
`_run_rotating_frame_vibration`, which returns the frequencies and modes without storing
them on the runner. `EigenSimulationRunner.run` then returns
`blade_vibration_modes(self)`, which finds `vibration_frequencies_hz` still `None` and
raises; `process_job` catches the error. Issue
[#201](https://github.com/samhughes-fea/1d-fem/issues/201).

**Fix.** The rotating branch stores the frequencies and modes on the runner, as the
still-beam branch does. `test_eigen_job_with_rotation` now also asserts that the job writes
no `traceback.log` and does write its run manifest; it failed before the fix.

### SV-005

**Status:** Fixed, found 2026-12-10.

**Symptom.** When a Newton increment fails to converge, the nonlinear static runner logs
`Stopping after failed Newton at load increment ...` as a warning, leaves the load loop and
writes that unconverged state to `U_global.csv` and the other results as if it were the
solution at the full load. Nothing in the results says that the load was not reached. With
worked example 20 (45-degree bend) and `[Newton] tolerance = 1e-8`, `norm_F_cond` stalls near
3e-8, the first increment fails, and every load level from 100 to 600 returns the same tip
position: the unconverged first increment at P = 50.

**Evidence.** Found while building worked example 20 (#190). The warning and the `break` are in
`simulation_runner/static/nonlinear_static_simulation.py`. Issue
[#191](https://github.com/samhughes-fea/1d-fem/issues/191).

**Workaround.** Example 20 reads `logs/newton_history.csv` itself and refuses such a job.

**Fix.** The runner keeps the last converged state. After a failed increment it goes back to
that state (the start state when no increment converged), rebuilds the tangent system there with
the external load scaled to its load factor, and writes it, so displacements, reactions and every
derived result belong to one equilibrium state. `primary_summary.csv` gains `result_status`
(`converged` or `partial`), `load_factor_reached` and `load_increments_requested`;
`logs/run_manifest.json` repeats them under `solver_status`; the log has a `PARTIAL RESULT`
error line. The job is not raised as failed, so the partial results stay readable (the nonlinear
transient runner already stops at its last converged step the same way); nonlinear buckling
prestress still refuses an unconverged run.

**Verification.** `tests/test_nonlinear_static_partial_result.py` makes the second of three
increments fail and checks that the written `U_global` is the first increment's exactly, at load
factor 1/3, marked partial in the summary, the manifest and the log; a converged run is marked
`converged` at load factor 1. The first test failed before the fix (the unconverged iterate was
written and no status existed). Fixed in PR [#290](https://github.com/samhughes-fea/1d-fem/pull/290).

### SV-006

**Status:** Fixed, found 2026-12-26.

**Symptom.** The slow test `test_nonlinear_timoshenko_shear_rule::test_slender_cantilever_matches_the_linear_element`
failed on main at 8e003ea: the nonlinear Timoshenko cantilever's tip deflection was 0. Its
only increment never converged, so since SV-005's fix the runner wrote the start state, marked
partial. Before that fix it wrote the last iterate, which was right.

**Evidence.** Round-off, not an inconsistent tangent. The test's section has `kappa = 1e6`, so
the shear stiffness per element is about 3e14 N/m, and its internal force carries a rounding
error of about eps k |u| ~ 4e-6 N. In `logs/newton_history.csv` the residual falls 1, 0.25,
1.7e-5 and then stalls between 1.7e-6 and 6e-6 for all 40 iterations, against a tolerance of
1.1e-9, while the correction sits at 1e-20 to 8e-20, about eps ||U||. With `kappa = 1e3` the
floor drops about 1000 times, to 3e-9. The tangent matches finite differences of the internal
force (`test_tangent_is_the_derivative_of_the_internal_force`). The nonlinear transient
runner already accepts such a stall; `solve_newton_equilibrium` had no such rule. Issue
[#298](https://github.com/samhughes-fea/1d-fem/issues/298).

**Fix.** `solve_newton_equilibrium` also accepts an increment when the Newton correction is at
round-off of the state (`||dU|| <= 100 eps ||U||`, `newton_step_at_round_off`) and the
condensed residual has stopped falling (at least half the previous iteration's). Such a
correction no longer changes `U`, so the residual left is the floor. The tolerances are
unchanged; the log says when an increment converged this way.

**Verification.** The slow cantilever test passes again (converged at iteration 5, the linear
element's tip within 1e-5). `tests/test_newton_round_off_floor.py` accepts a residual with a
rounding error a hundred times the tolerance, does not flag ordinary convergence, and does not
accept slow convergence with a tangent 1000 times too stiff; its first test failed before the
fix.

## Post-processing (PP)

### PP-001

**Status:** Fixed, found 2026-12-12.

**Symptom.** A static job with `ply_strength.txt` wrote `ply_failure.csv` with a header and
no rows for every curved element (a framed type with `precurvature.txt`), so a prebent
blade from `blade_beam_job` had no ply checks at all, and nothing was logged. Found while
building worked example 30 on the IEA 15 MW blade. Issue
[#228](https://github.com/samhughes-fea/1d-fem/issues/228).

**Evidence.** `write_ply_failure` checks each element at the `xi` of its cached
`gauss_data`. A curved element integrates a chain of straight sub-elements
(`framed_element._curved`) and returns an `ElementObject` with `gauss_data=[]`, so the loop
had no points. The wall-stress recovery itself handles curved elements (`local_state` maps
`xi` to the sub-element).

**Fix.** A curved element is checked at the Gauss points of each of its sub-elements,
mapped to the element's `xi` as `local_state` maps back.
`test_curved_elements_are_checked_at_their_sub_element_gauss_points` checks the points
and, on a gently curved cantilever, the exposures against a straight twin with one element
per sub-element (1 %). The Gauss-point strain, stress and energy files of curved elements
were still empty: PP-002.

### PP-002

**Status:** Fixed, found 2026-12-12.

**Symptom.** For a curved element (a framed type with `precurvature.txt`, so every element
of a prebent blade) the `secondary_results/gaussian` strain, stress and energy-density files
held only a header, and the Gauss-point and nodal section forces were `nan` or zero. Found
with PP-001 on the IEA 15 MW blade. Issue
[#229](https://github.com/samhughes-fea/1d-fem/issues/229).

**Evidence.** The results pipeline evaluates `B U_e` and `D B U_e` at the Gauss points cached
on each element's stiffness object. A curved element's object (`framed_element._curved`)
had `gauss_data=[]`: it integrates a chain of straight sub-elements and kept none of their
points.

**Fix.** `_Chain.gauss_data` gives the curved element the Gauss points of every
sub-element, each operator turned to act on the element's own DOFs (`B T_i Phi[g_i]`, as
`_rotate_gauss_data` does for a straight rotated element), `xi` mapped as `local_state`
maps back, and weight and Jacobian scaled so their product keeps the sub-element's length.
The sub-element's stiffness object is kept from the chain's set-up, so no second call is
made. PP-001's fallback in the ply checks is no longer needed and is removed.
`test_curved_gauss_point_section_forces_match_a_straight_twin` checks the Gauss-point
section forces of a gently curved cantilever against a straight twin with one element per
sub-element.

### PP-003

**Status:** Fixed in [#348](https://github.com/samhughes-fea/1d-fem/pull/348), found
2026-12-26. Affects 0.1.0 to 0.8.0.

**Symptom.** In thin-walled blade jobs (`blade_beam_job`), the derivatives in
`layup_sensitivity.csv` with respect to a skin or cap ply's thickness were wrong for the blade
being designed. On the test wing the compliance and tip-deflection derivatives were 11 to 20 %
too large. The derivatives of the section-force checks (`section_force_sensitivity.csv`, since
0.6.0) held the same surface. Ply angles, webs, 2D sections on the geometry kernel's mesh and
every analysis result were not affected. Issue
[#295](https://github.com/samhughes-fea/1d-fem/issues/295).

**Evidence.** A blade keeps its outer mould line, so a thicker skin or cap ply moves the
laminate's mid-plane inward by half the change. The derivative held the mid-plane, so the outer
face moved out instead. It was exact for the job as written, so the checks against re-solved
jobs with the same offset passed. #296 documented it as a limit in R21.

**Reproduce.** Write a thin-walled job with `blade_beam_job`, delete its
`[Laminate_Fixed_Surface]` block and ask for a skin or cap ply's `thickness` in
`layup_sensitivity.txt`: that is the old derivative. Compare it with the central difference of
two jobs whose layer extents are \(\pm h\) thicker, as
`test_blade_thickness_sensitivities_match_re_built_blades` does. That test needs public data
only (a NACA 0024 wing from the geometry kernel):
`python -m pytest tests/test_blade_beam_job.py -k re_built_blades`.

**Why the tests missed it.** The thickness checks re-solved a box whose laminates have no
offset, or a 2D blade mesh moved by its own node velocities. No test built a thin-walled blade
again with a thicker ply, so none asked what the blade keeps in place.

**Fix.** `laminate.txt` names the surface a laminate keeps (`[Laminate_Fixed_Surface]`),
`blade_beam_job` writes `top` for skins and caps, and both kinds of derivative follow it (the
section model's `LayupParameter.fixed_surface`, anisotropic-section-model 0.25).
`test_blade_thickness_sensitivities_match_re_built_blades` compares them with jobs built again
from thicker layers, within 1e-4. A blade job written before the fix has no such block: write
it again, or add the block by hand.

**What catches it now.** `test_blade_thickness_sensitivities_match_re_built_blades` (slow
tests: `main`, the nightly run and `full-ci`) for the values,
`test_blade_jobs_name_the_surface_each_laminate_keeps` (every pull request) for the block, and
`test_section_force_thickness_holds_the_surface_laminate_txt_names` (slow) for the
section-force checks.

**Similar code.** The section-force checks had the same fault and are fixed with it. 2D blade
jobs on the kernel's mesher (`section_mesher=section_solid_mesh`) keep the outer mould line and
never had it (their own fault at the trailing edge is PP-004). 2D blade jobs on the deprecated `section_mesh_from_cut` still have it for skins,
whose mid-line stays put in that mesh's node velocities; caps are right there. It is not fixed,
because that mesher is being removed: use the kernel's. Jobs with sections written by hand
keep the mid-plane unless `laminate.txt` names a surface, which is the documented default.

**What remains.** When the loft itself is built again with a thicker skin, the wall mid-lines
move and the webs shorten. The derivative does not include that: the skin's derivatives are 2
to 5 % too small there (R21, "What a thickness holds"). Caps and webs agree.
### PP-004

**Status:** Open, a known limit until a fixed geometry kernel is pinned (planned for 0.9.21);
found 2026-12-29. Affects 0.8.0 and later, in 2D blade jobs on the kernel's mesher
(`blade_beam_job(kind="2d", section_mesher=section_solid_mesh)`).

**Symptom.** The derivatives with respect to a skin ply's thickness, in `layup_sensitivity.csv`
and in the section-force checks' sensitivities, are wrong when the skins press together at the trailing
edge. 0.8.0 gives no warning. Against sections built again with a skin 0.01 mm thicker and
thinner (chord 1 m, 8 mm caps, 2 mm webs, 10 mm elements; the tip columns are a 2 m cantilever):

| Section, skin | Flapwise shear stiffness | GJ | Tip deflection | Tip twist |
|---|---|---|---|---|
| NACA 0024, 3 mm | -0.6 % | -0.9 % | -1.4 % | -2.3 % |
| NACA 0024, 9 mm | -2.0 % | -2.2 % | not run | not run |
| NACA 0012, 9 mm | -7.3 % | -5.7 % | +18 % | -18 % |

Thicker skins on thinner sections are worse. Stiffness, stresses and every other analysis
result are right, and so are ply-angle derivatives. Caps and webs agree with re-built sections.
Thin-walled jobs and meshes made from walls (`[Section_Mesh_2D]`) do not use these velocities.
No example or stored result uses such a derivative. Issue [#357](https://github.com/samhughes-fea/1d-fem/issues/357).

**Evidence.** The derivative moves the mesh at its node velocities. Where the skins meet, the
kernel's mesher squeezes both stacks into the space there is, and its thickness velocities hold
that squeeze fixed while the ply thickens. With the velocities of the re-built mesh used aft of
90 % chord only, the errors of the table's stiffnesses fall below 0.1 %. The cause is in
implicit-geometry-kernel (its bug BG-274).

**Reproduce.** `python -m pytest --runxfail tests/test_blade_beam_job.py -k matches_a_re_built_section`,
a NACA 0012 section with 9 mm skins, made up and public.

**Workaround.** Build the section again for the changed skin thickness and take the difference
of the two jobs, instead of using the derivative.

**Why the tests missed it.** The 2D blade tests compared the derivative with meshes moved at the
same node velocities, so a wrong velocity was on both sides.

**What catches it now.** Both sensitivity writers warn, naming the plies and sections, when a
thickness is asked for on a ply whose wall is pressed against another
(`warn_pressed_thickness`); no number changes. `test_pressed_skins_warn_of_their_thickness_derivative`
checks the warning and `test_kernel_mesh_skin_thickness_matches_a_re_built_section` builds the
section again. It is a strict expected failure on a kernel without the fix (its PR 754, which
adds `SectionSolidMesh.node_wedge_scale`), and an ordinary test on one with it, so the kernel's
consumer check runs it against the fix. When a fixed kernel is pinned, remove the mark and the
warning and close this entry.

**Similar code.** The section model's deprecated `section_mesh_from_cut` presses the skins
together in the same way. Its derivatives there were not compared with re-built sections, and it
gives the same warning.

**Fix.** None here: it belongs to the kernel.

### PP-005

**Status:** Fixed, found 2026-12-29, by the section model project. In 0.1.0 to 0.8.0.

**Symptom.** On a beam of GBT elements (`LinearGBTBeamElement3D`,
`CorotationalGBTBeamElement3D`) whose thin-walled section is not the same on every element,
`wall_stresses.csv` and `ply_failure.csv` were wrong, with no message. Displacements,
frequencies and buckling loads were right. Issue
[#380](https://github.com/samhughes-fea/1d-fem/issues/380).

**Evidence.** A uniform box beam (200 x 100 mm, 3 mm walls, 1.2 m, 8 elements, 2 modes) has
its one cross-section written twice, the second time with the points in the opposite order.
With either section on every element the mid-wall axial stresses agree to 1e-15. With the two
in turn, still the same beam, the displacements agreed to 1e-16 but the stresses were off by up
to 9 % of the largest one, and on the same section without its fourth wall, a channel, by 110 %.
Neighbouring elements share the amplitudes of their sections' fields,
so `align_gbt_sections` turns each section's fields to continue its neighbour's, and the solved
amplitudes belong to the turned fields. `element_recovery.element_wall_field` multiplied them by
the strain map of the section's own fields. A mode's sign carries no meaning, so the stresses
depended on how each section's eigen-solution came out.

**Effect on stored results.** Only the GBT flange stresses at 81 mm of the two tapered boxes in
`validation/short_cantilever_modes`. For `torque_tapered`, against the solid's 31.6 MPa at the
flange edge:

| Model | Stored | Before the fix, section model 0.25.0 | With the fix |
|---|---|---|---|
| `gbt_m0` | -88 % | -112.2 % | -112.1 % |
| `gbt_m4` | -41 % | -101.5 % | -100.8 % |
| `gbt_m8` | +37 % | -102.7 % | -101.1 % |
| `gbt_m8_s8` | -101.1 % | -101.7 % | -101.4 % |

The +37 % was chance. Sections that do not change shape inside an element leave out the
distortion a taper brings, so this model misses the stress altogether (R4, "Sections that
change shape"). `flap_shear_tapered` moves by 0.1 % of the solid's stress or less. The stored
values are not rewritten here
([#377](https://github.com/samhughes-fea/1d-fem/issues/377)).

**Why the tests missed it.** The GBT stress tests use one section along the beam, where nothing
is turned. The tests with changing sections check displacements and the turned matrices.
The one comparison of stresses on a tapered GBT beam is the stored one above, which no test
reruns.

**Similar code.** Checked: ply failure takes its stresses from the same function and had the
fault. Wall loads (`wall_load.txt`) are turned with the section, and so are the matrices behind
the buckling prestress and the Brazier terms. Layup sensitivities build the modes afresh too, but
refuse GBT beams with more than one section. GBT elements on 2D sections and elements that
change shape (`[Section_Taper_GBT]`) refuse stress recovery. Mode-basis elements hold the turned
fields themselves and are right. No plot draws GBT fields from the amplitudes.
The wall stresses of a section padded with a missing warping field (EL-002) had the
fault as well, and dropped the padded field before turning back.

**Fix.** The job keeps each element's turns (`section_job.GBT_TURN_KEY`), and the recovery turns
the amplitudes back to the section's own fields before it uses them.
`tests/test_gbt_turned_wall_stresses.py` checks a box and a channel written in both orders
against the beam with one section (1e-9 of the largest stress, for round-off; 1e-13 measured),
and that mode-basis stresses do not depend on the turn.

### PP-006

**Status:** Fixed, found 2026-12-29 while looking for the mistake of EL-010 in other code
([#389](https://github.com/samhughes-fea/1d-fem/issues/389)).

**Affected.** Every element that takes tilted elements, linear and nonlinear, in 0.1.0 to 0.8.0, on the
meshes of EL-010: the positions in `gauss_points.csv`, `wall_stresses.csv` and `ply_failure.csv`, the
extreme-fibre profile's positions and arc length, and the element a stress station is looked up in. Example
15, a space truss, has such a mesh, but reads no positions; no other example, validation case, stored
result or committed job has one.

**Symptom.** The points of an element along X are spread over the global `x` of its second node: the
element from 96 to 120 was reported from 96 to 216. A stress asked for at a position (`stress_stations.txt`) can
come from the wrong element or the wrong point of it. The stresses of a given Gauss point are right.

**Cause.** `stations.axis_point` read the length as node 2's `x`, as in EL-010.

**Fix.** That of EL-010.

**Reproduce, and the check that now catches it.** `tests/test_rigid_motion_of_the_model.py` (numerics):
Gauss point positions against the straight lines between the nodes, and wall stresses at a station.

**Why the tests missed it.** They read positions on straight beams or on meshes with every element
tilted or curved.

### PP-007

**Status:** Fixed (this entry's fix; the corotational beams' part in [#460](https://github.com/samhughes-fea/1d-fem/pull/460)), found 2026-12-30 while comparing stored jobs for EL-016
([#451](https://github.com/samhughes-fea/1d-fem/issues/451)).

**Affected.** Nonlinear static jobs in 0.1.0 to 0.8.0 (0.1.0 and 0.8.0 run with two elements), and nonlinear
transient jobs with secondary results switched on, by reading the code: the strains, stresses
and energies under `secondary_results/gaussian` and `nodal`, their summary, and all of `tertiary_results`. The six
beams run all do it (total Lagrangian Euler–Bernoulli and Timoshenko, updated Lagrangian Euler–Bernoulli,
corotational Euler–Bernoulli and Timoshenko, unshearable GEBT), and the step does not depend on the element.
Displacements are right. So are the wall stresses of corotational beams (run on a Benscoter tube at 0.01 and 0.24 rad);
their section stresses and ply failure take the same local deformation, by reading the code. Other nonlinear
beams write none of these three.

**Symptom.** An axial force that is not there. On a slender cantilever (side/length 0.01) under a dead tip force `P`
the last of 16 elements reports -299 `P` at a tip rotation of 0.01 rad, where the force is 0.01 `P`, and -12500 `P` at 0.46
rad, where it is 0.45 `P`. The shear force of shear-deformable beams goes wrong too (-615 `P` there, corotational Timoshenko),
and so do stresses and energies. Bending moments stay close on the corotational beams.

**Cause.** `SecondaryResultsOrchestrator.compute_gaussian_results` multiplies the undeformed `B` by the total
displacements. A rotation `t` shortens the beam along its old axis by `t^2/2` of its length, which the linear strain
counts as compression.

**Reproduce.** `tests/test_nonlinear_section_forces.py`.

**Why the tests missed it.** The tests of nonlinear jobs check displacements. R8 said the strain "may" be the
linearised one, but nothing compared the reported forces with equilibrium.

**Similar code.** Linear static jobs use the same step, rightly. The wall and ply results of nonlinear jobs go through
`framed_element.local_state`, which takes the rigid rotation out.

The wall and ply results still leave out the mean quadratic strain `t^2/24` of an element that bends by `t` within
itself. That is at most about 2 % of the bending strain on a mesh inside the element-length rule of EL-013, and falls with
the square of the element length.

**What catches it now.** `tests/test_corotational_section_forces.py` compares every section force of the corotational
beams with equilibrium of the deformed beam (straight, turned and curved), and their energy with the work of the load.
`tests/test_nonlinear_section_forces.py` compares the axial force, moment, shear force and energy of the ten other
nonlinear beams with equilibrium and the work of the load. Linear,
modal and harmonic jobs of the same elements are right and stay as they were.

**Fix.** The corotational beams give their own strains at the converged state ([R10](../r/R10_corotational.md), section
"Section forces"). On the cantilever above, at the last of 16 elements and as multiples of `P`:

| Beam and tip rotation | Axial force before | After | Equilibrium | Shear before | After |
|---|---|---|---|---|---|
| Corotational Timoshenko, 0.01 rad | -299 | 0.00998 | 0.0100 | 0.68 | 1.00 |
| Corotational Timoshenko, 0.235 rad | -6847 | 0.232 | 0.232 | -171 | 0.973 |
| Corotational Euler–Bernoulli, 0.235 rad | -6855 | 0.233 | 0.233 | none reported | none reported |

The strain energy at 0.235 rad was 500 times too large. Displacements and linear jobs do not move.

The other nonlinear beams give the strain their own internal force works with ([R8](../r/R8_total_lagrangian.md),
section "Nonlinear static results"): the total Lagrangian beams the cached linear strain plus the nonlinear part of their
Green–Lagrange strain (the Timoshenko shear on its reduced rule), the updated Lagrangian beams the strains of all their
steps, each on its own step's chord, and the GEBT beam `B` on its deformational displacements. On the test's cantilever
(8 elements, 2 steps, tip rotation 0.01 rad), the largest axial force as a multiple of `P`; equilibrium allows 0.0100:

| Beam | Before | After |
|---|---|---|
| Total Lagrangian Euler–Bernoulli | 297 | 0 (the force along the old axis, von Kármán) |
| Total Lagrangian Timoshenko, and the geometrically exact shear-deformable beam | 295 | 0.00992 |
| Total Lagrangian Reddy, Levinson | 295 | 0.00997 |
| Updated Lagrangian Euler–Bernoulli, Timoshenko, Reddy, Levinson | 148 | 0.00496 |
| Unshearable GEBT | 297 | 0.00995 |

The updated Lagrangian beams lag by the turn of their last step, as their carried forces do: `P sin(0.01) (1 - 1/n)` after
`n` steps (0.0087 after 8). With `B` of the chord after the last step, not of each step's own, their shear came out 35 %
low; that version was not merged. The total Lagrangian Reddy and Levinson beams' shear at a point is the difference of
two strains of the size of the rotation squared: 6 % off at 0.01 rad on this beam and several times the force at 0.1 rad.
That is their theory's limit, not this step's; jobs with them now warn of their shear. A state other than an updated
Lagrangian beam's last reference (a snapshot of a transient job before its last step) and `CorotationalBeamElement3D` still
get `B U`, and the job warns naming the elements.

### PP-008

**Status:** Fixed, found 2026-12-31 in a search for new faults
([#468](https://github.com/samhughes-fea/1d-fem/issues/468)).

**Affected.** Nonlinear static jobs in 0.1.0 to 0.8.0 (the same lines are in every tag), every element: the reactions
`primary_results/global/R_global.csv`, the elemental `reaction_force` files, `R_residual.csv` and the `R` columns of
`primary_summary.csv`. Displacements, section forces, stresses and ply checks do not use them. Linear static jobs,
P-delta jobs and nonlinear transient jobs are right or write none.

**Symptom.** The reactions are not in equilibrium with the load. A 2 m steel cantilever under a 500 N tip load (tip
deflection 0.4 % of the span) has an axial root reaction of -70 N (total Lagrangian Euler–Bernoulli), -69 N
(corotational Timoshenko) or -53 N (unshearable GEBT), where statics gives 0. The error grows with the rotation.

**Cause.** `PrimaryResultsOrchestrator` takes the reaction as `K U - F`. The nonlinear runner hands it the converged
tangent as `K`, and `K_T U` is not the internal force of a nonlinear state.

**Reproduce.** `tests/test_nonlinear_static_reactions.py`.

**Why the tests missed it.** No test of a nonlinear job read its reactions.

**Similar code.** The linear static runner's `K U - F` is its internal force. P-delta jobs (`second_order`) solve
`(K + K_sigma) U = F`, whose reaction that is. The nonlinear transient runner writes no reactions. The Newton loop
itself takes the residual from the internal force and was right.

**What catches it now.** `tests/test_nonlinear_static_reactions.py` asks the root reactions of the cantilever above to
balance the tip load (force, and for the corotational and GEBT beams the moment about the deformed tip), and those of a
corotational cantilever under a line load in all six components to balance its resultant, each to 1e-6 of the load. All
four fail before the fix.

**Fix.** The nonlinear runner takes the reactions and residual from the internal force at the written state,
`F_int(U) - F_ext` with the follower loads at `U` included, in the linear runner's signs. On the cantilever above the
axial reaction is now 0 to 1e-6 N on all three beams. The updated Lagrangian beams' reactions are off by the lag of their
carried forces (PP-007): 0.18 N axial for the Timoshenko beam there. No example or stored result keeps reactions.

## Packaging (PK)

### PK-001

**Status:** Fixed, found 2026-12-03.

**Symptom.** A consumer that locks anisotropic-section-model, laminate-constitutive-model
or implicit-geometry-kernel by commit cannot install `onedfem[sections]` or
`onedfem[geometry]` beside them: pip refuses two different direct URLs for one package.

**Evidence.** The extras in `pyproject.toml` name the siblings by tag
(`@v0.12.0`, `@v0.5.0`, `@v0.9.7`); installing a commit-pinned
anisotropic-section-model with `onedfem[sections]` from `main` fails with
"Cannot install ... because these package versions have conflicting dependencies".
Installs without the extras are not affected. Issue
[#106](https://github.com/samhughes-fea/1d-fem/issues/106).

Since the section provider became a core dependency the core install had the same
conflict: a pin of anisotropic-section-model v0.21.0 beside laminate-constitutive-model v0.8.0
could not be installed at all, because ASM 0.20.0 and later require laminate-constitutive-model
0.9.0 or later, and an orchestrator pinning the kernel at v0.9.11 could not take
`onedfem[geometry]` at v0.9.9.

**Fix.** `pyproject.toml` declares each suite package by range (floor: the release that
brought what 1d-fem uses; cap: the next minor that may break it) and no direct URL;
`requirements/sections.txt` and `requirements/geometry.txt` keep the exact tags CI and a
development install use, installed before onedfem (CI `setup`, README, CONTRIBUTING). The
runtime check in `onedfem.sections` stays the gate on the section contract.
`tests/test_dependency_ranges.py` fails on any direct URL in `pyproject.toml`, on a suite
package without a floor and a cap, and on a tag in `requirements/` outside its range; it
failed before the fix.

## Examples (EX)

### EX-001

**Status:** Fixed, found 2026-12-09.

**Symptom.** `examples/thin_walled/03_ply_failure` gives first-ply-failure factors 4 to 13 %
above the ones its README states; the README's "Tsai-Wu differs by 10 %" is now 22 %.

**Evidence.** Re-run on main at dbb3015 (ASM 0.18.0, LCM 0.7.0): Tsai-Wu 5.37 (README 4.75),
Hashin 6.17 (5.69), Puck 5.77 (5.33) on thin walls, and 4.41 (4.26), 6.17 (5.59), 5.72 (5.24)
on 2D sections. The parent of #166 with the old pins gives the same numbers, so a change
between 3 November and #166 moved them. Issue
[#168](https://github.com/samhughes-fea/1d-fem/issues/168).

**Cause.** #113 (4 December), which recovers the two-node Timoshenko element's shear on the
reduced rule, as its stiffness sees it. Before it, the Gauss points carried the spurious
linear part of the shear strain, which raised the web shear. The example at #113's parent
(67cec59) gives the README's numbers and at #113 (8a84b03) today's, with the same pins. The
new numbers are the right ones; the README was not regenerated.

**Fix.** The example is regenerated, its README table and comparison updated, and it gains an
independent reference: a hand calculation of the worst ply (thin-walled shear flows and
classical laminate theory) that agrees with 1d-fem within 1.2 % for maximum stress, Tsai-Wu
and Hashin. The drift in 09 and 10's `summary.json` is refreshed with it.

### EX-002

**Status:** Fixed, found 2026-12-09.

**Symptom.** With the blade database cloned to `private_data/`, the blade example, the IEA 15 MW
section validation and their tests still skipped as if the data were missing.

**Evidence.** `examples/iea15mw/private_data.py` read the hard-coded path
`iea15/derived/sections/precomp/precomp_sections.json`; the database's `catalogue.yaml` keeps
blade `iea15` under `wind/iea15/`.

**Fix.** `examples/_shared/private_data.py` looks a blade up by its catalogue key
(`catalogue_input("iea15", "precomp_sections")`), so the path comes from the catalogue.
Verified by running the blade example against a checkout laid out as the catalogue says.
Issue [#167](https://github.com/samhughes-fea/1d-fem/issues/167).

### EX-003

**Status:** Fixed, found 2026-12-09.

**Symptom.** `examples/blade/11_blade_section_2d/run.py` stopped in `cap_check` with
`AttributeError: 'MaterialCard' object has no attribute 'E1'`.

**Evidence.** laminate-constitutive-model 0.7.0 (pinned by #166) keeps a card's elastic
constants on `MaterialCard.elastic`. The example went unrun because of
[EX-002](#ex-002), and its test skips without the blade database.

**Fix.** The cap check reads `material.elastic.E1`, as `examples/_shared/thin_walled_jobs.py`
does. Verified by running the example against the blade database: it completes, and
`tests/test_blade_examples.py`'s cap check holds. Its numbers had drifted a little from the
ones then committed, the cap stress difference among them; that is left to
[#168](https://github.com/samhughes-fea/1d-fem/issues/168) with the other stale examples.

### EX-004

**Status:** Fixed, found 2026-12-11.

**Symptom.** `validation/iea15mw_sections/prism.py`'s `section_stiffness` and
`make_interlaminar_reference.py` ran CalculiX on every core. On the short box section, two
4-thread `section_stiffness` runs of the same deck agreed in EA, GJ, GA flap and EI edge but
differed in GA edge by 5 % and in EI flap by a factor of 3.2.

**Evidence.** CalculiX 2.21's multithreaded SPOOLES. Single-threaded runs of the same deck are
identical and match the good multithreaded run. On the short-cantilever torque prism
(`validation/short_cantilever_modes`) the warping amplitude moved by up to ten times between
multithreaded runs, while one thread agreed with `SOLVER=ITERATIVE CHOLESKY` within 0.4 %.

**Fix.** `prism.ccx_env()` sets `OMP_NUM_THREADS` and `CCX_NPROC_EQUATION_SOLVER` to 1, and
every prism run in `validation/iea15mw_sections` and `validation/short_cantilever_modes` uses
it. `tests/test_short_cantilever_modes.py` checks that `section_stiffness` hands ccx one thread.
The IEA 15 MW prism references were made multithreaded, and still need a single-threaded rerun
with the blade database. Their root station matches the 2D section. The two-chord outboard
prism's higher torsion and edge shear stiffness is put down to end restraint, an effect
`verification/blade_section_prism` shows on a public section, run on one thread.

### EX-005

**Status:** Fixed, found 2026-12-09.

**Symptom.** Run against the blade database, `11_blade_section_2d` no longer gave the numbers
its README quoted: the cap stress difference and the largest interlaminar shear moved a
little, and a sandwich core's largest τxn a lot. Two tests in
`tests/test_iea15mw_validation.py` failed with the database found, each past its bound:
`test_seventy_percent_span_2d_carbon` (the ratio of the 2D to the thin-walled carbon) and
`test_max_chord_2d_section_meshes_and_matches_thin_walled` (GJ). Both failed the same way on
`main` with the data at the old path, so the lookup fix of [EX-002](#ex-002) did not cause them.

**Evidence.** Reported in [#168](https://github.com/samhughes-fea/1d-fem/issues/168) on
2026-12-09 alongside [EX-001](#ex-001). These cases skip in CI without the private blade
database, so they have not been re-run since. EX-001 fixed the `03_ply_failure` part of that
issue and refreshed 09 and 10; this entry is what the issue still holds open.

**Cause.** The section model's own mesher, which moves a cap's edge to a web's far face and
stops short of a sharp trailing point. How its numbers came to drift past the bounds was not
traced; that mesher is deprecated and these cases no longer use it.

**Fix.** The example and the validation use the geometry kernel's mesh of the cut's own
material (#286). Its caps end on the webs' inner faces, so they hold less carbon than the
thin-walled caps where they held more, and the bounds on the cap's carbon and stress changed
sign with that. The bounds with the carbon matched are the old ones, and pass. The interlaminar
shear agrees with a new CalculiX prism of the same mesh, inside the example's bound. The
committed numbers are gone since #285. The two tests' checks now run on public sections in
`tests/test_blade_section_models.py`, in CI, so they can no longer go stale unseen.

### EX-006

**Status:** Fixed, found 2026-12-29 in a review of the code.

**Affected.** `examples/_shared/windio_blade.binder`, used by examples 29 and 30, from #225
(2026-12-12) to now, so 0.8.0 too. The package code (`src/onedfem`) is not affected.

**Symptom.** A wall segment that no windIO layer reaches comes from the section model's
`segment_laminates` with its wall label (`shear_web_0`, `skin_...`) and the kernel's wall
thickness. The binder gave a web segment one ply of the web's skin layer (`web0_skinLE`) and a
skin segment one ply of the outer skin layer (`Shell_skin`), each at that whole thickness. A
sandwich web became one solid glass laminate. With the kernel's web thickness counting only the
skins, as it does on 0.9.19, the core is lost; once the kernel counts the core in it (its
BG-275), the web becomes solid glass the full sandwich thick, far too stiff.

**Effect on results.** None found on the current pins (kernel 0.9.19): on the blade examples
29 and 30 use, no segment of any cut is outside every layer, so the binder never took a stand-in
and their `stand_ins` record was empty. On kernels before 0.9.19 the kernel built such walls
in three short span ranges (implicit-geometry-kernel#281), and there it gave them the wrong
stiffness. Which results that moved on those older pins: not known yet.

**Reproduce.** Public: `tests/test_windio_blade_binder.py` asks the binder, with a ply book
made from a made-up windIO blade (a foam-cored web, a glass skin), for a web segment no layer
reaches (`("shear_web_0",)`, 30 mm, the sandwich's thickness). The old binder returns a 30 mm
laminate of the web's skin glass, more than ten times as stiff in plane as the sandwich.

**Cause.** The stand-in was a stop-gap for kernel walls that no layer reached
(implicit-geometry-kernel#281). It took the ply's material from a guess and its thickness from
the kernel's wall, which describes the outline and not the layup, and nothing compared the
result with what the blade file says about that wall.

**Fix.** The binder takes every ply from the blade file: a segment's laminate is the windIO
layers the kernel places on it, at the file's thicknesses (a web its skin, filler and skin
layers). A segment that no layer reaches is a `ValueError` that names its wall labels and its
span; any other key the book lacks stays a `KeyError`. The skin stand-in had the same fault
(one ply of the outer skin at the kernel's skin thickness, losing any core or cap) and is
removed with it. The examples no longer write a `stand_ins` record. Re-run on the current pins,
examples 29 and 30 give the same results as before the fix, as no stand-in was taken.

**Why the tests missed it.** No test called the binder: it lives in the examples, and the two
examples that use it need the private blade database, so they skip in CI. The section model's
thickness check compares a laminate with the thickness it was asked for, which the stand-in
matched by construction. The stand-in was documented as intended, so no review looked at its
stiffness.

**Similar code.** The skin branch of the same binder, fixed here. No other `laminate_for` in the
package, the examples or the validation gives a guessed ply: the package passes the caller's
`laminate_for` through, and the tests that bind by wall label (`tests/test_blade_beam_job.py`)
give each label its own declared laminate on purpose. The strength stand-in of example 30 (the
carbon's transverse and shear strengths taken from glass) is a stated modelling choice on
strengths, not a thickness, and is listed in its `summary.json`.

**Check that now catches it.** `tests/test_windio_blade_binder.py` (numerics, a made-up windIO
blade, runs in CI): a web stacks the file's three layers, and a web, skin or capped skin no
layer reaches raises. It fails on the old binder.

### EX-007

**Status:** Fixed, found 2026-12-29 in a review of the code.

**Affected.** `examples/_shared/windio_blade.blade`, used by examples 29 and 30, from #259
(2026-12-18, geometry kernel 0.9.15) to now, so 0.8.0 too. The package code is not affected.

**Symptom.** `blade()` calls `blade_from_windio(doc)` with no trailing edge, so since the
kernel's 0.9.15 it lofts the default medial edge. The changelog of #259 says the tests and
examples pass `trailing_edge="pinch"`; #259 named it in `_shared/iea15mw_stations.py` only.
On a medial edge a layered job (`layers_for`, `laminate_for`) leaves out the trailing-edge
bond and keeps the pressed skins at full thickness ([JI-002](#ji-002), [#362](https://github.com/samhughes-fea/1d-fem/issues/362)).

**Effect on results.** Examples 29 and 30 rerun with the pinched edge on the current pins:
the section stiffness and mass move only at the few stations where the edge closes, most near
the root transition and at the tip, and most in torsion; the blade mass and frequencies barely
move, and example 30's worst plies and section forces do not change. Their results are not stored in this repository (#285).

**Reproduce.** `blade_from_windio(doc).trailing_edge` is `"medial"`
for any windIO document on kernel 0.9.15 or later.
`tests/test_windio_blade_edge.py`
checks what `blade()` asks for.

**Fix.** `blade()` passes `trailing_edge="pinch"`, the edge the examples were written for, on
which a layered job and a job by wall label give the same section. The examples' READMEs say so.

**Why the tests missed it.** The examples need the private blade database and skip in CI, and
no test looked at what `blade()` asks the kernel for. #259 searched the tests and the station
helper for kernel calls, not the windIO helper.

**Similar code.** `_shared/iea15mw_stations.py` names the edge (#259). The package code lofts
nothing. The validation and the other blade examples build their blades from that helper.

**Check that now catches it.** `tests/test_windio_blade_edge.py` (numerics, runs in CI) records
the arguments `blade()` gives the kernel and fails unless the edge is `"pinch"`.

### EX-008

**Status:** Fixed, found 2026-12-26 on a rerun of the harness, cause found 2026-12-29.

**Affected.** `validation/short_cantilever_modes` (`beams.py`, `taper.py`), from #213 (2026-12-11)
to now, so the 0.8.0 source tree has it. The package code is not affected.

**Symptom.** For the CFRP box under torque (`torque_cfrp`), model `gbt_m8_s8`, a rerun gave a
warping amplitude at L/4 about 95 times the stored one. Tip twist did not move.

**Effect on results.** Only the harness's warping amplitudes and what it derives from the modes'
warping shapes. The displacements, stresses and frequencies of the job were right. The stored
value has the right sign. On the tapered box the tip warping amplitude of `gbt_m8_s8` also
changed by 0.3 % with the number of threads.

**Reproduce.** `test_warping_amplitude_does_not_depend_on_the_sign_of_a_mode` in
`tests/test_short_cantilever_modes.py` flips the sign of the torsion warping mode in the
harness's own solution. The harness before the fix then gives about 100 times the solid's amplitude, with the other sign.

**Cause.** The harness solved the section's modes a second time to turn the job's mode amplitudes
into displacements, on a section built in memory; the job had read its section from text. A
mode's sign is arbitrary. The section model makes the largest entry positive, but on a symmetric
section an antisymmetric mode has two largest entries, equal and opposite, and round-off
picks one. When the two solutions disagreed on the torsion warping mode, its part was
subtracted instead of added. It is not a mix of nearly equal eigenvalues, as the issue supposed.

**Fix.** Equal sections share one solution of the modes in the harness (`share_thin_modes`), so
the job and the displacement map use the same basis. Today's results do not depend on it beyond
round-off, except the 0.3 % above, which is now the same with 1 and 2 threads.

**Why the tests missed it.** The tests checked the twist, the distortion and the stresses. None
compared the warping amplitude of a laminated box with the solid, and the sign depends on the machine's linear algebra.

**Similar code.** The harness's 2D-solid modes already shared one solution.
`validation/nonlinear_solid_box/run.py` and `examples/buckling/06_gbt_buckling` also solve the
modes apart from their jobs and have modes with such ties. In the first a wrong sign would fail
its flattening test (slow, runs in full CI). In the second it could change the drawn shape and
the shares of the mode classes, not the buckling stress; no test covers that. In the package, stress
recovery builds the modes again from the job's own section object: 60 repeats, with 1 and with 4
threads, gave the same bits, so no wrong stress is known.

**Check that now catches it.** The test above (code to code, the CalculiX C3D20 solid): the
amplitude at L/4 within 10 % of the solid's, as the model's own error is 6 %, and the job and the harness must
share one solution. It fails on the old harness.

### EX-009

**Status:** Open, found 2026-12-29 with SC-007 ([#416](https://github.com/samhughes-fea/1d-fem/issues/416)). In every release with the example.

**Symptom.** Example 17 compares the untwist of a pretwisted 1.1 x 0.32 strip under tension with
`rosen_untwist`, whose coupling `E k I_p` is the formula of `with_pretwist` itself. Both are wrong on
this section (SC-007), so the check passes at -0.01455 rad. With `E k (I_p - J_t)` the same two
equations give -0.01076 rad, and with the twist-squared term right as well -0.01088 rad. The 2D section solved
with its twist gives -0.01086 rad (numerics), so the stored value is 34 % too large.

**Why the check missed it.** It compared the code with its own formula, as the example's README said,
and named a published source. Whether Rosen (1980) limits the formula to thin strips is not known yet:
the paper was not at hand, so it is no source for `E k I_p` on a thick section.

**Similar code.** `test_pretwisted_strip_untwists_under_tension` has the same reference, on a 25:1 strip where it holds.

**Fix.** Not done. A reference of the example's own, from a 2D section solved with its twist, when the
section model's fix is pinned. The stored value moves.

### EX-010

**Status:** Fixed on `main`, found 2026-12-30 when example 30 was run again after the JI-007 fix. It
affected every release with example 30. It is a fault of the example's check, not of the solver.

**Symptom.** Example 30 checks the flap and edge shear at an element's centre with the mean of the
two Gauss points either side of mid-span, and sets that beside the statics resolved in one frame:
the sub-element just before the centre. The two Gauss points lie in two sub-elements whose frames
the element's pretwist turns apart, and in the section frame the edge shear steps from one
sub-element to the next as part of the flap shear turns into it. So the check differs from the
statics by about half a sub-element's pretwist turn times the flap shear, and the difference
changes sign with the pretwist. The beam's shear at each Gauss point is right. Made-up check: a box
cantilever 2 m long, four Timoshenko elements, a pretwist of 0.2 rad/m, and a tip load of 1 kN edge
and 10 kN flap in fixed axes. At the first element's centre:

| | edge shear |
|---|---:|
| beam, mean of the two Gauss points | 999.98 N |
| statics at the same two points, each in its own frame | 999.98 N |
| statics in one frame (the example's check), pretwist +0.2 rad/m | 937.48 N |
| the same, pretwist -0.2 rad/m | 1062.48 N |

**Reproduce.** The made-up cantilever above, with `examples/blade/30_iea15_blade_ply_failure/run.py`'s
`statics` and `sampled` applied to its Gauss-point section forces.

**Why the check missed it.** The README says a linear Timoshenko element's shear is constant along
it. That holds in fixed axes, not in the frames of a pretwisted element's sub-elements. On the blade
the check passed before JI-007 (#420) turned the pretwist of nose-down blades, and failed after,
since the error changes sign with the pretwist. The moment checks use two Gauss points of one
sub-element, in one frame, and are right.

**Similar code.** No other example or validation case compares Gauss-point forces with statics on a
pretwisted beam. `tests/test_bar_rotated.py` has statics of its own on untwisted bars.

**What catches it now.** `tests/test_ex30_shear_frames.py` gives each Gauss point of the made-up
cantilever above the exact statics in its own frame and asks the example's `sampled` to match them
to round-off, with the pretwist of either sign. It reads no blade data. Before the fix it was 6 % off.

**Fix.** The shear is compared with the mean of the statics at the same two Gauss points, each in its
own sub-element's frame, and the README is corrected. Only the example's hand values for shear change;
the tolerance stays, and no solver result, stored result or test value moves. The example's root
edge-shear check passes again, before and after JI-007.
Issue [#457](https://github.com/samhughes-fea/1d-fem/issues/457).

## Job input (JI)

### JI-001

**Status:** Open, found 2026-12-29. Affects no released combination: it starts when the pinned
section model has `MidlineGeometry.touching` (its PR 550, not released yet; 0.25.0 has not).

**Symptom.** Where a blade's skins touch at the trailing edge, that section model lets shear flow
cross between them. A thin-walled job of `blade_beam_job` loses what it needs for that, with no
warning, so the job's sections are softer than the cut's. Section read back from the job against
the cut's own, with the head of that PR (NACA 0012, chord 1 m, 8 mm caps, 2 mm webs):

| Trailing edge, skin | Edgewise shear | Flapwise shear | GJ |
|---|---|---|---|
| medial, pressed skins, 9 mm | -0.3 % | -1.4 % | -2.7 % |
| pinched, 3 mm | -0.9 % | -0.1 % | -0.5 % |
| blunt base, pinched, 3 mm | -0.9 % | -0.1 % | -0.5 % |

EA and both EI move by less than 0.05 %. With section model 0.25.0 the two sections are equal to
round-off. Issue [#363](https://github.com/samhughes-fea/1d-fem/issues/363).

**Evidence.** `MidlineGeometry.touching` is left out where the job's sections are renumbered
(`blade_beam_job`), in `_layered_from_cut`, and in `section_geometry.txt`, which has no place for
it. Rebuilding the section with it gives the cut's stiffness exactly.

**Reproduce.** With such a section model, write a job from a blade with a closed trailing edge and
compare `job.sections[1].section.touching` with that of the section
`parse_section_geometry_file` reads: the second is `None`.

**Why the tests missed it.** The pinned section model has nothing to lose yet.

**Similar code.** Scripts that rebuild `MidlineGeometry` from points and walls
(`examples/_shared/thin_walled_jobs.py`) would lose it too, for a section taken from a cut. Theirs
are written by hand. JI-002 is in the same function.

**Fix.** Not made yet. Three optional blocks in `section_geometry.txt`, for the edges, the bond
walls and the thickness pressed out of the skins; without them a job keeps its results. The
check is a job written from a cut and read back, against the cut's 6x6 to round-off, for a
pressed, a pinched and a blunt edge. It has to come with the move to that section model.

### JI-002

**Status:** Fixed (this entry's fix), found 2026-12-29. Affects 0.8.0 and later, on blades with a medial trailing
edge, the geometry kernel's default.

**Symptom.** A blade job with one laminate per wall segment (`layers_for`, `laminate_for`) leaves
out the trailing-edge bond and keeps the skins ahead of it at full thickness, although they are
pressed together, with no warning. Against the same blade written by wall label, which has both
(chord 1 m, 8 mm caps, 2 mm webs, section model 0.25.0):

| Section, skin | EA | EI chordwise | Edgewise shear | Flapwise shear | GJ | Mass |
|---|---|---|---|---|---|---|
| NACA 0012, 9 mm | +0.03 % | -0.1 % | -0.2 % | +0.4 % | +0.8 % | +0.04 % |
| NACA 0012, 3 mm | +0.01 % | +0.2 % | -0.2 % | +0.1 % | +0.2 % | +0.06 % |
| NACA 0024, 3 mm | +0.01 % | +0.1 % | -0.1 % | +0.04 % | +0.1 % | +0.03 % |

With a pinched trailing edge the two jobs agree to round-off. The layered blade examples, 29 and
30, loft their blades with a pinched trailing edge (`examples/_shared/windio_blade.py`, since
#366), so they do not have it; before #366 they named none, got the medial default with geometry
kernel 0.9.15 or later, and had it when run. Issue
[#362](https://github.com/samhughes-fea/1d-fem/issues/362).

**Evidence.** `_layered_from_cut` builds its walls from the cut's mid-surface alone. The section
model's own `ThinWalledSection.from_layered_cut` adds the bond and presses the skins, as
`thin_walled_from_cut` does for the label jobs.

**Reproduce.** `python -m pytest --runxfail tests/test_blade_beam_job.py -k layered_job_keeps_the_trailing_edge_bond`,
a made-up NACA 0012 section.

**Workaround.** Use a pinched trailing edge, where both routes give the same section.

**Why the tests missed it.** Every blade of the tests asks for a pinched trailing edge.

**What catches it now.** `test_layered_job_keeps_the_trailing_edge_bond`: the layered job's
section matches the label job's on a medial trailing edge (1e-6 relative on the stiffness
diagonal; it now agrees to 1e-10).

**Fix.** `_layered_from_cut` adds the bond walls and presses the skins ahead of them as the
section model's `thin_walled_from_cut` does for the label jobs (its
`thin_walled.trailing_edge_bond.medial_trailing_edge`, the `"pressed"` rule). Pinched trailing
edges are unchanged. **It moves the sections of new layered jobs on medial trailing edges**; a
job written before keeps its sections: write it again. The layered job's stiffness, new over old,
on the made-up sections above:

| Section, skin | EA | EI flapwise | EI chordwise | Edgewise shear | Flapwise shear | GJ |
|---|---|---|---|---|---|---|
| NACA 0012, 9 mm | -0.02 % | 0.00 % | +0.13 % | +0.23 % | -0.42 % | -0.79 % |
| NACA 0012, 3 mm | -0.01 % | 0.00 % | -0.21 % | +0.16 % | -0.05 % | -0.23 % |
| NACA 0024, 3 mm | 0.00 % | 0.00 % | -0.09 % | +0.15 % | -0.04 % | -0.14 % |

Mass falls by 0.03 to 0.06 % (the first table's mass column, the other way round). JI-001 (the touching skins) is still
open and comes with the section model release that brings them.


### JI-003

**Status:** Fixed, found 2026-12-29 in review of #368, before any release.

**Affected versions.** None released: only the branch of #368 (`edgewise_mass_per_length`, on #356).

**Symptom.** An `edgewise_mass_per_length` array inside `matrix_file` was ignored without a
warning, so the job ran with no edgewise water. The settings file took one number only, so
a job file could not describe a tapered blade: on the review's tapered box, the root value
everywhere gave 13.6 Hz against 18.2 Hz.

**Effect on results.** Edgewise frequencies in water too high, or the taper lost, silently.

**Reproduce.** `tests/test_added_mass_matrix.py::test_ji003_edgewise_values_in_matrix_file_are_read`
and `::test_ji003_a_matrix_file_with_arrays_that_are_not_read_is_refused`.

**Why the tests missed it.** The file was only tested with the heave arrays.

**Similar code.** No other array in `matrix_file` is read; any name 1d-fem does not read is
now refused.

**Fix.** `matrix_file` may hold `edgewise_span_m` and `edgewise_mass_per_length`, which are
read; an array 1d-fem does not read is refused, and so are edgewise values given both in the
file and in the settings. The tests fail before the fix.

### JI-004

**Status:** Fixed, found 2026-12-29 in review of #368, before any release.

**Affected versions.** None released: only the branch of #368 (`edgewise_mass_per_length`, on #356).

**Symptom.** bem gives the edgewise coefficient per station; 1d-fem took an array as one value
per element. With as many stations as elements the two were mixed up unnoticed: on the
review's tapered box, 18.7 Hz against 18.2 Hz.

**Effect on results.** Edgewise water moved along the span by up to an element, silently.

**Reproduce.** `tests/test_added_mass_matrix.py::test_ji004_values_per_station_are_not_taken_per_element`:
4 values on 4 elements carried 3.5 kg where the stations' values integrate to 3.0 kg.

**Why the tests missed it.** The per-element test built its own values per element.

**Similar code.** The strip model's per-element coefficients (Python only) are per element by
design and documented so.

**Fix.** Several values must come with their stations, `edgewise_span_m` (arc length, as
`span_m`, increasing, covering the beam); `m_e'` is linear between them and read at each
Gauss point. Values without stations are refused, so values per element are no longer
taken. The test fails before the fix.

### JI-005

**Status:** Fixed, found 2026-12-29. Affects 0.1.0 to 0.8.0 and main: every release has the same
path (the job renumbers its laminates by stack and writes the split as the section model
numbers it); the wrong derivative was measured on main. Only thin-walled blade jobs written by wall label with their taper
(`blade_beam_job(geometry, laminates, ...)`, `taper=True`, the default), on the cut path and on
the section-jet path.

**Symptom.** The layup sensitivities of such a job's tapered elements take the taper share of
the wrong laminates. `[Section_Taper_Laminate]` numbers its rows by the cut's wall stacks
(`section_taper_from_geometry`, eight on a two-web NACA 0024 wing), while `laminate.txt` merges
equal stacks and numbers them its own way (three on the same wing), so laminate `l` of a
`layup_sensitivity.txt` parameter picks the share of another stack, or of none. Made-up wing:
chord 1.4 m to 0.5 m over 4 m, 3 mm glass skins, carbon caps, two webs, two Timoshenko
elements, tip loads. The derivative of the tip deflections with respect to the angle of a
+45 degree skin ply, against central differences of jobs built again (h = 0.5 degree):

| Job | UZ at tip | UY at tip |
|---|---|---|
| `taper=True` | -4.5 % | -0.4 % |
| `taper=False` | +1e-4 | +1e-4 |

The displacements, stresses and the `[Section_Taper]` rows themselves are right. A ply at 0
degrees hides the fault, since the walls' axial stiffness is stationary there. Whether
`section_force_sensitivity.csv` is affected too is not known yet. Issue
[#371](https://github.com/samhughes-fea/1d-fem/issues/371).

**Evidence.** `job.tapers[e].parts` has keys 1 to 8 and `laminate.txt` 1 to 3; the job renumbers
the walls' laminates (`lam_ids` in `blade_beam_job`) but writes the split as the section model
numbered it.

**Reproduce.** `python -m pytest --runxfail tests/test_blade_beam_job.py -k label_taper_split_names_the_job_laminates`.

**Why the tests missed it.** The blade sensitivity tests run with `taper=False`, and the only
check of a split's laminate ids is for 2D sections (`_check_split_taper_2d`); nothing compared a
thin-walled split with `laminate.txt`.

**Similar code.** The layered jobs' taper (#370) is built on the job's own sections, so its split
uses `laminate.txt`'s ids; `test_layered_taper_split_names_the_job_laminates` and
`test_layered_taper_angle_sensitivities_match_re_built_blades` check it. 2D blade sections carry
per-ply rates in the mesh's numbering and are checked by `_check_split_taper_2d`.

**What catches it now.** `test_label_taper_split_names_the_job_laminates` (an equations check:
every laminate of the split is one of `laminate.txt`'s, and the split rebuilds the rows to
1e-12) and `test_label_taper_angle_sensitivities_match_re_built_blades` (a numerics check: the
+45 degree skin-ply derivatives of the tip deflections and twist against central differences of
jobs built again, h = 1e-2 degree, 1e-5 relative; before the fix UY was 1.1 % off and UZ 2.1 %).

**Fix.** The label job renames the split to `laminate.txt`'s ids (`_job_split` in
`blade_beam_job`), adding the shares of stacks it merges into one laminate: merged stacks have
the same axial wall stiffness, so `C, Q = sum_l A_l parts[l]` holds on the job's ids as on the
stacks'. The `[Section_Taper]` rows do not change, only `[Section_Taper_Laminate]`, and so only
the layup sensitivities of tapered label jobs written from now on. A job written before keeps
the wrong split: write it again. What moves, on the test's made-up wing (+45 degree skin plies,
tip deflections and twist, derivative over a central difference of jobs built again):

| Response | Before | After |
|---|---|---|
| UY at tip | +1.1 % | +4e-8 |
| UZ at tip | -2.1 % | +9e-9 |
| RX at tip | +2e-4 | +1e-7 |

### JI-006

**Status:** Fixed, found 2026-12-30 ([#419](https://github.com/samhughes-fea/1d-fem/issues/419)).

**Affected.** The scripts `pre_processing/load_library/load_vis.py` and
`shape_function_library/shape_function_visualiser.py` in 0.1.0 to 0.8.0. No result: nothing
imports them.

**Symptom.** `load_vis.py` stops before it plots. `pandas.read_csv` no longer takes `delim_whitespace` (pandas 3).
Without it, the script skips one of the profile files' four header lines, so the columns are text and
adding the hub radius to `x` fails. It also needs the `labellines` package, which no extra brings.

**Reproduce.** With `matplotlib-label-lines` installed, run the script from the repository root.

**Why the tests missed it.** No test runs the scripts of `load_library`.

**Similar code.** `tidal_benchmark_load_visualiser.py` plots the same files, without the 0.1 m shift for the
hub, and works. `shape_function_library/shape_function_visualiser.py` cannot run either: it imports two
modules that no longer exist (`eb_6DOF`, `timoshenko_sf`); `visualiser_new.py` beside it works.

**What catches it now.** `tests/test_import_boundary.py` draws both plots through the doors, the loads with
and without the hub's shift.

**Fix.** `load_vis.py` calls the plot that works, which takes the hub radius (`plot_load_profiles(hub_radius=)`).
`shape_function_visualiser.py` is removed: nothing could run it, and `visualiser_new.py` draws the shape
functions.

### JI-007

**Status:** Fixed, found 2026-12-30. Affects `blade_beam_job` in 0.1.0 to 0.8.0 and
`reduced_blade_beam_job` in 0.3.0 to 0.8.0 (the same lines are in every tag), with any
geometry whose `twist_sense` is `"nose_down"`. Kernel 0.9.9 is the first release whose windIO
blades are `"nose_down"`: jobs from windIO blades on older kernels are free of it.
Thin-walled and 2D blade jobs on fixed axes (`plane="z"`, the default), with or without taper,
and `reduced_blade_beam_job`. Jobs on section jets (`probe=`, `axis=`) take their rate from the
jet and are not affected; nose-up geometries are not affected.

**Symptom.** The pretwist rate of every element (`precurvature.txt`, `job.pretwist`) and the
node twist `job.twist`, documented as nose up, have the wrong sign on a nose-down geometry. Every
windIO blade is one (`blade_from_windio` lofts with `twist_sense="nose_down"`), so examples 29
and 30 have the fault. The cuts, the sections and the loads are right: the kernel places its
cuts nose up whatever the sense. Made-up wing: NACA 0024, chord 1.2 m to 0.8 m over 4 m, glass
skins and webs, carbon caps, two webs, a pinched trailing edge, twist 6 degrees at the root falling to 0 at
the tip, four Timoshenko elements, tip loads `[0, 2e3, 5e3, 1e3, 0, 0]`. Built nose up with +6
degrees and nose down with -6 degrees, the two give the same cuts, but `k_x0` is +0.0262 and
-0.0262 rad/m, and the nose-down tip results are off by:

| Tip result | Nose down against nose up |
|---|---|
| RX | -5.1 % |
| UX | +7.6 % |
| UY | -3.1 % |
| UZ | 0.0 % |

**Evidence.** `geometry.interpolate(z)[1]` is the station twist in the geometry's own sense; the
kernel's `_placement_twist` and `reference_axis(geometry).placed_twist` turn it nose up, and
`section_at(z).twist` is the nose-up value (4.5 degrees at z = 1 m for both blades above, while
`interpolate(1.0)[1]` is +4.5 and -4.5).

**Reproduce.** Build the wing above twice, nose up with +6 degrees and nose down with -6 degrees,
with `blade_beam_job(..., taper=False)`: `job.pretwist` differs in sign.

**Why the tests missed it.** Every blade job test lofts its made-up wing nose up, the kernel's
default, and the examples that load windIO blades (29, 30) have no stored rate to compare with.

**Similar code.** `reduced_blade_beam_job` read its stations' twist the same way (fixed with it).
The jet path reads the jet's own curvature. Example 29 turns each section matrix by
`section_at(z).twist`, the nose-up value, so it is right. `test_blade_beam_job_jets.py` reads
`interpolate(z)[1]` on nose-up wings only.

**What catches it now.** `test_a_nose_down_blade_is_the_same_job` (`tests/test_blade_beam_job.py`)
builds the wing above both ways and asks for the same twist, rates and tip results (1e-12), and
`test_a_nose_down_geometry_gets_the_same_twist_rate` (`tests/test_reduced_blade_beam.py`) does the
same for the reduced job. Both fail before the fix.

**Fix.** The station twist is turned to nose up by the geometry's `twist_sense` (`_twist_sign` in
`blade_beam_job`, the same sign in `reduced_blade_beam_job`); any other sense is refused. The
pretwist of every nose-down blade job moves, examples 29 and 30 among them; nose-up jobs do not
move ([#421](https://github.com/samhughes-fea/1d-fem/pull/421)).

### JI-008

**Status:** Fixed (refuses), found 2026-12-31 in a search for new faults
([#469](https://github.com/samhughes-fea/1d-fem/issues/469)).

**Affected.** `distributed_load.txt` in 0.2.0 to 0.8.0 on a beam along `Y` or `Z`, or any beam whose nodes do not
advance in `X`, with a line load that changes along the beam. Beams along `X`, tilted beams that advance in `X`, and
uniform line loads are right; blade jobs run along `X`.

**Symptom.** The load is read as one sample's load for the whole beam, with no warning. A cantilever along `Y` under a
line load falling from 40 N/m to 0 gets a resultant of 0 N, where it is 40 N.

**Cause.** The rotated-element path places samples by their global `X` alone (`framed_element._load_table`). Samples at
one `X` are not told apart, and `np.interp` reads one of them at that `X`.

**Reproduce.** `test_line_load_that_changes_along_a_beam_off_x_is_refused` in `tests/test_framed_loads.py`.

**Why the tests missed it.** The tests of line loads on turned beams turn the beam about `Z` by 30 degrees, so it still
advances in `X`.

**Similar code.** The straight elements' own path along `X` (`LoadInterpolationOperator`) already refuses two samples at
one `x`. Point loads on a rotated mesh are found by all three coordinates.

**What catches it now.** The same test asks for the error, and for a uniform load along `Y` to give its resultant to
1e-12. It fails before the fix.

**Fix.** Samples that share an `X` but carry different loads are refused with an error that names the limit (an error,
not a wrong number); a load along a beam off `X` would need samples placed by arc length, which is new work. Equal
samples at one `X` are kept, so a uniform load on a beam along `Y` or `Z` still works. No job that ran right changes.
