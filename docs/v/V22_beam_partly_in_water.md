# V22 · A beam with its tip in water: frequencies against measurements

**Kind of check:** measurement, so this is validation. It covers the strip model of the added mass
(`[AddedMass] model = strip_heave`, [U4](../u/U4_analysis_settings.md)) on part of a beam. The matrix model is
compared with measurements of a plate wholly in water in [V20](V20_added_mass_matrix.md).

## The experiment

D. Sedlar, Ž. Lozina and D. Vučina, [*Experimental investigation of the added mass of the cantilever beam partially
submerged in water*](https://hrcak.srce.hr/file/111982), Tehnički vjesnik 18(4), 2011, 589-594. A steel cantilever,
650 x 50 x 10 mm, hangs with its last 65 mm in water, 30 mm above the bottom of the tank. Its first four frequencies were
measured with a hammer, in air and in two tanks of 50 x 25 cm and 25 x 14 cm.

## The model

40 Euler-Bernoulli elements with the paper's dimensions and steel (210 GPa, 7800 kg/m³). The last four carry the flat
plate's `rho_fluid * pi * (chord/2)**2` = 1.96 kg/m. Nothing is fitted.

The test compares **water over air**, not the frequencies themselves. The beam in air is 6 to 11 % softer than its
nominal dimensions and a rigid clamp give (the paper finds the same with its own model), and the ratio leaves
most of that out.

## Results

| Mode | Air, Hz | Water, larger tank, Hz | Ratio, measured | Ratio, computed | Difference | Ratio, smaller tank |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 18.14 | 16.93 | 0.933 | 0.922 | -1.2 % | 0.937 |
| 2 | 112.07 | 106.99 | 0.955 | 0.952 | -0.3 % | 0.967 |
| 3 | 327.57 | 320.71 | 0.979 | 0.968 | -1.1 % | 0.982 |
| 4 | 629.59 | 618.94 | 0.983 | 0.977 | -0.6 % | 0.986 |

The computed fall is larger in every mode. That is the side strip theory should err on: the wet part is only 1.3
widths long, and water escapes round its end and at the free surface. The test asks for that sign too.

## Tolerance

1.5 % of the ratio. The two tanks differ by up to 1.3 % (mode 2), which shows how far the surroundings alone move
the result, and 0.2 % is left for the frequency resolution (0.12 Hz, from the 8.19 s record).

The falls are small, 2 to 7 %, so the check is a coarse one. It fails with half or twice the added mass, which
the test confirms, but an error of a tenth in the coefficient would pass.

## What it does not cover

Twist and edgewise motion in water, a beam wholly in water, thick sections, and damping. The coefficient is the
caller's: the check is of how 1d-fem uses it, and of strip theory on a short wet length.
