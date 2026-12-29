# V21 · The Princeton beam: large bending and twist against measurements

**Kind of check:** measurement, so this is validation. It covers the corotational beams in large static
bending in two planes at once, and the twist that comes with it.

## The experiment

E. H. Dowell and J. J. Traybar hung weights from the tip of a clamped 7075 aluminium bar, 20 in long,
1/2 in wide and 1/8 in thick, at Princeton University
([NASA CR-137969, 1975](https://ntrs.nasa.gov/citations/19770003067)). The width was turned by `theta` from
the vertical, from 0 to 90 degrees both ways. Loaded at an angle, the bar bends far across its thickness
(flap), a little across its width (edge), and twists. Linear theory gives no twist at all.

`tests/test_princeton_beam.py` holds the tip readings of the report's Table I: 24 loadings, each the mean of
the readings at `+theta` and `-theta` where both were taken. Flap and edge are worked out from the measured
sideways and downward travel. For three rows (1 lb at +30, 0.5 and 1 lb at -60 degrees) that gives a flap 0.015
to 0.03 in away from the one printed beside it in the report.

## The model

40 `CorotationalTimoshenkoBeamElement3D` elements with the nominal dimensions and handbook constants for
7075 (`E` = 71.7 GPa, `nu` = 0.33). Nothing is fitted to the measurements. 80 elements move the
largest case by 0.04 % or less, and the mesh stays inside the rule of
[R9](../r/R9_large_rotation.md#mesh-for-slender-beams). The bar's own weight is left out: the readings start from
the bar already bent by it.

## Results

Deflections in inches, twist in degrees, at the largest load of each angle. The other loads agree as well.

| `theta` | Load, lb | Flap, measured | computed | Edge, measured | computed | Twist, measured | computed |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4 | – | – | 0.841 | 0.787 | – | 0 |
| 15 | 4 | 3.473 | 3.489 | 0.907 | 0.863 | 3.82 | 3.88 |
| 30 | 4 | 6.026 | 6.087 | 0.997 | 0.948 | 5.85 | 5.75 |
| 45 | 3 | 6.107 | 6.167 | 0.613 | 0.579 | 3.64 | 3.50 |
| 60 | 2 | 5.060 | 5.115 | 0.277 | 0.250 | 1.44 | 1.39 |
| 75 | 1.5 | 4.319 | 4.345 | 0.096 | 0.091 | 0.55 | 0.46 |
| 90 | 1.5 | 4.451 | 4.480 | – | – | – | 0 |

The flap deflection, up to 0.3 of the length, is within 1.1 % at these loads. Twist is within 0.15 degrees.
The bar is about 7 % softer edgewise than the model. It is so at `theta = 0` too, where the load is small
and linear theory applies, so it belongs to the test (the bar's real width or thickness, or the clamp) and not to
the large-rotation theory.

## Tolerances

| Quantity | Tolerance | Why |
|---|---|---|
| Flap | 0.04 in + 2 % | half of the largest difference between the readings at `+theta` and `-theta` (0.041 in), plus the bar's flap stiffness, whose thickness and modulus the report does not give as measured |
| Edge | 0.06 in + 7 % | the same (0.058 in), plus the 7 % seen under the pure edgewise load |
| Twist | 0.5 degrees | half of the largest spread of the four readings of one loading (0.54 degrees) |

The 7 % is taken from the measurements themselves, so the edge check at `theta = 0` is not independent. At the
other angles it is.

## What it does not cover

Dynamics, warping, distributed loads, composite sections and thin walls. The test runs three loadings by default
and all 24 with the slow tests.
