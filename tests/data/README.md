# Test data

## `finite_plate_5_chords.npz`

Input to the added-mass matrix checks (`tests/test_added_mass_matrix.py`,
[V20](../../docs/v/V20_added_mass_matrix.md)): the added mass of a uniform flat plate of
chord 0.2032 m and span 5 chords (1.016 m) in water of 1000 kg/m³, the plate Lindholm et
al. (1965) tested. Arrays `span_m` (48,), `heave_kg` (48, 48), `pitch_kg_m2` (48, 48) and
`strip_heave_kg` (48,), as bem returns them.

Source: [bem](https://github.com/samhughes-fea/bem) (MIT) at commit `d5ffc235`
(`feat: add the added mass of a plate of finite span (#40)`, not yet in a release),
48 × 8 panels, made with:

```python
import numpy as np
import bem

plate = bem.finite_plate_added_mass(1000.0, [0.0, 5 * 0.2032], [0.2032, 0.2032])
np.savez_compressed("finite_plate_5_chords.npz", span_m=plate.span_m, heave_kg=plate.heave_kg,
                    pitch_kg_m2=plate.pitch_kg_m2, strip_heave_kg=plate.strip_heave_kg)
```

The plate is thin, so no `thickness_ratio` is given; at bem 7af7159f, without `thickness_ratio`, every
number is unchanged. The bending checks use `heave_kg` only.

The Lindholm et al. (1965) ratios the measurement check compares with are second-hand, as
bem V7 quotes them.

1d-fem never imports bem; regenerate this file only on purpose, with the bem commit noted here.
