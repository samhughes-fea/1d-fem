# Example 26: a beam in water

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | eigen jobs with `[AddedMass]` (strip heave, rotary added inertia) and `[Hydrostatic]` (weight and buoyancy as a prestress); Euler-Bernoulli elements on an isotropic `section.txt` |

## The example

The strip cantilever of examples [24](../24_harmonic_response/README.md) and
[25](../25_linear_transient/README.md) is treated as a flat plate of 50 mm chord in sea
water (1025 kg/m³). Its twist inertia is set to `ρI_p = 2.7 × 10⁻⁴ kg m`
(`examples/_shared/strip_cantilever.py`, `docs/u/U4_analysis_settings.md`).

1. **Added mass.** `[AddedMass] model = strip_heave` with `mass_per_length` adds the
   strip-theory heave mass `mₐ = ρ_f π (c/2)² = 2.013 kg/m` to the plate's 2.70 kg/m, and
   `inertia_per_length` the pitch inertia `Iₐ = ρ_f π (c/2)⁴ / 8`. The script computes both. Both are uniform along the span, so every
   flap frequency falls by exactly `√(m / (m + mₐ))` and the twist frequency by
   `√(I_p / (I_p + Iₐ))`.
2. **Standing in water.** The beam stands up from a clamped base. `[Hydrostatic]` puts its
   weight and buoyancy on it (`gravity` along the beam, `buoyancy_per_length = ρ_f A g`). The
   weight in water, `q = (ρ − ρ_f) A g`, compresses the column with `N(x) = −q (L − x)`,
   and the eigen job adds the stress stiffness of that static state. The example sweeps
   `g` so that `q L³/EI` runs from 0 to 97 % of Greenhill's buckling load, 7.837. The
   reference solves `EI w'''' + q ((L − x) w')' = (m + mₐ) ω² w` exactly by shooting from
   the clamped base to the free top. The same shooting finds Greenhill's load, 7.8373.

```
python examples/dynamics/26_beam_in_water/run.py
```

![Beam in water](figures/beam_in_water.png)

## Results

| | In air (Hz) | In water (Hz) | Ratio, 1d-fem | Ratio, exact |
|---|---:|---:|---:|---:|
| Flap mode 1 | 0.9010 | 0.6820 | 0.756924 | 0.756924 |
| Flap mode 4 | 30.983 | 23.452 | 0.756927 | 0.756924 |
| First twist mode | 35.307 | 28.068 | 0.794968 | 0.794968 |

The flap ratios of modes 1 to 4 agree with strip theory to within 3 × 10⁻⁶.

Standing in water, the first flap frequency follows the exact column. `(f₁/f₁,unloaded)²`
is the stiffness left, and it differs by at most 0.025 % of the unloaded value, at 97 % of
Greenhill's load. Near buckling the frequency itself goes to zero, so its relative
difference grows (0.42 % at 97 %). That growth reflects the 40-element mesh's buckling load
sitting 0.025 % below the exact one; nothing else is lost.

The mid-chord offset (`midchord`), which couples heave and twist, and a turned chord
(`chord_direction`) are not used here. Example 23 shows that kind of coupling for a mass
offset.
