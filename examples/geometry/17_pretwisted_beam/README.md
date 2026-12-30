# Example 17: a pretwisted beam

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | static and eigen jobs with pretwisted Euler-Bernoulli and Timoshenko elements (`k_x0` in `precurvature.txt`, `[twist]` in `element.txt`); isotropic `section.txt` |

## The example

The twisted strip of MacNeal and Harder (1985): 12 long, 1.1 wide, 0.32 thick,
`E = 29e6`, `ν = 0.22`, clamped at one end and twisted through 90 degrees along its
length (inch-pound units). Each element carries the twist rate `k_x0 = (π/2) / L` in
`precurvature.txt` and its section angle at mid-length in the `[twist]` column of
`element.txt` (`docs/r/R6_element_frames.md`).

1. **Tip loads.** A unit force at the tip along the root's width (`F_y`) and along its
   thickness (`F_z`). The bending stiffness `S(x)` turns with the section, so the exact
   beam-theory deflection is the unit-load integral

   ```
   δ = ∫₀ᴸ (L − x)² eᵀ S(x)⁻¹ e dx   (+ L / (κ G A) for Timoshenko)
   ```

   MacNeal and Harder's published values are shown as well. They name the loads for the
   tip section, whose width lies along `Z`: their in-plane load is `F_z` here.
2. **Natural frequencies against the total pretwist**, 0 to 90 degrees. Axial and twist
   DOFs are held, so the modes are the bending modes, flap and in-plane coupled by the
   twist. The reference is a Rayleigh-Ritz solution of the same twisted Euler-Bernoulli
   beam with rotary inertia, on 24 Legendre polynomials per direction (converged: 12 to
   40 terms give the same first five frequencies to 10⁻⁷). Published pretwisted-cantilever
   frequencies use other sections and models, so this example computes its own.
3. **Untwisting under tension.** A tip tension of 10⁴ makes the strip untwist through the
   extension-twist coupling that the twist rate adds to the section
   (`SectionAnalysis.with_pretwist`). The reference is Rosen's (1980)

   ```
   [EA        E k I_p          ] [ε ]   [N]
   [E k I_p   GJ + E k² I_rr   ] [φ'] = [0]
   ```

   with `I_p = ∫ r² dA` and `I_rr = ∫ r⁴ dA` over the rectangle.

```
python examples/geometry/17_pretwisted_beam/run.py
```

About 30 seconds.

![Pretwisted beam](figures/pretwisted_beam.png)

## Results

| Tip load | Euler-Bernoulli, 24 elements | exact | Timoshenko, 24 elements | exact, with shear | MacNeal and Harder |
|---|---:|---:|---:|---:|---:|
| `F_y` | 1.74620 × 10⁻³ | 1.74618 × 10⁻³ | 1.74962 × 10⁻³ | 1.74962 × 10⁻³ | 1.754 × 10⁻³ |
| `F_z` | 5.42586 × 10⁻³ | 5.42588 × 10⁻³ | 5.42928 × 10⁻³ | 5.42932 × 10⁻³ | 5.424 × 10⁻³ |

1d-fem follows the exact twisted beam to 1 × 10⁻⁵, and the error falls as `h²` (right
panel): 1.7 × 10⁻³ with 2 elements, 7 × 10⁻⁶ with 32. Each element is condensed from
straight sub-elements along its twist, so even 2 elements turn the stiffness correctly.
MacNeal and Harder's values differ by −0.25 % and +0.10 %; they are not plain beam
theory, and the beam-theory solution is the tighter reference.

The deflection along the span (left panel) is drawn with the elements' shape functions.
Each load also deflects the strip across itself, and the two cross deflections are equal,
as reciprocity requires.

The frequencies agree with Rayleigh-Ritz within 0.0025 % at every pretwist, the worst
being the third mode. As the strip twists, the first flap mode barely moves (+2.5 %),
while the second flap mode and the first in-plane mode come apart (189 and 595 Hz at 90
degrees, from 246 and 448 Hz untwisted): the twist mixes flap and in-plane bending in
every mode.

Under tension the tip untwists by 0.01455 rad, which is Rosen's value to round-off. The
check confirms that the job path puts the pretwist coupling in the section; the formula
itself is the one `with_pretwist` implements (`docs/r/R6_element_frames.md`), so it is no check of
the physics. On this strip the formula's coupling is 1.34 times too large, and the right untwist is
about 0.0109 rad (bug log EX-009 and SC-007, open).
