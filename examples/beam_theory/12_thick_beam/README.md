# Example 12: a thick orthotropic beam against elasticity

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | static jobs with Euler-Bernoulli, Timoshenko, Levinson and Reddy elements; `section.txt` with independent `E` and `G`; `distributed_load.txt` |

## The example

A simply supported beam of one orthotropic layer, with Pagano's (1969) properties
(`E₁/E₃ = 25`, `E₁/G₁₃ = 50`, `ν₁₃ = 0.25`), unit width and depth, carries a sinusoidal
load `q₀ sin(πx/L)` on its top face. The span-to-depth ratio `S = L/h` runs from 4 to 100.
The fibres run along the span, so the beam is fifty times stiffer in extension than in
transverse shear, and shear deflection is large even at `S = 10`.

**The reference** is the exact plane-stress elasticity solution of the strip (Pagano's
cylindrical-bending method, with plane stress across the width, as for a beam).
- With `u = U(z) cos(px)` and `w = W(z) sin(px)`, the two equilibrium equations become a
  linear system in `z`.
- `run.py` solves it through the depth with a matrix exponential: the load acts on the top
  face and the bottom face is free.
- The beam deflection is compared with `W` at mid-depth.

**Each beam theory is also checked against its own closed form** for this load:
- Euler-Bernoulli: `q L⁴ / (π⁴ EI)`;
- Timoshenko: plus `q L² / (π² κ G A)`. Levinson's beam gives the same deflection when
  simply supported;
- Reddy: a Navier solution of Reddy's (1984) third-order beam, in `run.py`.

Each theory runs as a static job with 64 elements, with the load sampled along the span in
`distributed_load.txt`.

```
python examples/beam_theory/12_thick_beam/run.py
```

About 50 seconds.

![Thick beam](figures/thick_beam.png)

## Results

Each cell is the midspan deflection, normalised as `100 E₃ h³ w / (q₀ L⁴)`.

| S | Pagano | Euler-Bernoulli | Timoshenko | Levinson | Reddy |
|---:|---:|---:|---:|---:|---:|
| 4 | 1.9509 | 0.4928 | 2.0124 | 2.0125 | 1.9587 |
| 6 | 1.1534 | 0.4928 | 1.1680 | 1.1681 | 1.1573 |
| 10 | 0.7333 | 0.4928 | 0.7357 | 0.7358 | 0.7344 |
| 20 | 0.5532 | 0.4928 | 0.5534 | 0.5535 | 0.5534 |
| 50 | 0.5025 | 0.4928 | 0.5023 | 0.5024 | 0.5024 |
| 100 | 0.4952 | 0.4928 | 0.4950 | 0.4951 | 0.4951 |

Each element agrees with its own theory: Euler-Bernoulli to round-off, and the
others within 0.04 % (the `h²` error of 64 linear Timoshenko elements). So the
differences from Pagano belong to the theories, not the meshes.
- **Euler-Bernoulli** leaves out shear. It is 75 % too stiff at `S = 4` and still 2 % at
  `S = 50`.
- **Timoshenko and Levinson** are 3.2 % too flexible at `S = 4`, 0.36 % at `S = 10`, and
  within 0.05 % from `S = 20`.
- **Reddy** is within 0.4 % of Pagano at every span. At `S = 4` it removes nine-tenths of
  Timoshenko's error. What is left is the transverse normal strain, which none of the
  beam theories has.

The right panel shows why. At the support, the section of the elasticity solution is
not plane: shear bends it into an S, steep at the faces and flat in the middle. Timoshenko
keeps it plane and matches it only on average. Reddy's cubic warping is drawn from the
element's own nodal DOFs: its mean rotation and its `w′` DOF, with the warping shape of
R2. It follows the exact profile through the whole depth.

Reddy and Levinson take a homogeneous rectangle from `section.txt` or a thin-walled
section, so a layered sandwich, where third-order shear matters most, is not modelled
here.
