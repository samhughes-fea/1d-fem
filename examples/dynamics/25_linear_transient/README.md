# Example 25: linear transient response of a damped cantilever

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | linear transient jobs (`[Type] transient`, Newmark average acceleration, Rayleigh damping, `force_analytic`); Euler-Bernoulli elements on an isotropic `section.txt` |

## The example

The strip cantilever of [example 24](../24_harmonic_response/README.md)
(`examples/_shared/strip_cantilever.py`): 1 m long, 40 Euler-Bernoulli elements, with
Rayleigh damping α = 0.5 s⁻¹ and β = 2 × 10⁻⁴ s. The damping ratios are 4.5, 1.1, 1.2
and 2.1 % for modes 1 to 4. It starts from rest and is integrated by Newmark's average
acceleration rule under two loads at the tip:

1. **Step load**: a unit force from `t = 0` (no `force_analytic`, no ramp).
2. **Resonant forcing**: `F(t) = F_ref (1 + sin 2πf₂t)` at the second natural frequency,
   f₂ = 5.647 Hz (`force_analytic = sin`, which multiplies `F_ref` by `1 + A sin(...)`).

The reference is exact. Each mode of the continuous beam is a damped oscillator with
the Rayleigh ratio `ζₙ = α/(2ωₙ) + βωₙ/2`. Its response from rest to a step and to a
sine is a closed form (the overdamped high modes included). The example sums 300 modes.
Each case is run at four time steps.

```
python examples/dynamics/25_linear_transient/run.py
```

![Linear transient](figures/linear_transient.png)

## Results

| Case | Δt | Largest difference from exact / peak | Order of accuracy (Δt 1 → 0.5 ms) |
|---|---:|---:|---:|
| Step load (peak 87.5 mm) | 1 ms | 0.008 % | 1.94 |
| Resonant forcing (peak 107 mm) | 0.5 ms | 0.060 % | 1.94 |

The difference falls as Δt² (third panel), as it should for the average acceleration rule,
whose only error is a period elongation of about (ωΔt)²/12. The resonant case needs the
smaller step because that phase error builds up over 22 cycles of the second mode. The order
dips slightly below 2 at the smallest step, where the spatial error of the 40-element mesh
starts to show. Time steps are drawn as markers (every tenth) and the exact solution as a
line. The deflected beam at three times is each element's Hermite field.
