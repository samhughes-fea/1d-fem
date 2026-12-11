# Example 24: harmonic response of a damped cantilever

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | harmonic jobs (`[Type] harmonic`): the direct frequency sweep with Rayleigh damping and the modal superposition path; Euler-Bernoulli elements on an isotropic `section.txt` |

## The example

A slender aluminium cantilever (1 m long, `EI = 7 N m²`, `ρA = 2.7 kg/m`) is driven by a
harmonic tip force from 0.1 to 40 Hz, which covers its first four bending modes. The lag
plane is held at every node, so the only bending modes are the flap modes. The radius of
gyration is 0.3 mm, so rotary inertia, which the element includes and the reference
leaves out, moves nothing. The section is isotropic and uniform, because the exact
references below need a uniform Euler-Bernoulli beam.

Two harmonic jobs, 40 elements each (`docs/u/U12_harmonic_analysis.md`):

1. **Direct sweep with Rayleigh damping**, `C = αM + βK` with α = 0.5 s⁻¹ and β = 2 × 10⁻⁴ s.
   This gives 4.4 % of critical at mode 1 and 1.9 % at mode 4. With this damping the exact
   beam equation is the undamped one with complex coefficients:

   ```
   EI (1 + iωβ) w'''' = ρA (ω² − iωα) w
   ```

   So the tip receptance and the deflected shape at any frequency are closed forms in a
   complex wavenumber.
2. **Modal superposition** (`use_modal_superposition = true`) with ζ = 2 % on every mode,
   truncated at 2, 4 and 8 modes. The reference is the same sum over the beam's exact
   modes, each with `φₙ(L)² = 4/(ρAL)`, taken to 300 modes. The difference is the
   truncation.

```
python examples/dynamics/24_harmonic_response/run.py
```

![Harmonic response](figures/harmonic_response.png)

## Results

| Check | 1d-fem | Reference |
|---|---:|---|
| Tip amplitude, largest difference over 400 frequencies | 0.012 % | exact, complex wavenumber |
| Tip phase, largest difference | 2.3 × 10⁻⁴ rad | exact |
| Deflected shape at 0.9 Hz (mode 1), largest difference / peak | 0.0005 % | exact |
| Deflected shape at 15.8 Hz (mode 3), largest difference / peak | 0.023 % | exact |
| Modal superposition, 2 / 4 / 8 modes, L2 difference | 1.0 / 0.059 / 0.0064 % | 300 exact modes |

Each frequency sample is one solve, so the sweeps are drawn as markers. The deflected
shapes come from the real and imaginary displacement fields, each drawn on the element's
Hermite interpolation; their modulus is compared with the exact one. Below each resonance
the truncated modal sums sit under the exact response, because the static share of the
modes left out is missing. The quasi-static error at 0.1 Hz is 0.45 % with 2 modes and
0.008 % with 8.

Building this example found two defects, both now fixed:

- [EL-001](../../../docs/d/D10_bug_log.md#el-001): the Euler-Bernoulli mass on isotropic
  sections was not the consistent mass. Mode 4 was 1.35 % high with 20 elements, and the
  sweep missed by up to 80 % near that resonance.
- [SV-002](../../../docs/d/D10_bug_log.md#sv-002): with the lag plane held at every node,
  the dense eigen solve was swamped by the 1e36 penalty, so the modal path was wrong by
  orders of magnitude.
