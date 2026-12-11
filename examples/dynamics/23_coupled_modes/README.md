# Example 23: coupled bending-torsion modes of a wing

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | eigen jobs; Timoshenko elements with the shear centre off the beam axis (`[y_sc]` in `section.txt`) |

## The example

When a wing's mass centre is not on its shear centre, flap bending and torsion no longer
vibrate apart: every mode has some of each. This example takes the uniform cantilever wing
of Banerjee (1989):

| L | EI | GJ | m | I_α (about the shear centre) | x_α (mass centre behind the shear centre) |
|---|---|---|---|---|---|
| 6 m | 9.75 × 10⁶ N m² | 9.88 × 10⁵ N m² | 35.75 kg/m | 8.64 kg m | 0.18 m |

The 1d-fem beam's nodes are on the mass centre, and `section.txt` puts the shear centre
at `y_sc = −x_α`. The Timoshenko element couples shear and twist through the offset
(`docs/u/U5_beam_warping_input.md`). With a stiff shear term (`κGA L²/EI = 10⁵`), this is
the Euler-Bernoulli beam bending about its shear centre. The polar moment in `[I_x]` is
taken about the mass centre, `I_α − m x_α²`. `E A` is large, so the bending rotary
inertia, which Banerjee leaves out, is negligible. The lag stiffness is 10⁴ times the flap
stiffness, so the lag modes are out of the way; they are dropped from the list.

The reference is exact. The coupled equations

```
EI h'''' = m ω² (h + x_α ψ)        GJ ψ'' = −ω² (I_α ψ + m x_α h)
```

form a sixth-order system with constant coefficients. The example solves it with the matrix
exponential from the clamped root to the free tip and finds the roots of the 3 × 3 tip
determinant. This is the same characteristic equation as Banerjee's dynamic stiffness
method. Mode shapes come from the determinant's null vector.

```
python examples/dynamics/23_coupled_modes/run.py
```

![Coupled modes](figures/coupled_modes.png)

## Results

With 80 elements:

| Mode | Uncoupled ω, exact (rad/s) | Coupled ω, exact (rad/s) | Coupled ω, 1d-fem (rad/s) | Difference |
|---|---:|---:|---:|---:|
| 1 | 51.00 | 49.615 | 49.615 | −0.000 % |
| 2 | 95.14 | 97.098 | 97.100 | +0.002 % |
| 3 | 285.41 | 248.97 | 249.01 | +0.016 % |
| 4 | 319.64 | 355.69 | 355.77 | +0.023 % |
| 5 | 475.68 | 451.70 | 451.88 | +0.038 % |
| 6 | 665.96 | 610.65 | 611.13 | +0.080 % |

The offset moves the third and fourth modes by 13 % and 11 %. 1d-fem follows the exact
solution to within 0.08 %. The first three mode shapes agree with the exact ones to a MAC
within 5 × 10⁻⁹ of 1. The error falls as h² under mesh refinement (right panel), as
expected for linear shear-deformable elements. The small remainder at 80 elements is
mostly the finite shear stiffness.

The uncoupled wing (`x_α = 0`, the same `I_α` about the mass centre) is run as well. It
gives the separate bending and torsion frequencies, which the coupling pulls apart.

## Reference

J. R. Banerjee, "Coupled bending-torsional dynamic stiffness matrix for beam elements",
*International Journal for Numerical Methods in Engineering* 28 (1989) 1283–1298, doi:10.1002/nme.1620280605. The wing data are from it; its published frequencies are not used, the exact solution is computed in the example.
