# Example 07: I-beam large twist with restrained warping

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | nonlinear static jobs with corotational Benscoter and GBT elements; linear Benscoter and GBT jobs |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | v0.23.0 | the open I-section with its warping constant and, for GBT, its cross-section modes |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.14.0 | the steel walls as isotropic ply cards (`Ply`) |

## The example

A steel I-beam cantilever (300 × 150 mm, flanges 6 mm, web 4 mm, 2 m long). The root is
clamped with its warping restrained, and a tip torque is applied in eight increments through
the nonlinear static job runner with `CorotationalBenscoterBeamElement3D`.

```
python examples/large_rotation/07_large_twist/run.py
```

| torque (kN m) | corotational | nonlinear Vlasov | linear Benscoter |
|---|---|---|---|
| 1 | 0.1409 rad | 0.1405 rad | 0.1435 rad |
| 2 | 0.2688 | 0.2682 | 0.2871 |
| 4 | 0.4752 | 0.4742 | 0.5742 |
| 6 | 0.6327 | 0.6313 | 0.8612 |

Twisting stretches the outer fibres by `r²φ'²/2`. The axial stress of that stretch stiffens
the beam (the Wagner effect), so at 6 kN m the twist is 27 % below the linear value. The
reference is the nonlinear Vlasov equation `GJφ' − EΓφ''' + ½EI_nφ'³ = T`, solved by
collocation. The corotational elements stay within 0.25 % of it; the difference is the
warping shear flexibility that Benscoter has and Vlasov leaves out.

## Variant: corotational GBT

The same four torques with `CorotationalGBTBeamElement3D`, as the plan's limit case and
then with distortion:

| torque (kN m) | GBT, warping only | GBT, 2 distortional modes | linear GBT, 2 modes |
|---|---|---|---|
| 1 | 0.1409 rad | 0.1444 rad | 0.1473 rad |
| 2 | 0.2687 | 0.2745 | 0.2946 |
| 4 | 0.4752 | 0.4823 | 0.5893 |
| 6 | 0.6326 | 0.6397 | 0.8839 |

With no distortional modes the GBT element carries the section's warping alone. It then
gives the corotational Benscoter twist to 0.025 % at every torque, and 0.22 % from the
nonlinear Vlasov solution at 6 kN m: the nonlinear Vlasov equation is the limit of the
corotational GBT beam with distortion switched off. The 0.025 % is the walls' secondary
(through-thickness) warping, which the section model's GBT stiffness has from 0.23.0 and
its thin-walled Benscoter stiffness leaves out (R3, Limits); added to the Benscoter warping
stiffness by hand, it makes the two agree exactly. The check's limit is 0.05 % until the
section model has the term (#302).

The section's two distortional modes let the flanges bend in their own plane against the
web. Linearly they add 2.6 % to the twist at every torque. In the corotational jobs they
add 2.5 % at 1 kN m and 1.1 % at 6 kN m: the Wagner stress stiffens the twist, so the
same distortion is a smaller share of it. There is no closed form for this case; the
check is the limit above.

![Large twist](figures/twist.png)

Left: tip torque against tip twist, one marker per job, with the GBT variant. Middle: the twist along
the beam at each torque, through each element's interpolation, against the
nonlinear Vlasov solution. Right: the tip section turned by the computed twist
at 6 kN·m.

Results are in `summary.json`. Method:
[docs/r/R10_corotational.md](../../../docs/r/R10_corotational.md).
