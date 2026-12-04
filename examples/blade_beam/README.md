# A blade beam from an implicit-geometry-kernel loft

This example builds a 1d-fem beam of the outboard 20.2 m of the IEA Wind 15 MW blade
(r = 64.5 m to 84.7 m), directly from a loft, and checks it against a shell model of the
same loft.

The segment's chord runs from 4.07 m to 3.27 m and its twist from 1.5° to −0.4°
(`examples/iea15mw/segment.py`). implicit-geometry-kernel lofts it once.
`blade_beam_job` then writes the 1d-fem job: it cuts a section at every element
mid-point, and takes the reference axis, element frames, twist and pretwist from the loft.

```
python examples/blade_beam/run.py
```

`python examples/blade_beam/run.py --replot` redraws the figures from the committed
`summary.json` without solving.

It needs implicit-geometry-kernel (`pip install -r requirements/geometry.txt`, Python 3.11 or later). It takes about 40
minutes, mostly writing wall stresses, and writes the figures and `summary.json` here.
The shell results are committed in `data/shell_reference.json`. They come from
`make_shell_reference.py`, which needs shell-fem and CalculiX:

- static runs of a shell-fem shell blade on the kernel's own curved shell mesh
  (`quadratic_shell_mesh`: 4400 `Quad8` elements with their mid-side nodes on the surface,
  spar caps stacked on the skin with their offset, the tip left open);
- modal and `NLGEOM` runs of the same mesh in CalculiX. The `NLGEOM` run has every stack on
  the skin mid-surface instead, because CalculiX does not converge with the offsets (see
  [Large flapwise deflection](#large-flapwise-deflection)).

The shell was regenerated on the kernel mesh in 2026-12 (it was shell-fem's own station
mesher before); the static results moved by under 2.2 % and the frequencies by under 1 %.

![Loft](loft.png)

Left: the planform of the loft, with the caps and webs of the section cut at each beam
element's mid-point. Right: the root, mid and tip cuts.

## Static

The loads at the tip are 10 kN flapwise, 10 kN edgewise, or a 10 kN·m torque. The
cantilever has 20 elements. The 2D-section model meshes every element's section with
layered `Q8` elements.

![Static](static.png)

| Beam against shell | Flap tip deflection | Edge tip deflection | Tip twist |
|---|---|---|---|
| Timoshenko, thin-walled | −0.3 % | +0.1 % | +2.4 % |
| Benscoter, thin-walled | −0.4 % | +0.1 % | +0.1 % |
| Timoshenko, thin-walled, no taper coupling | +5.4 % | +0.9 % | +2.4 % |
| Timoshenko, thin-walled, prismatic segment | +0.1 % | +0.4 % | +2.3 % |
| Timoshenko, 2D sections | −5.6 % | −1.6 % | −1.9 % |

- **Flap and edge agree within 0.4 % once the taper coupling is in.** `blade_beam_job`
  writes `section_taper.txt` from the change of each section along the element
  (`section_taper_from_geometry`). In a tapered blade the inclined caps carry part of
  the shear (the Resal effect); without that coupling the beam is 5.4 % soft in flap. On a
  prismatic segment, where there is no taper, the beam is within 0.4 % either way.
- **Torsion is 2.4 % soft with Timoshenko elements and within 0.1 % with Benscoter** (the
  beam twists more than the shell). The 2.4 % stays on the prismatic segment and with the
  taper coupling, so it is not taper: it is warping restraint at the clamp, which only
  Benscoter models. Against the earlier station-mesh shell, whose caps were not stacked on
  the skin, Benscoter was 1.5 % soft; that remainder is gone on the kernel mesh.
  - Earlier checks with GBT on untapered 2D sections, against the station-mesh shell,
    found cross-section distortion worth about 1.5 % of the static twist (4 or 8
    distortional modes). The scripts are not part of the example and were not rerun.
- **The 2D sections are 2–6 % stiff in bending and 2 % stiff in torsion** because their
  caps hold about 5 % more carbon than the thin-walled caps (they run out to the webs'
  outer faces; see `validation/iea15mw_sections`).
  Before the taper coupling this cancelled the taper softening and the 2D model looked
  within 2 %.

## Modal

![Frequencies](modes.png)

Left: every computed mode, labelled by its kind. Right: the first four modes of each beam
against the shell (grey band ±3 %).

| Mode | Shell | Timoshenko | Benscoter | Timoshenko 2D | GBT 2D, 4 modes | GBT 2D, cores stiff in shear |
|---|---|---|---|---|---|---|
| 1 flap | 3.61 Hz | +0.1 % | +0.3 % | +2.8 % | +2.8 % | +2.9 % |
| 2 edge | 4.69 Hz | −0.5 % | −0.5 % | −0.3 % | −0.2 % | −0.1 % |
| 3 torsion | 9.94 Hz | +6.8 % | +9.8 % | +10.7 % | −4.0 % | +0.2 % |
| 4 torsion with flap | 11.99 Hz | +6.5 % | +6.6 % | +11.8 % | −8.2 % | −2.5 % |

All beams are tapered and pretwisted, as the shell is. Flap and edge agree within 0.5 % on
the thin-walled sections (they were 3.3 % and 0.8 % low before the taper coupling); the
2D sections are 2.8 % high in flap because their caps hold about 5 % more carbon.

**Plane-section beams put the torsion modes 7 to 12 % high, and the gap is inertia.** A
4 % stiffness difference moves a frequency by about 2 %, and the Timoshenko beam on 2D
sections is only 1.9 % stiffer than the shell under a static tip torque, yet its first
torsion frequency is 11 % high (11.01 Hz against 9.94 Hz). The shell's torsion mode moves its
sections out of their plane shape: about 10 % of the mode's in-plane kinetic energy is
distortion, mostly of the large unsupported trailing-edge panels.

**GBT on the 2D sections carries that inertia.** Its distortional modes (the sections' own
in-plane modes, `solid.cross_section_modes`) come with their mass, coupled with the
rotation (`gbt_mass`). Four modes take the first torsion frequency from +10.7 % to −4.0 %
(−3.5 % before anisotropic-section-model 0.11.0 released the hoop force of the modes'
warping).
It was converged on the earlier cuts: eight modes or 40 elements moved it by under 0.1 %. The
GBT beam also gains the shell's denser set of torsion-distortion modes between 11 and 13 Hz,
which the plane-section beams do not have.

**The rest of the gap is the shell's, not the beam's.** The shell reference writes composite
`S8R` shells, which CalculiX expands into one `C3D20R` brick through the wall. Through a
sandwich panel that is one quadratic displacement, so the faces cannot slide over the foam
and the core's transverse shear costs nothing. The 2D sections mesh every ply, so their
panels bend with the core's shear, and the distortion of the panels is what lowers the
torsion modes. `sandwich_strip_check.py` bends a strip of the 70 % span skin (gelcoat,
triax, foam, triax) in CalculiX ([data/sandwich_strip.json](data/sandwich_strip.json)):

| Span | Composite `S8R` | `C3D20` bricks, 2 per ply | Beam, no core shear | Sandwich beam | `S8R` over bricks |
|---|---|---|---|---|---|
| 0.5 m | 126.6 Hz | 116.3 Hz | 127.2 Hz | 116.3 Hz | +8.9 % |
| 1 m | 31.75 Hz | 31.05 Hz | 31.79 Hz | 31.04 Hz | +2.3 % |
| 2 m | 7.94 Hz | 7.90 Hz | 7.95 Hz | 7.90 Hz | +0.6 % |

The bricks follow sandwich theory with the core's shear; the composite shell follows it
without. GBT with the foam made 100 times stiffer in transverse shear (`G13`, `G23`), as the
shell has it, puts the first torsion frequency within 0.2 % of the shell and the second
within 2.5 %. So the GBT beam on 2D sections, with the cores' shear, is the closer of the
two models to the blade; the shell's torsion frequencies are a few per cent high. A
layerwise or solid shell reference would settle it.

GBT with the thin-walled sections' modes (not shown, checked on the earlier cuts) leaves the
first torsion frequency where the Timoshenko beam has it (10.66 Hz with 4 modes on 6
elements, untapered). The
thin-walled modes are built from the wall's bending as a Kirchhoff plate, without the
cores' shear, and orthogonal to the rigid-section modes in the warping stiffness, so they
share the section rotation differently from the 2D modes.

Above 13 Hz the shell has local panel modes that a beam cannot have, so only the first
four modes are compared.

## Large flapwise deflection

The corotational Timoshenko beam carries a flapwise tip force up to 0.81 MN, which
deflects the tip 1.41 m, or 7 % of the span.

![Nonlinear](nonlinear.png)

The shell increments and beam load steps are shown as the discrete points they are, each
divided by its own model's linear value.

CalculiX's `NLGEOM` does not converge with the spar caps on their offsets: it stalls in
the first increment at any increment size. The nonlinear shell therefore has every stack
on the skin mid-surface, which puts the caps further out: it deflects 16 % less in flap than
the shell the static and modal runs use. So the nonlinear check compares how far each
model departs from its own linear solution (the shell's from its first increment, at 5 %
of the load), not the absolute deflection.

- Both models are close to linear at this deflection. At 25 % of the load the beam is
  0.998 of its linear solution and the shell 1.002, a difference of 0.3 %; the last shell
  increment (46 %) is 1.012, against 0.995 for the beam at 45 %.
- Tip shortening grows with the square of the tip deflection in both; for the same
  deflection the beam shortens about 14 % less than the shell without offsets.

CalculiX stopped converging at 46 % of the planned 1.8 MN load, so the plan's check up to
15 % span deflection is not reached.

## Files

| | |
|---|---|
| `run.py` | builds and runs every job, compares and plots |
| `make_shell_reference.py` | the shell blade runs (shell-fem, CalculiX) |
| `data/shell_reference.json` | shell results at the tip |
| `sandwich_strip_check.py`, `data/sandwich_strip.json` | the skin strip in CalculiX: composite shell against bricks and sandwich theory |
| `summary.json` | the beam results and the comparisons |
