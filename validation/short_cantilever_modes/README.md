# Short cantilevers: section modes against a C3D20 solid

This is a check along the span of the beams that carry section modes. It compares them
with a 3D solid on short cantilevers, where end effects reach the whole span. The
quantities compared are the twist and its slope near the clamp, the root warping, the flange
shear lag and the distortion behind a rib (R23 verification rows 5 to 9). The harness is
ready for anisotropic-section-model's generalised (spectral) basis (P2): when it lands, it
becomes one more entry in `mode_basis_preview.py`.

## Cases

The section is the thin aluminium box of `tests/test_gbt_2d_sections.py`: 0.3 m wide (`y`),
0.12 m deep (`z`), 2 mm walls, Q8 2D mesh, 24 elements along each wall, mitred corners.

| case | span | load | what it shows |
|---|---|---|---|
| `torque` | 0.6 m (2b) | 1 kN m at the tip | restrained warping, twist slope at the clamp, distortion |
| `flap_shear` | 0.6 m | 5 kN flapwise at the tip | flange shear lag |
| `web_load` | 1.2 m (4b) | 10 kPa down on the right web, whole span | eccentric load: distortion and twist |
| `web_load_rib` | 1.2 m | the same, rigid diaphragm at L/2 | distortion behind a rib |
| frequencies | 0.6 m | free vibration, 24 modes | the frequency range in which a beam with section modes holds (P8) |

**Solid** (`make_reference.py`, about 1 min with `ccx` 2.21): the same 2D mesh extruded
into `C3D20` bricks, 12.5 mm long, with the root face clamped.

- The tip loads are the Saint-Venant traction of the tip forces, taken from ASM's 2D
  analysis of the mesh and lumped consistently on the tip face, so the free tip adds no end
  effect of its own.
- The web load is a body force over the web bricks, with the exact resultant.
- The rib is a set of `*EQUATION`s at one node layer: the in-plane motion is rigid there,
  and the axial motion is left free.
- It runs on one thread. Multithreaded SPOOLES gave different solutions from run to run on
  these decks: the torque tip warping changed by a factor of 10. The single-thread result
  agrees with the iterative solver to 0.4 %.

**Beams** (`beams.py`, `run.py`, about 6 min): every model has one element per brick
length and is clamped with all of its extra DOFs held. The models are Timoshenko and
Benscoter on the thin-walled section, and `LinearGBTBeamElement3D` on the thin-walled
section (warping only; 4 and 8 distortional modes; 8 modes with 8 shear-lag modes on 8 wall
elements) and on the 2D section (4 and 8 modes).

## The same measure for the solid and the beams

Every span quantity is a linear functional of the displacements at the 96 mid-thickness
points of the 2D mesh (`cases.Functionals`):

- **twist**: the circulation of the in-plane displacement round the midline, divided by
  twice the enclosed area. This is the rotation that does work with a Bredt flow; it is
  rigid-exact, and the box distortion mode adds nothing to it;
- **warping amplitude**: the axial displacement less its plane fit, projected on the
  Saint-Venant torsional warping `omega` (it equals `theta'` where the section warps
  freely);
- **distortion**: `(d13 - d24) / 2`, the elongations of the two box diagonals.

The solid gives each quantity exactly at its node layers. Inside a brick the quantity is
quadratic in `x`, so it is drawn through the brick's own shape functions. A beam is
evaluated through its element interpolation and the section's displacement map: linear for
the six beam DOFs and `b`, cubic Hermite for the distortional amplitudes `a`. The flange
stresses are Gauss-point values, from the solid's mid-thickness Gauss row and from the
beams' `wall_stresses.csv` at the section Gauss points. Nothing is smoothed.

## Results

![Torque](torque.png)

| tip torque, L = 2b | solid | Timoshenko | Benscoter | GBT thin, 4 modes | GBT 2D, 8 modes |
|---|---|---|---|---|---|
| tip twist | 1.792 mrad | +0.9 % | −2.2 % | +0.7 % | −0.1 % |
| twist rate at x = 37.5 mm | 2.98 mrad/m | +0.9 % | −12.6 % | −0.5 % | −3.6 % |
| tip warping amplitude | 0.17 mrad/m | ×17 | ×17 | −2.6 % | −2.3 % |
| tip distortion | −165 µm | none | none | +0.2 % | −0.3 % |
| flange edge σxx at the root | 0.19 MPa | 0 | 5.9 MPa | +13 % | — |

- **The clamped box does not warp; it distorts instead.** Over this span the solid's warping
  amplitude reaches only 6 % of the Saint-Venant value. The distortion grows linearly from
  the root, and the twist is within 0.1 % of `T L / GJ`. The walls are thin (2 mm), so the
  distortional stiffness is low, and the distortion is still growing linearly at the tip. Holding the
  warping at the root therefore makes the section shear in its plane rather than store a
  bimoment. Benscoter and GBT without modes predict a restrained warping stress of
  up to 7.6 MPa at the root flange edge and a twist rate 12.6 % low at the clamp. The tip twist is close for
  every model only because the errors cancel. GBT with distortional modes matches the
  solid's warping, distortion and twist slope within 0.5 to 3 %. A converged twist is
  therefore not evidence that the warping and distortion are right.
- **Shear lag.** At L/8, GBT's flange stress is within 1.5 % of the solid at the centre
  and at 0.8 of the half-width. A plane-section beam is off by 10 % and 5 %. In the first
  brick row at the clamp the solid also has the clamp's in-plane (Poisson) restraint, which
  no beam carries. There GBT is 2 to 7 % off at the centre and 13 to 18 % off near the edge.

![Shear lag](shear_lag.png)

- **Distortion behind a rib.** For the eccentric web load the thin-walled GBT follows the
  solid within 1 % in twist and 0.5 to 3 % in distortion, with and without the rib. A rib at
  L/2 cuts the tip distortion by 4.5 times. Inboard of the rib the distortion changes sign
  and stays at about 20 µm, which GBT reproduces within 6 %. Beams without modes miss 36 to
  40 % of the twist without the rib.

![Distortion](distortion.png)

- **Frequency range (P8, at rest).** Ten local flange modes of this box lie below
  Timoshenko's first mode (337 Hz). With 8 modes, 2D GBT matches the solid's first 18
  frequencies, up to 429 Hz, within 2 % (1.4 % at worst). With 4 modes it matches up to
  234 Hz. Thin-walled GBT is 2 to 4 % low on the local modes; the cause is not looked
  into here. Centrifugal prestress of the section modes is not checked here.

![Frequencies](frequencies.png)

`summary.json` holds every value and error, and `run.py` prints the full table.

## The mode-basis beam (preview)

`mode_basis_preview.py` runs `LinearGeneralisedModeBeamElement3D` (#211) on ASM's
`"beam"` and `"solid_gbt"` bases (anisotropic-section-model#203). It runs only when the
installed provider has `mode_basis`, and it covers the tip-load cases, because the element
takes no wall loads yet. With the tip traction's work on every field as the load, the
solid GBT basis with 8 modes reaches the solid's torque response to 0.03 % in twist, 0.1 %
in distortion and 0.1 % in twist rate at the clamp. Its tip flap deflection is 2.4 % stiff,
on the safe side of the solid as a Ritz basis must be. With the torque given only as a point
moment on `theta_x`, the same basis twists 7 times too much. Its fields are mass-orthogonal
to the rigid motions, so a load on the six standard DOFs alone acts as a distributed in-plane
traction that bends the flanges. For a general basis, point loads need the load vector of
their traction (`Phi^T f`). `ModeBasis` should also expose its fields, or a nodal
displacement map, so that the beam's displacements and stresses can be recovered on the
section. The preview copies `Phi` out of `solid_mode_basis` to get them.

## Running

```bash
python validation/short_cantilever_modes/make_reference.py            # solids, needs ccx
python validation/short_cantilever_modes/make_reference.py frequencies
python validation/short_cantilever_modes/run.py                       # beams, figures, summary.json
python validation/short_cantilever_modes/mode_basis_preview.py        # needs contract 3.5
```

`tests/test_short_cantilever_modes.py` checks the references and the 4-mode GBT torque case.
