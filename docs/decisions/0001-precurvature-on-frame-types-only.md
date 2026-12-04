# 0001. `precurvature.txt` is geometry, and only frame types take it

- Status: accepted
- Date: 2026-12-03

## Context

`precurvature.txt` gives each element `[k_x0, k_y0, k_z0]`. On the element types with
`supports_element_frame` (the linear beams, the corotational line from 0.5.1 on and
`GEBTUnshearableBeamElement3D`) it is geometry: the element is the arc, or the twisting
element, between its nodes and is stress-free at rest
([element_frames.md](../element_library/element_frames.md)). On the other types (bar,
truss, the total and updated Lagrangian beams, `CorotationalBeamElement3D`,
`GeometricallyExactShearDeformableBeam3D`) it was a reference strain `E_0` on the straight
chord, so an unloaded element bent or twisted towards the curvature. The same input file
meant two different structures depending on the element type, which the capability
screen of November 2026 flagged. No job, example, validation case or test used a nonzero
row on those types.

## Decision

A nonzero row of `precurvature.txt` on an element type without `supports_element_frame`
is an error (`ValueError` when the element is built), naming the types that take it. An
all-zero row stays accepted on every type, since many jobs carry a zero file.

## Consequences

- One meaning for the file: curvature and pretwist are always geometry.
- A curved member on those element types is meshed as a chain of straight elements
  (nodes on the curve), or uses a frame type.
- If one of those types later gains rotated and curved geometry, it sets
  `supports_element_frame = True` and the check lets it through with no other change.
