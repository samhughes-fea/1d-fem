# `processing.transient`

Section 3 processing package for transient dynamics: global assembly, boundary conditions, linear Newmark and nonlinear HHT-alpha time integration. (The old `processing.dynamic` package was removed in 0.6.0.)

## Staged operations

| Class | File | Role |
|-------|------|------|
| `AssembleTransientGlobalSystem` | [`operations/assemble_transient_global.py`](operations/assemble_transient_global.py) | Global **K**, **M**, optional element **C** |
| `ModifyTransientGlobalSystem` | [`operations/modify_transient_global.py`](operations/modify_transient_global.py) | BCs on **K**, **M**, **C** |
| `IntegrateTransientSystem` | [`operations/integrate_transient_system.py`](operations/integrate_transient_system.py) | Newmark wrapper |

## Geometrically nonlinear transient

| Module | Role |
|--------|------|
| [`nonlinear_time_integration.py`](nonlinear_time_integration.py) | HHT-alpha with Newton per step on `M a + C v + F_int(u) = F(t) + g(t, u)`; energy balance |
| [`nonlinear_assembly.py`](nonlinear_assembly.py) | Global `F_int(u)` and `K_T(u)` of a mixed mesh from the elements' own internal force and tangent |

`TransientSimulationRunner` uses them when `[Transient] nonlinear = true` or `scheme = hht`.
