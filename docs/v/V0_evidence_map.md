# V0 · Validation and verification index

This document is the navigation hub for validation- and verification-oriented evidence across the repository.

**Parent:** the [V manual](index.md)

**Related docs:** [`src/onedfem/processing/`](../../src/onedfem/processing), [`validation/README.md`](../../validation/README.md), [`verification/README_ROARK_VERIFICATION.md`](../../verification/README_ROARK_VERIFICATION.md)

## Purpose

The repository contains both validation and verification documentation, but the material is distributed across several trees. This index collects the main entry points so readers can understand where numerical credibility evidence lives.

## Start here

| Goal | Document |
|------|----------|
| Understand the post-processing evidence layer | [`src/onedfem/processing/`](../../src/onedfem/processing) |
| Understand validation workflows | [`validation/README.md`](../../validation/README.md) |
| Understand verification workflows | [`verification/README_ROARK_VERIFICATION.md`](../../verification/README_ROARK_VERIFICATION.md) |
| Inspect Roark-based verification | [`../verification/README_ROARK_VERIFICATION.md`](../../verification/README_ROARK_VERIFICATION.md) |

## Validation entry points

- [V21 · The Princeton beam](V21_princeton_beam.md), against measurements
- [V22 · A beam with its tip in water](V22_beam_partly_in_water.md), against measurements
- [`validation/README.md`](../../validation/README.md)
- [`../validation/README_VALIDATION_ABAQUS.md`](../../validation/README_VALIDATION_ABAQUS.md)
- [`../validation/static/README_VALIDATION_STATIC.md`](../../validation/static/README_VALIDATION_STATIC.md)
- [`../validation/static/README_VALIDATION_NONLINEAR_STATIC.md`](../../validation/static/README_VALIDATION_NONLINEAR_STATIC.md)
- [`../validation/eigen/README_VALIDATION_EIGEN.md`](../../validation/eigen/README_VALIDATION_EIGEN.md)
- [`../validation/buckling/README_VALIDATION_BUCKLING.md`](../../validation/buckling/README_VALIDATION_BUCKLING.md)
- [`../validation/harmonic/README_VALIDATION_HARMONIC.md`](../../validation/harmonic/README_VALIDATION_HARMONIC.md)
- [`../validation/transient/README_VALIDATION_TRANSIENT.md`](../../validation/transient/README_VALIDATION_TRANSIENT.md)

## Verification entry points

- [`verification/README_ROARK_VERIFICATION.md`](../../verification/README_ROARK_VERIFICATION.md)
- [`../verification/README_ROARK_VERIFICATION.md`](../../verification/README_ROARK_VERIFICATION.md)

## Why this matters

Validation and verification evidence are central to the publication readiness of `1d-fem`. This index keeps that evidence discoverable at the documentation layer rather than requiring readers to infer it from folder names alone.
