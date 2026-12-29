# V8 · Eigen and linear buckling benchmark suite

Pinned benchmark jobs:

- [`jobs/job_benchmark_eigen_cantilever/`](../../jobs/job_benchmark_eigen_cantilever/)
- [`jobs/job_benchmark_linear_buckling_column/`](../../jobs/job_benchmark_linear_buckling_column/)

## Purpose

This suite promotes eigen and linear buckling from smoke-only execution toward acceptance-level benchmark coverage.

## Acceptance criteria

### Eigen

- frequencies file exists
- mode-shapes file exists
- primary artifact manifest exists
- frequencies are positive
- first benchmark frequencies match the pinned repository reference values within the documented tolerance

### Linear buckling

- buckling load-factors file exists
- buckling mode-shapes file exists
- primary artifact manifest exists
- load factors are finite and positive
- the first benchmark load factor matches the pinned reference value within the documented tolerance

## Published values

`tests/test_coupled_beams_published.py` compares beams whose mass centre is off the shear centre with
the exact results printed in S. H. R. Eslimy-Isfahany,
[*Dynamic response of thin-walled composite structures with application to aircraft wings*](https://openaccess.city.ac.uk/id/eprint/7719/),
PhD thesis, City University London, 1998. Kind of check: published study.

| Case | Compared | Tolerance |
|---|---|---|
| Goland's wing, cantilever | first 5 flap-torsion frequencies (Fig. 7-8) | 0.1 % + 0.05 rad/s |
| Wind turbine blade of Petersen (1979), cantilever, no axial load | first 5 flap-torsion frequencies (Table 7-8) | 0.1 % + 0.05 rad/s |
| Goland's wing as a column, four sets of end conditions | flexural-torsional buckling load (Table 4-2) | 0.1 % |

0.05 rad/s is half of the last printed digit. The mesh gives 0.04 % on 80 elements (frequencies) and
0.06 % on 40 (buckling), falling with the element length squared.

## Scope note

The pinned jobs are repository acceptance benchmarks, not yet literature-tolerance closures. They lock artifact contract and baseline positivity/shape expectations while full external-reference benchmarks are still being curated.
