# C Tests (`c/tests/`)

C/CMake/CTest unit, MPI parallel, and finite-precision regression tests for C LOBPCG implementations.

## Core Test Categories

- Regression test specifically triggering `P` Cholesky breakdown (`sizeP = 0`) to verify clean two-block recovery without stale `gramPAX` corruption.
- Standard & generalized HPD pencils ($B \succ 0$) in `float`, `double`, `_Complex float`, and `_Complex double`.
- Invariant and non-invariant linear constraints $Y^* B x = 0$ (unpreconditioned and Schur-complement preconditioned).
- MPI distributed multivector consistency against serial dense LAPACK reference solutions.
