# Python Tests (`python/tests/`)

`pytest` unit, numerical-stability, mixed-precision, and constraint regression test suites for Python LOBPCG implementations.

## Core Test Categories

- **SciPy parity & bug-regression tests**: Non-mutation of caller `X` (`scipy#27264`), `tol = 0` attainable-accuracy runs (`scipy#27270`), `complex64` explicit-Gram switching, non-finite Gram matrix handling (`scipy#27272`), non-permanent `forcedRestart` (`scipy#27266`), and `condestG`-guarded forced iterations past convergence (`scipy#27268`).
- **Non-invariant linear constraints $Y$**: Standard and generalized $B \succ 0$, unpreconditioned and Schur-preconditioned, ill-conditioned $Y$, and mixed-precision preconditioner checks (`scipy#27265`).
- **Genuine FP32 vs. FP64 solve verification**: Programmatic LAPACK dispatch assertions (`spbtrs` vs. `dpbtrs` via `scipy.linalg.get_lapack_funcs`) so mixed-precision tests verify actual arithmetic precision.
- **Cross-backend checks**: NumPy, CuPy, PyTorch (including autograd `gradcheck` on eigenspaces), and JAX (`jax.jit` static-shape execution).
