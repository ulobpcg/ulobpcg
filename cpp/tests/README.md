# C++ Tests (`cpp/tests/`)

GoogleTest / Catch2 / CTest unit, template-precision, Kokkos, and Trilinos/MFEM regression tests.

## Core Test Categories

- Policy coverage across all `OrthoManager` backends (`SinglePassCholeskyQR`, `ShiftedCholeskyQR2`, `SVQBDrop`) with active `LOBPCGRitzFailure` / rank-deficiency recovery even under full orthogonalization.
- Mixed-precision multivector + higher-precision Gram accumulation ablation tests (matched problem, initial vectors, and preconditioner against uniform FP32).
- Generalized FEM mass-matrix pencils and non-invariant constraints $Y^* B x = 0$.
