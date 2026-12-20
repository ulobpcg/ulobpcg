# CUDA / GPU-Native Documentation (`cuda/docs/`)

GPU kernel design guides, vendor BLAS/LAPACK audits (`cuBLAS`, `cuSPARSE`, `cuSOLVER`, `rocBLAS`, `rocSOLVER`), and synchronization guidelines.

## Key Architectural Principles

- Keep all $n \times m$ multivectors (`X, W, P, AX, AW, AP, BX, BW, BP`) strictly device-resident; never copy full blocks back to host per iteration.
- Use triangular solves (`trsm`) rather than explicit inverse (`inv`) in GPU Cholesky Rayleigh--Ritz.
- Support optional CUDA-Graph / static-shape masked execution (inspired by JAX) to eliminate per-step kernel launch overhead for small/moderate $n$.
