# CUDA / GPU-Native Tests (`cuda/tests/`)

GPU numerical accuracy, host–device parity, and mixed-precision regression tests (CUDA / HIP).

## Core Test Categories

- Exact precision verification for `FP32`, `FP64`, `BF16` preconditioning (verifying immunity to IEEE `FP16` underflow at $6.1 \times 10^{-5}$), and `FP32xFP32->FP64` Gram accumulation.
- Algorithm 2 mixed-precision QR orthogonality tests (Kressner et al., 2023) vs. `cuSOLVER` `DGEQRF` / `rocSOLVER`.
- Device-resident Cholesky Rayleigh--Ritz tests verifying graceful two-block recovery and truthful `failureFlag` on indefinite or near-singular $\widehat{G}_B$.
