# CUDA / GPU-Native LOBPCG Implementations (`cuda/`)

GPU-native CUDA, HIP/ROCm, OpenACC, and heterogeneous accelerator implementations, kernels, benchmarks, and literature for **LOBPCG**.

*(Python GPU front-ends such as CuPy, PyTorch, and JAX are documented under [`../python/`](../python/README.md); Kokkos C++ portability backends are cross-referenced in [`../cpp/`](../cpp/README.md); Julia GPU arrays via `CuArray`/`ROCArray` are documented in [`../julia/`](../julia/README.md).)*

## Directory Structure

```text
cuda/
├── README.md        # This overview, GPU kernel survey, and adoption roadmap
├── src/             # CUDA / HIP / OpenACC kernels (blocked SpMM, mixed-precision QR, Cholesky RR)
├── tests/           # GPU numerical accuracy, mixed-precision, and host-device parity tests
├── benchmarks/      # GPU throughput, memory-footprint, and mixed-precision scaling benchmarks
├── docs/            # GPU memory-layout notes, vendor BLAS/LAPACK audits (cuSOLVER/rocSOLVER)
├── papers/          # GPU-focused LOBPCG TeX notes and bibliography
└── pdfs/            # Open-access GPU manuscripts & git-ignored local_pdfs/
```

## Surveyed Implementations & Literature

### 1. MAGMA-Sparse (`icl-utk-edu/magma`)
- **Repository**: [`icl-utk-edu/magma`](https://github.com/icl-utk-edu/magma) (MAGMA Sparse iterative solver component: `slobpcg`, `dlobpcg`, `clobpcg`, `zlobpcg`).
- **Key Authors / Maintainers**: Hartwig Anzt ([`@hartwiganzt`](https://github.com/hartwiganzt)), Stanimire Tomov ([`@stomov`](https://github.com/stomov)), Mark Gates ([`@mgates3`](https://github.com/mgates3)), Jack Dongarra (org [`icl-utk-edu`](https://github.com/icl-utk-edu)).
- **Key Publication**: H. Anzt, S. Tomov, & J. Dongarra, *Accelerating the LOBPCG Method on GPUs Using a Blocked Sparse Matrix Vector Product*, *Proc. HPC '15* (Society for Computer Simulation International, ISBN `978-1-51080-101-1`, 2015).
- **Architecture**: Hybrid CPU/GPU LOBPCG pairing a custom blocked GPU SpMM (`BSpMV` / `SELL-P` / `CSR`) with sparse GPU preconditioners (Block-Jacobi, ILU) and MAGMA dense eigensolvers for the small $3m \times 3m$ Rayleigh--Ritz step.

### 2. NVIDIA AmgX (`NVIDIA/AMGX`)
- **Repository**: [`NVIDIA/AMGX`](https://github.com/NVIDIA/AMGX)
- **Key Contributors**: NVIDIA AmgX team (org [`NVIDIA`](https://github.com/NVIDIA); historical LOBPCG contributor Maxim Naumov — no verified active personal GitHub handle).
- **Overview**: NVIDIA's multi-GPU algebraic multigrid and iterative solver library, historically exposing GPU-accelerated LOBPCG paired with AMG preconditioning for large sparse SPD systems.

### 3. NVIDIA `nvGRAPH` / RAPIDS `cuGraph`
- **Repository**: [`rapidsai/cugraph`](https://github.com/rapidsai/cugraph) (successor to CUDA Toolkit's `nvGRAPH`; key engineering lead Alex Fender [`@afender`](https://github.com/afender)).
- **Overview**: GPU-accelerated spectral graph partitioning and spectral clustering pipelines using LOBPCG for extreme eigenvectors of sparse graph Laplacians.

### 4. Two-Stage Mixed-Precision GPU LOBPCG (`MPLOBPCG` — Kressner, Ma, & Shao, 2023)
- **Publication**: D. Kressner (no verified personal GitHub handle), Y. Ma (no verified personal GitHub handle), & M. Shao ([`@myshao`](https://github.com/myshao)), *A Mixed Precision LOBPCG Algorithm*, *Numerical Algorithms* 94(4):1653–1671 (2023), DOI [`10.1007/s11075-023-01550-9`](https://doi.org/10.1007/s11075-023-01550-9) (`arXiv:2302.12528v1`).
- **Overview**: CUDA/`cuSOLVER` GPU implementation for standard HPD eigenproblems ($B = I$) targeting FP64 accuracy ($\tau = 10^{-12}$) via FP32 complete Cholesky preconditioning, two-stage FP32$\to$FP64 refinement (Algorithm 3), and mixed-precision QR (Algorithm 2: FP32 Householder QR $\to$ FP64 preconditioning $\to$ FP64 CholeskyQR, trimming GPU QR cost by $25.7\%\text{--}34.5\%$ vs. `cuSOLVER` `DGEQRF` on Nvidia GTX 1080 and A30). Standalone repository not publicly released (also cataloged under [`../agnostic/`](../agnostic/README.md)).

### 5. Domain-Specific GPU LOBPCG Kernels
- **ABINIT (CUDA / HIP / OpenMP-offload)** & **Octopus (CUDA / OpenCL / GPU)**: GPU-accelerated plane-wave and real-space DFT LOBPCG kernels (see [`../fortran/`](../fortran/README.md)).
- **Kokkos GPU LOBPCG (Nvidia H100)** (J.-L. Fattebert [`@jeanlucf22`](https://github.com/jeanlucf22) & A. Prokopenko [`@aprokop`](https://github.com/aprokop), 2026, `arXiv:2612.13335v1`): Custom `FP32xFP32->FP64` Gram accumulation GEMMs + `bfloat16` multigrid V-cycles (see [`../cpp/`](../cpp/README.md)).

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

1. **Keep all $n \times m$ tall-skinny multivectors strictly GPU-resident**: Minimize host–device synchronization to scalar convergence checks and small $q \times q$ Rayleigh--Ritz solves (or run batched `cuSOLVER`/`rocSOLVER` `potrf` + `trsm` + `syevd` on device).
2. **Adopt blocked GPU SpMM (`Anzt et al., 2015`)** and **Algorithm 2 mixed-precision QR (`Kressner et al., 2023`)** for FP64 GPU standard eigenproblems where orthogonalization dominates runtime.
3. **Adopt `bfloat16` over IEEE `float16` for 16-bit GPU preconditioners** (`Fattebert & Prokopenko, 2026`) so wide exponent range prevents residual underflow near convergence, and exploit native `FP32xFP32->FP64` tensor/GEMM accumulation where exposed by cuBLAS/rocBLAS.
4. **Never drop the seven core stability safeguards on GPU**: Unlike legacy GPU ports (such as CuPy's SciPy-1.4-era port), GPU `uLOBPCG` must include sticky scale-aware explicit Gram switching, `trsm` (not `inv`) in Cholesky RR, precision-scaled `condestG` drop-$P$ restarts, non-invariant constraints $Y$, and final exact Rayleigh--Ritz.
