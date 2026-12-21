# CUDA / GPU-Native LOBPCG Implementations (`cuda/`)

GPU-native CUDA, HIP/ROCm, and heterogeneous accelerator implementations, kernels, direct source audits, benchmarks, and literature for **LOBPCG**.

*(Python GPU front-ends CuPy/PyTorch/JAX live under [`../python/`](../python/README.md); Kokkos C++ portability lives under [`../cpp/mgmol_kokkos/`](../cpp/mgmol_kokkos/README.md); Fortran OpenMP-GPU offload in ABINIT lives under [`../fortran/abinit/`](../fortran/abinit/README.md); Julia GPU arrays live under [`../julia/lobpcgeigensolver_jl/`](../julia/lobpcgeigensolver_jl/README.md).)*

## Directory Structure

```text
cuda/
├── README.md         # This overview, 4-implementation GPU comparison matrix, and adoption roadmap
├── src/              # Unified uLOBPCG CUDA/HIP kernels (blocked SpMM, mixed QR, Cholesky RR)
├── tests/            # GPU numerical accuracy, mixed-precision, and host–device parity tests
├── benchmarks/       # GPU throughput, memory-footprint, and mixed-precision scaling benchmarks
├── docs/             # Direct GPU kernel audits (MAGMA, AmgX, nvGRAPH) & cuSOLVER/rocSOLVER notes
├── papers/           # GPU-focused TeX notes and bibliography
├── pdfs/             # Language-level open-access PDFs & git-ignored local_pdfs/
├── magma_sparse/     # MAGMA-Sparse (`magma_{s,d,c,z}lobpcg`, directly audited)
├── nvidia_amgx/      # NVIDIA AmgX (`LOBPCG_EigenSolver`, directly audited)
├── nvgraph_cugraph/  # NVIDIA nvGRAPH / legacy RAPIDS cuGraph spectral LOBPCG (NVR-2016-001)
└── mplobpcg/         # MPLOBPCG two-stage mixed-precision CUDA LOBPCG (Kressner, Ma, & Shao 2023)
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Audited & Surveyed GPU Implementations

| Implementation | Audited Commit / Reference | Key Authors / Maintainers | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**MAGMA-Sparse**](magma_sparse/README.md) | `icl-utk-edu/magma` [`c5bb5ce1`](https://github.com/icl-utk-edu/magma/commit/c5bb5ce1) (2026-12-17, `zlobpcg.cpp`) | `@hartwiganzt`, `@stomov`, `@mgates3`, J. Dongarra | 1 $A$ ($\le m$ vecs, `BSpMV`; $B = I$) | Conditional $W \perp X$ (if $T \neq I$) + `magma_zgegqr_gpu` (**`PRECISION_s` SWAP bug!**) | Implicit diag. + host `zheev`/`zhegvd` + `condestG` drop $P$; real/complex FP32/FP64 | None / **Yes** (lines 536–572) |
| [**NVIDIA AmgX**](nvidia_amgx/README.md) | `NVIDIA/AMGX` [`91a8413e`](https://github.com/NVIDIA/AMGX/commit/91a8413e) (2026-07-09, `lobpcg_eigensolver.cu`) | NVIDIA AmgX team / M. Naumov | 1 $A$ (**$m = 1$ largest only**; $B = I$; precond `#ifdef` disabled) | Unit-norm scaling only; no $W \perp X$ | Implicit $3 \times 3$ diag. + host `Lapack::sygv`; real FP32/FP64 | None / No |
| [**`nvGRAPH` / Legacy `cuGraph`**](nvgraph_cugraph/README.md) | Naumov & Moon (2016, NVR-2016-001 Alg. 2); retired from current `cugraph` `d8df1030` & `raft` `25f76a8e` | M. Naumov, T. Moon, `@afender` | 1 $L$-SpMM ($p \le 32$, no locking) | Individual block ortho; no $W \perp_B X$ | Explicit Cholesky-reduced RR + `condestG` drop $P$; standard & diag. $B$; real FP32/FP64 | Graph nullspace shift / No |
| [**`MPLOBPCG` (Kressner et al. 2023)**](mplobpcg/README.md) | *Numer. Algorithms* 94(4):1653–1671 (`arXiv:2302.12528v1`; code unreleased) | D. Kressner, Y. Ma, `@myshao` | 1 $A$ ($m$ vecs; $B = I$) + FP32 Cholesky solve | HL + Duersch LQ + **Alg. 2 mixed-precision QR** | Two-stage FP32→FP64 standard dense RR (`cuSOLVER`); real/complex | None / No |

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Keep all $n \times m$ tall-skinny multivectors GPU-resident**: Adopt MAGMA-Sparse's blocked GPU SpMM (`SELL-P`/CSR) and final exact GPU Rayleigh--Ritz (`heevd_gpu`), plus `nvGRAPH`'s optional contiguous no-compaction mode for small blocks ($m \le 32$) and explicit Cholesky RR (`potrf` + `trsm`).
2. **Adopt `MPLOBPCG` Algorithm 2 mixed-precision QR** (25.7%–34.5% GPU QR speedup) and **two-stage FP32→FP64 warm starts** generalized to $B \succ 0$ and arbitrary preconditioners (such as AmgX GPU AMG as an external `T`, rather than AmgX's single-vector `lobpcg_eigensolver.cu`).
3. **Adopt `bfloat16` preconditioners** and optional `FP32xFP32->FP64` Gram accumulation (Fattebert & Prokopenko, 2026) while enforcing all seven core stability safeguards and fixing MAGMA's `PRECISION_s` SWAP and early-exit bugs.
