# `MPLOBPCG` Two-Stage Mixed-Precision CUDA LOBPCG (Kressner, Ma, & Shao, 2023)

> CUDA/`cuSOLVER` mixed-precision LOBPCG algorithm targeting full FP64 accuracy ($\tau = 10^{-12}$) on standard HPD problems ($B = I$) via complete FP32 Cholesky preconditioning, two-stage FP32→FP64 refinement, and mixed-precision QR.

*(Part of [`cuda/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Standalone paper code not publicly released (benchmarked in CUDA/`cuSOLVER` on NVIDIA GTX 1080 and A30) |
| **Audited Revision / Reference** | Audited from *Numerical Algorithms* 94(4):1653–1671 (2023) and `arXiv:2302.12528v1` (Sect. 3 & 5, Algs. 2–3) |
| **Key Authors / Maintainers** | Daniel Kressner (EPFL), Yuxin Ma (Charles Univ. / Fudan), Meiyue Shao ([`@myshao`](https://github.com/myshao), Fudan Univ.) |
| **License** | arXiv non-exclusive distribution (archived in git-ignored `pdfs/local_pdfs/`) |
| **Primary Publication(s)** | D. Kressner, Y. Ma, & M. Shao, *A Mixed Precision LOBPCG Algorithm*, *Numerical Algorithms* 94(4):1653–1671 (2023), DOI [`10.1007/s11075-023-01550-9`](https://doi.org/10.1007/s11075-023-01550-9) (`arXiv:2302.12528v1`) |

## Directory Structure

```text
mplobpcg/
├── README.md        # This architectural audit, comparative assessment, and adoption guide
├── src/             # Source pointers, audited excerpts, patches, or adapters
├── tests/           # Parity, precision, and regression tests
├── benchmarks/      # Reproducible accuracy and timing harnesses
├── docs/            # Line-by-line audit notes and issue tracking
├── papers/          # TeX notes and BibTeX references
└── pdfs/            # Open-access PDFs and git-ignored local_pdfs/
```

## Architecture & Algorithmic Profile

| Dimension | Audited Behavior |
| :--- | :--- |
| **Pencil & Precision** | **Standard ($B = I$) HPD only**; real and complex two-stage mixed precision (Stage 1 FP32 → Stage 2 FP64) with FP32 complete Cholesky preconditioner. |
| **Operator Cost / Iter** | **1 block $A$-call** ($m$ vecs) per step + 1 FP32 Cholesky triangular solve. |
| **Basis & Orthogonalization** | Improved Hetmaniuk--Lehoucq + Duersch LQ orthogonalization (`Alg. 7`) + **Algorithm 2 mixed-precision QR** (FP32 Householder QR → FP64 preconditioning $W R_l^{-1}$ → FP64 CholeskyQR, cutting GPU QR time by $25.7\%\text{--}34.5\%$ vs. `cuSOLVER` `DGEQRF`). |
| **Gram Assembly & Rayleigh--Ritz** | Standard dense Rayleigh--Ritz in FP32 (Stage 1) and FP64 (Stage 2). |
| **Locking & Stopping** | **Omits soft/hard locking** in Algorithm 3; Stage 1 stops at $\tau = 5 \times 10^{-6}$, Stage 2 refines to $\tau = 10^{-12}$. |
| **Failure Recovery & Restarts** | Resets $P = [\,]$ at Stage 1 → Stage 2 promotion; no drop-$P$ runtime recovery or `condestG` monitor. |
| **Constraints $Y$ & Final Exact RR** | **None** (no linear constraints $Y$, no $B \neq I$); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | CPU and NVIDIA GPU (`cuBLAS`/`cuSOLVER`), achieving $1.43\times$ (CPU) to $1.67\times$ (GTX 1080 sparse) and $2.5\times\text{--}5.0\times$ (GTX 1080 complex dense), moderating to $\sim 1.3\times$ on A30. |

## Verified Findings & Notable Limitations

- Algorithm 2 mixed-precision QR delivers $25.7\%\text{--}34.5\%$ GPU QR speedups without requiring higher-than-working precision.
- Complete FP32 sparse Cholesky of $A$ is infeasible when matrix-free or when 3-D fill-in is excessive, and keeping all Stage 2 multivectors in FP64 does not reduce peak vector memory.
- Note that mixed-precision preconditioning in `lobpcg.m` Rev. 4.17+ and SciPy 1.4+ already works for generalized $B \neq I$ and arbitrary user preconditioners.

## Comparative Assessment

Complements SciPy and `lobpcg.m` with a fast mixed-precision GPU QR kernel and an explicit two-stage warm-start protocol, but is narrower in scope ($B = I$ only, explicit $A$ for complete Cholesky, no locking, no constraints $Y$, no public code release).

## Adoption Recommendations for `uLOBPCG`

Adopt two mechanisms in `uLOBPCG`: (1) an optional **automated two-stage FP32→FP64 warm-start driver** generalized to $B \succ 0$, constraints $Y$, and arbitrary user preconditioners; and (2) **Algorithm 2 mixed-precision QR** as an accelerated FP64 GPU orthogonalizer for $B = I$.

## References & PDFs

- D. Kressner, Y. Ma, & M. Shao (2023), DOI [`10.1007/s11075-023-01550-9`](https://doi.org/10.1007/s11075-023-01550-9), `arXiv:2302.12528v1`.
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/kressner2023_mixed_lobpcg_arxiv_2302.12528.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
