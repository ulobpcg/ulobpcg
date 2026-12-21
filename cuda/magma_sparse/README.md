# MAGMA-Sparse (`magma_{s,d,c,z}lobpcg`)

> Hybrid CPU/GPU CUDA/HIP LOBPCG implementation in MAGMA-Sparse pairing blocked GPU SpMM (`BSpMV`/`SELL-P`/`CSR`) with GPU QR (`magma_zgegqr_gpu`), `lobpcg.m` Rev. 4.13-style `condestG` restarts, host LAPACK `zhegvd`, and final exact Rayleigh--Ritz postprocessing.

*(Part of [`cuda/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`icl-utk-edu/magma`](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp) (`sparse/src/zlobpcg.cpp`, `sparse/blas/zlobpcg_{maxpy,residuals,shift}.cu`) |
| **Audited Revision / Reference** | Audited at commit [`c5bb5ce1`](https://github.com/icl-utk-edu/magma/commit/c5bb5ce1) (2026-12-17, `sparse/src/zlobpcg.cpp` lines 1–654) |
| **Key Authors / Maintainers** | Hartwig Anzt ([`@hartwiganzt`](https://github.com/hartwiganzt)), Stanimire Tomov ([`@stomov`](https://github.com/stomov)), Mark Gates ([`@mgates3`](https://github.com/mgates3)), Jack Dongarra (org [`icl-utk-edu`](https://github.com/icl-utk-edu)) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | H. Anzt, S. Tomov, & J. Dongarra, *Accelerating the LOBPCG Method on GPUs Using a Blocked Sparse Matrix Vector Product*, *Proc. HPC '15* (SCS, ISBN `978-1-51080-101-1`, 2015) |

## Directory Structure

```text
magma_sparse/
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
| **Pencil & Precision** | **Standard ($B = I$) only** (`A * X = evalues * X`); real and complex `float`/`double` generated via `@precisions normal z -> s d c` (`slobpcg`, `dlobpcg`, `clobpcg`, `zlobpcg`). |
| **Operator Cost / Iter** | **1 block $A$-call** ($\le m$ single-vector apps) via blocked GPU SpMM (`magma_z_bspmv_tuned`, line 303). |
| **Basis & Orthogonalization** | Left/right sparse GPU preconditioning (`applyprecond_left`/`right`, lines 281–282); explicit $W \perp X$ **only when `precond_par->solver != Magma_NONE`** (lines 286–291); GPU QR (`magma_zgegqr_gpu(ikind=3)`) on $W$ and $P$ with `trsm` update of `blockAP`. |
| **Gram Assembly & Rayleigh--Ritz** | Always **implicit diagonal blocks** (`gramB` set to $I$ at line 365; `gramA(0:n,0:n) = diag(evalues)` at line 424; `X'AX` commented out at lines 410–415); transfers small $3n \times 3n$ Gram blocks to host CPU for `lapackf77_zheev` (`condestG`) and `lapackf77_zhegvd` (lines 379, 432). |
| **Locking & Stopping** | Out-of-order GPU soft locking (`magma_zcompact`, line 264) **plus early loop exit as soon as the single first residual satisfies `residualNorms(0, iter) < r0`** (lines 483–494). |
| **Failure Recovery & Restarts** | Adopts `lobpcg.m` Rev. 4.13's `condestG` moving-average steepest-descent restart (`(condestG/condestGmean > 2 && condestG > 2) || condestG > 8`, lines 387–391); no sticky explicit-Gram switch. |
| **Constraints $Y$ & Final Exact RR** | **None** (no linear constraints $Y$); **Yes — performs final exact Rayleigh--Ritz postprocessing** (`magma_z_bspmv_tuned` + `magma_zheevd_gpu` at lines 536–572), making it the only audited GPU library with final exact RR! |
| **Parallelism & API** | CUDA/HIP GPU multivectors (`magmablas`, `magma_z_spmv` CSR/SELL-P) with host LAPACK small-Gram solves. |

## Verified Findings & Notable Limitations

- **Critical verified `PRECISION_s` (`slobpcg`) bug** (lines 296–300 and 328–332): inside `#if defined(PRECISION_s)`, `SWAP(blockX, dwork)` swaps `blockX` with scratch buffer `dwork` before re-orthogonalizing `blockR`/`blockP` and **never swaps it back**, silently corrupting `blockX`!
- **Verified `condestGmean` indexing bug** (lines 346–351): averages `condestGhistory[0 .. iterationNumber-iter]` starting at index `0` (uninitialized/zero; initialization wrote `condestGhistory[1] = 7.82` at line 233) instead of starting at index `iter`.
- **Premature multi-eigenvalue termination** (lines 483–494): breaks out of the loop whenever the *first* eigenpair's residual drops below `r0`, even if columns `1..n-1` have not converged (`cBlockSize > 0`).
- Unconditionally prints eigenvalues/residuals to `stdout` and writes a hardcoded file `"residualNorms"` in the working directory (lines 576–599).

## Comparative Assessment

Notable for pioneering blocked GPU SpMM (`SELL-P`) in LOBPCG and for being the **only** audited competing library besides SciPy/`lobpcg.m` that implements final exact Rayleigh--Ritz postprocessing and `condestG` drop-$P$ restarts. However, it omits $B \neq I$, constraints $Y$, and explicit-Gram switching, and suffers from verified source bugs in `PRECISION_s`, `condestGmean`, and multi-vector stopping.

## Adoption Recommendations for `uLOBPCG`

Adopt MAGMA-Sparse's **blocked GPU SpMM (`SELL-P`/CSR)** and **final exact GPU Rayleigh--Ritz (`heevd_gpu`)** pattern in GPU `uLOBPCG`, while fixing `PRECISION_s`, enforcing all-column convergence checks, adding sticky scale-aware explicit Gram switching and $B \succ 0$, and eliminating hardcoded stdout/file I/O.

## References & PDFs

- Upstream source: [`sparse/src/zlobpcg.cpp`](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp) and [`sparse/blas/zlobpcg_residuals.cu`](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/blas/zlobpcg_residuals.cu).
- H. Anzt, S. Tomov, & J. Dongarra (2015), *Proc. HPC '15*, DBLP [`conf/springsim/AnztTD15`](https://dblp.org/rec/conf/springsim/AnztTD15).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
