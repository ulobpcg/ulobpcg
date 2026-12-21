# ABINIT (`m_lobpcg2.F90` / `m_xg_ortho_RR.F90`)

> Production plane-wave/PAW Kohn--Sham DFT Fortran 2003/2008 LOBPCG solver featuring three-level MPI parallelization (`paral_kgb` via `xgTransposer`), OpenMP/GPU offload, sequential block-windowed deflation with global final subspace Rayleigh--Ritz, and automatic `XWP -> XW` drop-$P$ restarts.

*(Part of [`fortran/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`abinit/abinit`](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90) (`src/48_diago/m_lobpcg2.F90`, `src/45_xgTools/m_xg_ortho_RR.F90`; legacy `src/79_seqpar_mpi/m_lobpcg.F90`) |
| **Audited Revision / Reference** | Audited at commit [`edbeb660`](https://github.com/abinit/abinit/commit/edbeb660) (2026-08-07, `m_lobpcg2.F90` lines 1–918; `m_xg_ortho_RR.F90` lines 1–350) |
| **Key Authors / Maintainers** | Jordan Bieder & Lucas Baguet ([`@lbaguet`](https://github.com/lbaguet)) (`m_lobpcg2`); Marc Torrent ([`@mtorrent`](https://github.com/mtorrent)), Marc Sarraute ([`@marcsrt`](https://github.com/marcsrt)); 2008 3-level parallelization paper: François Bottin, Stéphane Leroux, Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), Gilles Zérah; Xavier Gonze |
| **License** | GPL-3.0 |
| **Primary Publication(s)** | F. Bottin, S. Leroux, A. Knyazev, & G. Zérah, *Large Scale Ab Initio Calculations Based on Three Levels of Parallelization*, *Comput. Mater. Sci.* 42(2):329–336 (2008), DOI [`10.1016/j.commatsci.2007.07.019`](https://doi.org/10.1016/j.commatsci.2007.07.019) (`arXiv:0707.3405`) |

## Directory Structure

```text
abinit/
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
| **Pencil & Precision** | Standard ($B = I$, norm-conserving) and generalized ($B = S \succ 0$, PAW overlap); real (`SPACE_CR` $\Gamma$-point with `zero_im_g0`) and complex (`SPACE_C`) `double precision` (FP64). |
| **Operator Cost / Iter** | **1 block $(A,B)$-call** (`getAX_BX` of width `blockdim`, line 573) per inner `iline` iteration, plus an optional full-block `getAX_BX(AllX0)` recomputation only if an error occurred (`ierr /= 0`, lines 730–769). |
| **Basis & Orthogonalization** | Sequential block deflation (`iblock = 1..nblock`) orthogonalizing current $X$ and $W$ $B$-orthogonally against all prior blocks (`lobpcg_orthoXwrtBlocks`, lines 466, 560), then **single-pass $B$-CholeskyQR** (`xg_Borthonormalize`: `gemm` + `potrf` + `trsm` on `X, BX, AX`, `m_xg_ortho_RR.F90` lines 115–140) on the combined `[X, W, P]` block. |
| **Gram Assembly & Rayleigh--Ritz** | Explicit Rayleigh--Ritz (`xg_RayleighRitz`) via LAPACK divide-and-conquer (`EIGENVD`/`EIGENEVD`) or ScaLAPACK (`EIGENSLK`) on MPI/GPU, followed by a **global Rayleigh--Ritz across all `neigenpairs`** (`AllX0`, lines 774–780) when `nblock > 1`. |
| **Locking & Stopping** | **Block-level stopping only** (no per-vector soft locking inside a block): stops block `iblock` when `maxResidu < tolerance` over non-buffer bands (`nbdbuf`) or occupation-weighted residuals (`nbdbuf == -101`, lines 526–555). |
| **Failure Recovery & Restarts** | Automatic **drop-$P$ fallback** (`XWP -> XW`, zeroing `P, AP, BP` and incrementing `nrestart`, lines 583, 609–629) whenever `iline == 1`, `minResidu < 1e-27`, or `xg_Borthonormalize(XWP)` fails (`ierr /= 0`). |
| **Constraints $Y$ & Final Exact RR** | Sequential block-to-block invariant deflation (`AllBX0`); **Global subspace RR** across `AllX0` using cached `AllAX0`/`AllBX0` (not fresh `getAX_BX` unless `ierr /= 0`). |
| **Parallelism & API** | Three-level MPI (`paral_kgb` with `xgTransposer` all-to-all between `STATE_LINALG` and `STATE_COLSROWS`), OpenMP, and OpenMP-target GPU offload (`ABI_GPU_OPENMP`, NVTX profiling ranges); diagonal kinetic-energy preconditioner (`xgBlock_apply_diag`). |

## Verified Findings & Notable Limitations

- Direct audit of `m_lobpcg2.F90` and `m_xg_ortho_RR.F90` reveals a highly engineered exascale DFT LOBPCG combining 1-block-call efficiency, block-windowed deflation, ScaLAPACK distributed Rayleigh--Ritz, GPU offload, and clean `XWP -> XW` Cholesky-failure recovery.
- Hardcoded `minResidu < 1e-27` FP64 threshold (line 583) prevents tiny-$P$ divergence, and `xg_Borthonormalize` is strictly single-pass CholeskyQR (no shifted CholeskyQR2 or MGS fallback if `XW` itself fails).
- Omits per-vector soft locking within a block, FP32/mixed precision, general non-invariant constraints $Y$, and unconditional fresh-operator final exact RR.

## Comparative Assessment

Among all audited Fortran/HPC codes, ABINIT's `m_lobpcg2` stands out for three-level MPI+GPU communication hiding (`xgTransposer`), ScaLAPACK distributed Rayleigh--Ritz, block-windowed deflation, and automatic `XWP -> XW` fallback at 1 block call/iter. Relative to `lobpcg.m` Rev. 4.19 and `diaglib`, it lacks per-vector soft locking, shifted CholeskyQR2/MGS fallback, FP32 support, and general constraints $Y$.

## Adoption Recommendations for `uLOBPCG`

Adopt ABINIT's **3-level MPI `STATE_LINALG`/`STATE_COLSROWS` transposition abstraction**, **distributed ScaLAPACK/ELPA Rayleigh--Ritz dispatch** for huge block sizes, and **automatic `XWP -> XW` drop-$P$ fallback** inside distributed HPC `uLOBPCG`, while replacing single-pass `xg_Borthonormalize` failure exits with shifted CholeskyQR2 + MGS fallback and precision-scaled thresholds.

## References & PDFs

- Upstream source: [`src/48_diago/m_lobpcg2.F90`](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90) and [`src/45_xgTools/m_xg_ortho_RR.F90`](https://github.com/abinit/abinit/blob/edbeb660/src/45_xgTools/m_xg_ortho_RR.F90).
- Local open-access PDF (author-owned arXiv): [`pdfs/bottin2008_abinit_lobpcg_arxiv_0707.3405.pdf`](pdfs/bottin2008_abinit_lobpcg_arxiv_0707.3405.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
