# BLOPEX Reference C (`blopex_abstract/krylov/lobpcg.c`)

> Foundational 2007 abstract-multivector C implementation of LOBPCG published in *SIAM J. Sci. Comput.* (2007), integrated into `hypre` and wrapped in `PETSc`/`SLEPc` (`EPSBLOPEX`); serves as the baseline against which post-2007 stability improvements are measured.

*(Part of [`c/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`lobpcg/blopex`](https://github.com/lobpcg/blopex/blob/master/blopex_abstract/krylov/lobpcg.c) |
| **Audited Revision / Reference** | 2007 baseline (`blopex_abstract/krylov/lobpcg.c`, lines 717–754, 898–1201; repository HEAD [`83b9896d`](https://github.com/lobpcg/blopex/commit/83b9896d), 2026-12-21) |
| **Key Authors / Maintainers** | Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), Merico E. Argentati, Ilya Lashuk, Evgueni E. Ovtchinnikov ([`@evgueni-ovtchinnikov`](https://github.com/evgueni-ovtchinnikov)) |
| **License** | MIT / LGPL (see `lobpcg/blopex`) |
| **Primary Publication(s)** | A. V. Knyazev, M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov, *Block Locally Optimal Preconditioned Eigenvalue Xolvers (BLOPEX) in hypre and PETSc*, *SIAM J. Sci. Comput.* 29(5):2224–2239 (2007), DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) (`arXiv:0705.2626v1`) |

## Directory Structure

```text
blopex_c/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); real and complex IEEE `double` (FP64) only. |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector apps each) via recursive $AX/BX$ updates. |
| **Basis & Orthogonalization** | Single-pass $B$-CholeskyQR (`lobpcg_MultiVectorImplicitQR`); **omits** explicit $W_{\mathcal{I}} \perp_B X$ projection. |
| **Gram Assembly & Rayleigh--Ritz** | Always uses **implicit diagonal Gram blocks** (`Lambda`, `I`); solves generalized RR via LAPACK `dsygv`/`zhegv`. |
| **Locking & Stopping** | Out-of-order soft locking (`activeMask`); Euclidean residual norm against absolute and relative tolerances. |
| **Failure Recovery & Restarts** | No `explicitGramFlag`, no `condestG` monitor, no operator refresh; contains an **undocumented `sizeP = 0` indexing flaw** on Cholesky failure of $P$. |
| **Constraints $Y$ & Final Exact RR** | Invariant linear constraints $Y$ only ($W_{\mathcal{I}} \gets W_{\mathcal{I}} - Y(Y^* B Y)^{-1}(BY)^* W_{\mathcal{I}}$, lines 717–754, 997–1010); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Data-structure-agnostic `mv_InterfaceInterpreter` supporting serial, MPI (`hypre`, `PETSc`), and MEX (`blopex_matlab`) multivectors. |

## Verified Findings & Notable Limitations

- **Undocumented `sizeP = 0` indexing bug** (Section 2.1 of *Toward Efficient and Stable LOBPCG*): when Cholesky of $P_{\mathcal{I}}^* \widehat{BP}_{\mathcal{I}}$ fails, `lobpcg.c` sets `sizeP = 0` (lines 1062, 1080) and falls back to $[X, W_{\mathcal{I}}]$, `solveGEVP` overwrites `exitFlag = 0` (line 1170), and subsequent `if (*iterationNumber > 1)` branches (lines 1125, 1191–1201) read stale `gramPAX`/`coordPX` entries, silently corrupting $P$ and $X$.
- Omitting $W_{\mathcal{I}} \perp_B X$ and explicit diagonal Gram assembly exposes $\widehat{G}_B^{\mathrm{imp}}$ to indefiniteness (Proposition A.1), causing premature failure in `float32`, tight-tolerance FP64, or large-block solves.

## Comparative Assessment

Established the classic 1-matvec-per-iteration abstract-multivector paradigm still emulated across HPC libraries, but predates all seven post-2007 stabilization mechanisms of SciPy and `lobpcg.m` Rev. 4.19.

## Adoption Recommendations for `uLOBPCG`

Preserve BLOPEX's **data-structure-agnostic multivector interpreter interface**, immediately fix the `sizeP = 0` bug (`if (sizeP > 0)` instead of `if (*iterationNumber > 1)`), and modernize the C core with all seven post-2007 safeguards, `float`/`double`/complex precision generics, and unified non-invariant constraints $Y$.

## References & PDFs

- Knyazev, Argentati, Lashuk, & Ovtchinnikov (2007), DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624).
- Local open-access PDF (author-owned arXiv): [`pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf`](pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
