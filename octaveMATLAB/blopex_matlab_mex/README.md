# BLOPEX MATLAB MEX Interface (`blopex_matlab`)

> Historical MATLAB MEX gateway wrapping the 2007 BLOPEX C library (`lobpcg_solve_double` and `lobpcg_solve_complex`) via abstract MATLAB multivector callbacks.

*(Part of [`octaveMATLAB/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`lobpcg/blopex`](https://github.com/lobpcg/blopex/tree/83b9896d/blopex_matlab) (`blopex_matlab/driver/blopex_matlab_gateway.c`, `blopex_matlab.m`) |
| **Audited Revision / Reference** | Audited at commit [`83b9896d`](https://github.com/lobpcg/blopex/commit/83b9896d) (2026-12-21, `blopex_matlab_gateway.c` lines 1–237; `blopex_matlab.m` lines 1–287) |
| **Key Authors / Maintainers** | Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), Merico E. Argentati, Ilya Lashuk, Evgueni E. Ovtchinnikov ([`@evgueni-ovtchinnikov`](https://github.com/evgueni-ovtchinnikov)) |
| **License** | MIT / Apache-2.0 (`blopex_matlab_gateway.c` header) |
| **Primary Publication(s)** | A. V. Knyazev, M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov, *Block Locally Optimal Preconditioned Eigenvalue Xolvers (BLOPEX) in hypre and PETSc*, *SIAM J. Sci. Comput.* 29(5):2224–2239 (2007), DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) |

## Directory Structure

```text
blopex_matlab_mex/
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
| **Pencil & Precision** | Standard and generalized ($B \succ 0$); real and complex IEEE `double` (FP64) only (`BLOPEX_MATLAB_COMPLEX` detected from `mxIsComplex(prhs[1])`, lines 54–57). |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ vector apps each), routed back into MATLAB via `MatMultiVec` MEX callbacks (`mexCallMATLAB`). |
| **Basis & Orthogonalization** | Delegates directly to 2007 `blopex_abstract/krylov/lobpcg.c`: single-pass $B$-CholeskyQR (`dpotrf_redirect`/`zpotrf_redirect`), **no** $W_{\mathcal{I}} \perp_B X$ projection. |
| **Gram Assembly & Rayleigh--Ritz** | 2007 BLOPEX implicit diagonal Gram blocks (`Lambda`, `I`) solved via LAPACK `dsygv_redirect` / `zhegv_redirect` (lines 103–110). |
| **Locking & Stopping** | 2007 BLOPEX out-of-order soft locking; hardcodes `lobpcg_tol.relative = 1e-50` while forwarding user `absolute` tolerance (lines 63–64). |
| **Failure Recovery & Restarts** | Inherits BLOPEX C's unstabilized `sizeP = 0` indexing flaw (no `condestG` monitor, no sticky explicit-Gram switch). |
| **Constraints $Y$ & Final Exact RR** | Invariant linear constraints $Y$ only (wrapped via `MatlabMultiVectorCreate(prhs[4])`, lines 113–117); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Compiled C MEX gateway exposing a `lobpcg.m`-like signature (`blopex_matlab.m`), bridging `mxArray` matrices to BLOPEX's `mv_InterfaceInterpreter`. |

## Verified Findings & Notable Limitations

- Because `blopex_matlab_gateway.c` calls the 2007 C core directly, it inherits every finite-precision vulnerability of `blopex_abstract/krylov/lobpcg.c` (no $W \perp_B X$, no explicit Gram switch, `sizeP = 0` indexing bug, no `single` precision).
- Complex-mode detection at line 54 inspects only `prhs[1]` (`operatorA`), so real `operatorA` with complex initial `X` or `operatorB` is not auto-detected as complex.
- Callback overhead through `mexCallMATLAB` plus unmaintained build scripts make it strictly inferior to native MATLAB/Octave `lobpcg.m` Rev. 4.19.

## Comparative Assessment

Historically significant as a proof-of-concept showing BLOPEX's abstract multivector interface working from MATLAB, but superseded in every numerical and usability dimension by native `lobpcg.m` Rev. 4.19.

## Adoption Recommendations for `uLOBPCG`

Do **not** adopt the legacy MEX callback wrapper for MATLAB/Octave workloads (native `lobpcg.m` already calls BLAS/LAPACK directly without callback overhead). Retain the clean separation between abstract multivector interfaces and C core only when modernizing `uLOBPCG`'s C core (see [`../../c/blopex_c/`](../../c/blopex_c/README.md)) for languages lacking native BLAS-3 performance.

## References & PDFs

- Upstream source: [`blopex_matlab_gateway.c`](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c) and [`blopex_matlab.m`](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab.m).
- BLOPEX 2007 paper PDF: [`../../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf`](../../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
