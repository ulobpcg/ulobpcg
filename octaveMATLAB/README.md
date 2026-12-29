# MATLAB & GNU Octave LOBPCG (`octaveMATLAB/`)

Reference MATLAB and GNU Octave implementations, tests, benchmarks, documentation, and manuscripts for **LOBPCG**.

## Directory Structure

```text
octaveMATLAB/
├── README.md                 # This overview, comparison matrix, and adoption roadmap
├── src/                      # Unified uLOBPCG MATLAB/Octave sources (BLOPEX lobpcg.m is developed in blopex_lobpcg_m/src/)
├── tests/                    # Unified uLOBPCG unit & input-format tests
├── benchmarks/               # Unified uLOBPCG benchmark suites
├── docs/                     # Language-level design notes and SciPy synchronization tracker
├── papers/                   # MATLAB/Octave-anchored TeX sources
├── pdfs/                     # Language-level open-access PDFs & git-ignored local_pdfs/
├── blopex_lobpcg_m/          # BLOPEX lobpcg.m (Rev. 4.19+, canonical production reference, developed here since 2026-12-23)
├── blopex_matlab_mex/        # Historical blopex_matlab MEX wrapper around 2007 BLOPEX C
└── zhou_neymeyr_2026/        # Zhou & Neymeyr (2026) single-vector LOPCGa / TPCGa
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Surveyed & Audited Implementations

| Implementation | Audited Revision / Reference | Authors / Maintainers | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**BLOPEX `lobpcg.m` Rev. 4.19+**](blopex_lobpcg_m/README.md) | Developed here since 2026-12-23 ([`src/lobpcg.m`](blopex_lobpcg_m/src/lobpcg.m), SHA-256 `3ed9e86e`); historical [audit](blopex_lobpcg_m/docs/audit_rev_4_19_f1c6afd.md) of `lobpcg/blopex` `f1c6afd`/`5edda1d` (`060014fb`) | Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) | 1 $A$, 1 $B$ ($\le m$ each) | $W \perp_B X$ + 1-pass $B$-CholeskyQR + SVQB rank-reduction fallback ($R, P$) | Sticky scaling-invariant explicit Gram; explicit Cholesky RR; skew-Hermiticity drift guard; verbose non-Hermitian Gram warnings; small-$n$ dense fallback ($n - s < 5k$); FP32/FP64/mixed, real/complex, `codistributed` | **Non-invariant $Y$** / **Yes** |
| [**`blopex_matlab` MEX**](blopex_matlab_mex/README.md) | `lobpcg/blopex` [`83b9896d`](https://github.com/lobpcg/blopex/commit/83b9896d) (2026-12-21, `blopex_matlab_gateway.c`) | `@lobpcg`, M. E. Argentati, I. Lashuk, `@evgueni-ovtchinnikov` | 1 $A$, 1 $B$ ($\le m$ each, MEX callback) | 2007 BLOPEX C 1-pass $B$-CholeskyQR; no $W \perp_B X$ | Implicit diag.; `dsygv`/`zhegv`; `sizeP = 0` flaw; real/complex FP64 | Invariant $Y$ / No |
| [**Zhou & Neymeyr (2026)**](zhou_neymeyr_2026/README.md) | *NLAA* 33(2):e70078 (`arXiv:2601.04429v1`, [PDF](zhou_neymeyr_2026/pdfs/zhou2026_cluster_lobpcg_arxiv_2601.04429.pdf)) | Ming Zhou & Klaus Neymeyr (Univ. Rostock) | 1 $A$, 1 $M$ ($m = 1$) | Norm-free $M$-ortho ($\gamma = 10^{26}$) or shifted Jacobi | 2-D–4-D weighted RR; temporal aug. (`LOPCGa` / `TPCGa`); real FP64 | None / No |

See each implementation's `README.md` for its strictly LOBPCG-only algorithmic setup (pinned `#L...` links or exact paper formulas) and two-part split recommendations (specific-code architectural improvements vs. missing functionality, and `uLOBPCG` Python and Octave/MATLAB prototype guidance). For `blopex_lobpcg_m/`, developed in this repository, these are in its [audit](blopex_lobpcg_m/docs/audit_rev_4_19_f1c6afd.md).

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Canonical reference (`blopex_lobpcg_m/`)**: `lobpcg.m` Rev. 4.19+ is the only audited codebase combining 1-block-call cost, all seven post-2007 stabilization mechanisms, skew-Hermiticity $P$-drift guards, on-demand SVQB rank-reduction fallback for $R$ and $P$, verified 1,000-iteration uniform `single` stability, final exact Rayleigh--Ritz with truthful `failureFlag`, and general non-$`(A,B)`$-invariant linear constraints $Y$.
2. **Supersede `blopex_matlab_mex/`**: Retain only for historical provenance; native `lobpcg.m` avoids MEX callback overhead and fixes every 2007 BLOPEX C vulnerability.
3. **Adopt selective upgrades**: Layer in optional guard vectors, condition-triggered $P$-preserving operator refreshes, `largest` selection, and an optional `TPCGa`-style minimum-residual temporal augmentation slot for small-block ($m = 1$) clustered spectra.
