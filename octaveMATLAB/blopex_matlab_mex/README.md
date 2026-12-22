# BLOPEX MATLAB MEX Interface (`blopex_matlab`)

*(Part of [`octaveMATLAB/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`lobpcg/blopex`](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c) audited at commit [`83b9896d`](https://github.com/lobpcg/blopex/commit/83b9896d) (2026-12-21; `blopex_matlab_gateway.c` 237 lines, [`blopex_matlab.m`](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab.m) 287 lines) |
| **Authors / Maintainers** | Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), Merico E. Argentati, Ilya Lashuk, Evgueni E. Ovtchinnikov ([`@evgueni-ovtchinnikov`](https://github.com/evgueni-ovtchinnikov)) |
| **License** | MIT / Apache-2.0 |
| **Primary Publication(s)** | A. V. Knyazev, M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov (2007), *SIAM J. Sci. Comput.* 29(5):2224–2239, DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $m$ eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) Hermitian pencils in real or complex IEEE `double` (FP64) only; dispatches between `lobpcg_solve_complex` and `lobpcg_solve_double` solely via `mxIsComplex(prhs[1])` ([L56–L60](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c#L56-L60), [L121–L174](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c#L121-L174)).
- **Trial Subspace & Operator Cost/Iter**: Delegates the entire LOBPCG loop to 2007 BLOPEX C (`blopex_abstract/krylov/lobpcg.c`; see [`../../c/blopex_c/README.md`](../../c/blopex_c/README.md)): 3-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ with **1 block $A$-call and 1 block $B$-call** ($\le m$ vectors) executed via MATLAB MEX callbacks (`mexCallMATLAB`, [`blopex_matlab.m` L281](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab.m#L281)).
- **Preconditioning, Residual, Stopping & Locking**: Uses 2007 BLOPEX out-of-order soft locking and Euclidean residual norm stopping, hardcoding `lobpcg_tol.relative = 1e-50` while forwarding user `absolute` tolerance ([L65–L66](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c#L65-L66)).
- **Orthogonalization & Basis Selection**: Single-pass $B$-CholeskyQR (`dpotrf_redirect`/`zpotrf_redirect`, [L104–L111](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c#L104-L111)); **no** explicit $W_{\mathcal{I}} \perp_B X$ projection.
- **Gram Assembly & Rayleigh--Ritz**: Always uses 2007 BLOPEX implicit diagonal blocks (`Lambda`, `I`) solved via redirected LAPACK `dsygv_redirect` / `zhegv_redirect` ([L104–L111](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c#L104-L111)).
- **Stabilization, Restarts & Failure Recovery**: Inherits 2007 BLOPEX C's lack of `explicitGramFlag` and `condestG`, and its `sizeP = 0` indexing flaw on $P$-Cholesky failure.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant linear constraints $Y$ only (`MatlabMultiVectorCreate(prhs[4])`, [L116](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c#L116)); **no** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- Fix complex-mode detection ([L56–L60](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c#L56-L60)) to inspect `X`, `A`, `B`, `T`, and `Y` rather than only `prhs[1]` (`operatorA`).
- Upgrade the linked C core (`blopex_abstract/krylov/lobpcg.c`) to fix the `sizeP = 0` indexing bug and add $W_{\mathcal{I}} \perp_B X$, sticky scale-aware explicit Gram switching, precision-scaled `condestG` drop-$P$ restarts, and final exact Rayleigh--Ritz.

### Missing Functionality
- `single` (FP32) and mixed-precision execution.
- Unified non-$(A,B)$-invariant linear constraints $Y$.
- `largest` eigenvalue selection and relative-tolerance configuration (`lobpcg_tol.relative` is hardcoded to `1e-50`).

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Nothing from the MEX gateway layer; both Octave/MATLAB (`lobpcg.m`) and Python (`NumPy`/`SciPy`) invoke native BLAS-3/LAPACK directly without `mexCallMATLAB` callback overhead.
- **Do not adopt**: C-to-MATLAB callback wrappers for native MATLAB/Octave execution.

## References & PDFs

- Upstream source: [`blopex_matlab_gateway.c`](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab_gateway.c) and [`blopex_matlab.m`](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_matlab/driver/blopex_matlab.m).
- BLOPEX 2007 PDF: [`../../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf`](../../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
