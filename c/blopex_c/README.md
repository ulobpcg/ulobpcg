# BLOPEX Reference C (`blopex_abstract/krylov/lobpcg.c`)

*(Part of [`c/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`lobpcg/blopex`](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c) audited at commit [`83b9896d`](https://github.com/lobpcg/blopex/commit/83b9896d) (2026-12-21, 1,388 lines; reflects 2007 BLOPEX baseline) |
| **Authors / Maintainers** | Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), Merico E. Argentati, Ilya Lashuk, Evgueni E. Ovtchinnikov ([`@evgueni-ovtchinnikov`](https://github.com/evgueni-ovtchinnikov)) |
| **License** | MIT / LGPL |
| **Primary Publication(s)** | A. V. Knyazev, M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov (2007), *SIAM J. Sci. Comput.* 29(5):2224–2239, DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) (`arXiv:0705.2626v1`) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $m$ eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) Hermitian pencils in real or complex IEEE `double` (FP64) via `lobpcg_solve_double` / `lobpcg_solve_complex` dispatching to generic `lobpcg_solve` ([L335–L505](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L335-L505)).
- **Trial Subspace & Operator Cost/Iter**: Three-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ with recursive $X, \widehat{AX}, \widehat{BX}$ updates ([L1185–L1245](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1185-L1245)). Costs **1 block $A$-call** ([L1042](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1042)) and **1 block $B$-call** ([L1022](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1022)) of width $|\mathcal{I}| \le m$ per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Recursive residual $R = \widehat{AX} - \widehat{BX}\operatorname{diag}(\lambda)$ ([L1274–L1290](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1274-L1290)); out-of-order soft locking (`activeMask`, [L269–L295](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L269-L295), [L968–L986](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L968-L986)); applies preconditioner `operatorT` to active residuals ([L991](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L991)).
- **Orthogonalization & Basis Selection**: Single-pass $B$-CholeskyQR (`lobpcg_MultiVectorImplicitQR`, [L194–L260](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L194-L260)) separately on $W_{\mathcal{I}}$ ([L1027](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1027)) and $P_{\mathcal{I}}$ ([L1054](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1054)). **Omits** explicit $W_{\mathcal{I}} \perp_B X$ projection.
- **Gram Assembly & Rayleigh--Ritz**: Always fills **implicit diagonal blocks** ($\operatorname{diag}(\lambda)$ in `gramXAX`; $I$ in `gramXBX`, `gramRBR`, `gramPBP`, [L1101–L1158](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1101-L1158)), assembling `gramRAX = R'*AX`, `gramPAX = P'*AX`, `gramPAR = P'*AR`, `gramRBX = R'*BX`, `gramPBX = P'*BX`, `gramPBR = P'*BR` ([L1106–L1155](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1106-L1155)). Solves generalized RR via LAPACK `dsygv`/`zhegv` (`lobpcg_solveGEVP` / `zlobpcg_solveGEVP`, [L64–L190](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L64-L190), [L1168](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1168)).
- **Stabilization, Restarts & Failure Recovery**: No `explicitGramFlag`, no `condestG` monitor, no operator refresh. **Critical `sizeP = 0` indexing bug**: when $P$-Cholesky fails, sets `sizeP = 0` ([L1062](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1062)) and shrinks `sizeA = lastR` ([L1084](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1084)), yet subsequent `if (*iterationNumber > 1)` guards ([L1122](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1122), [L1189](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1189)) still select and multiply `gramPAX`/`coordPX` out of stale buffer entries, silently corrupting $P$ and $X$!
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant linear constraints $Y$ only ($V \gets V - Y(Y^*BY)^{-1}(BY)^* V$ applied to $X^{(0)}$ and $W_{\mathcal{I}}$, [L712–L754](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L712-L754), [L1005–L1012](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1005-L1012)); **no** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix the `sizeP = 0` corruption bug immediately**: Change `if (*iterationNumber > 1)` at [L1122](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1122) and [L1189](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c#L1189) to `if (sizeP > 0)`.
- **Port all seven post-2007 stabilization mechanisms** from `lobpcg.m` Rev. 4.19: explicit $W_{\mathcal{I}} \perp_B X$, sticky eigenvalue-scale-aware explicit-Gram switching, explicit Cholesky Rayleigh--Ritz with drop-$P$ recovery, precision-scaled capped `condestG` moving-average restarts, graceful exit, and final exact Rayleigh--Ritz with fresh $AX, BX$.
- **Add on-demand rank-revealing fallback** when `lobpcg_MultiVectorImplicitQR` fails on $W_{\mathcal{I}}$.

### Missing Functionality
- Single-precision (`float` / `float complex`) and mixed-precision execution.
- Unified non-$(A,B)$-invariant linear constraints $Y$.
- `largest` eigenvalue selection, `bestblockVectorX` tracking, and windowed block-size decoupling.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Retain only the 2007 BLOPEX **1-block-call recursive loop** and **consistent `R'*AX`, `P'*AX`, `P'*AR` off-diagonal Gram convention** (which `lobpcg.m` Rev. 4.19 preserved while SciPy diverged on `X'*AR`).
- **Do not adopt**: Omitting $W_{\mathcal{I}} \perp_B X$, permanent implicit diagonal Gram blocks, `if (iterationNumber > 1)` instead of `if (sizeP > 0)`, or omitting final exact Rayleigh--Ritz.

## References & PDFs

- Upstream source: [`blopex_abstract/krylov/lobpcg.c` (`83b9896d`)](https://github.com/lobpcg/blopex/blob/83b9896d/blopex_abstract/krylov/lobpcg.c).
- Local open-access PDF: [`pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf`](pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
