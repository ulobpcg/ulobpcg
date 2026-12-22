# `hypre` (`HYPRE_lobpcg` and `HYPRE_AME`)

*(Part of [`c/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`hypre-space/hypre`](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c) audited at commit [`3688ed64`](https://github.com/hypre-space/hypre/commit/3688ed64) (2026-12-03; `src/krylov/lobpcg.c` 1,503 lines, [`mup_lobpcg_functions.c`](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/mup_lobpcg_functions.c) 172 lines, [`src/parcsr_ls/ame.c`](https://github.com/hypre-space/hypre/blob/3688ed64/src/parcsr_ls/ame.c) 899 lines) |
| **Authors / Maintainers** | BLOPEX authors (`@lobpcg`, Argentati, Lashuk, `@evgueni-ovtchinnikov`); `hypre` maintainers Rob Falgout ([`@rfalgout`](https://github.com/rfalgout)), Daniel Osei-Kuffuor ([`@oseikuffuor1`](https://github.com/oseikuffuor1)) |
| **License** | Apache-2.0 OR MIT |
| **Primary Publication(s)** | R. D. Falgout & U. M. Yang (2002), *ICCS 2002*, LNCS 2331:632–641; A. V. Knyazev et al. (2007), DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $m$ eigenpairs of standard ($B = I$) and generalized ($B = B^T \succ 0$) real symmetric pencils in `HYPRE_Real` (`double`, `float`, or `long double`), with `HYPRE_MIXED_PRECISION` runtime precision dispatch via `HYPRE_LOBPCGSolve_pre` ([`mup_lobpcg_functions.c` L6–L168](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/mup_lobpcg_functions.c#L6-L168)).
- **Trial Subspace & Operator Cost/Iter**: Direct embedding of 2007 BLOPEX C (`lobpcg_solve`, [L207](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L207)): 3-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ with **1 block $A$-call and 1 block $B$-call** ($\le m$ vectors/iter) and optional BoomerAMG / AMS / inner-PCG preconditioning.
- **Preconditioning, Residual, Stopping & Locking**: Identical to 2007 BLOPEX C (out-of-order soft locking `activeMask`, absolute and relative Euclidean residual tolerances). In `HYPRE_AME` ([`ame.c` L809–L845](https://github.com/hypre-space/hypre/blob/3688ed64/src/parcsr_ls/ame.c#L809-L845)), calls `lobpcg_solve` with `con = NULL` and projects into the discrete divergence-free space $G^T M x = 0$ after every AMS solve (`hypre_AMEOperatorB`) using $\le 20$ inner PCG-AMG iterations on $G^T M G$ ([`ame.c` L32](https://github.com/hypre-space/hypre/blob/3688ed64/src/parcsr_ls/ame.c#L32), [L637–L648](https://github.com/hypre-space/hypre/blob/3688ed64/src/parcsr_ls/ame.c#L637-L648), [L733–L748](https://github.com/hypre-space/hypre/blob/3688ed64/src/parcsr_ls/ame.c#L733-L748)).
- **Orthogonalization & Basis Selection**: Single-pass $B$-CholeskyQR (`lobpcg_MultiVectorImplicitQR`, [L116](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L116), [L746](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L746), [L776](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L776)); **omits** explicit $W_{\mathcal{I}} \perp_B X$.
- **Gram Assembly & Rayleigh--Ritz**: Always uses **implicit diagonal Gram blocks** ($\operatorname{diag}(\lambda)$, $I$, [L819–L859](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L819-L859)) solved via `hypre_dsygv` (`lobpcg_solveGEVP`, [L26](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L26), [L864](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L864)).
- **Stabilization, Restarts & Failure Recovery**: **Still contains the 2007 `sizeP = 0` indexing bug**: sets `sizeP = 0` on $P$-Cholesky failure ([L785](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L785)), yet `if (*iterationNumber > 1)` at [L834](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L834) and [L882](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L882) still reads stale `gramPAX`/`coordPX` entries! No `explicitGramFlag` (critical for `HYPRE_MIXED_PRECISION` single precision!), no `condestG`, no operator refresh.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant linear constraints $Y$ (`blockVectorY`, [L420–L455](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L420-L455), [L731](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L731)); **no** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix the `sizeP = 0` corruption bug**: Replace `if (*iterationNumber > 1)` with `if (sizeP > 0)` at [L834](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L834) and [L882](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c#L882).
- **Stabilize single/mixed-precision `HYPRE_lobpcg`**: Add explicit $W_{\mathcal{I}} \perp_B X$, sticky scale-aware explicit Gram switching (essential when `HYPRE_Real = float` under `HYPRE_MIXED_PRECISION`), explicit Cholesky RR with drop-$P$ recovery, precision-scaled capped `condestG`, and final exact Rayleigh--Ritz.
- **Check `HYPRE_AME` approximate projection drift**: Monitor $\|G^T M x\|_2$ across iterations when `pcg_maxit = 20` is tight and trigger re-projection when nullspace leakage grows.

### Missing Functionality
- Complex Hermitian support inside `hypre/src/krylov/lobpcg.c`.
- Unified non-$(A,B)$-invariant linear constraints $Y$.
- `largest` eigenvalue selection, `bestblockVectorX` tracking, and rank-revealing orthogonalization fallback.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: In constrained curl-curl / saddle-point benchmarks, replicate `HYPRE_AME`'s implicit divergence-free subspace-projector test case alongside explicit $Y$-constraint deflation to compare exact vs. approximate nullspace projection.
- **Do not adopt**: Enabling `float32` / mixed-precision dispatch on top of an unstabilized 2007 implicit-Gram LOBPCG loop without $W_{\mathcal{I}} \perp_B X$ and sticky explicit Gram switching.

## References & PDFs

- Upstream source: [`src/krylov/lobpcg.c`](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c), [`mup_lobpcg_functions.c`](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/mup_lobpcg_functions.c), [`src/parcsr_ls/ame.c`](https://github.com/hypre-space/hypre/blob/3688ed64/src/parcsr_ls/ame.c).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
