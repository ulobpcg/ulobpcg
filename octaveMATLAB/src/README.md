# MATLAB & GNU Octave Sources (`octaveMATLAB/src/`)

Reference MATLAB and GNU Octave LOBPCG solver sources and examples. The BLOPEX files listed below are in [`../blopex_lobpcg_m/src/`](../blopex_lobpcg_m/src/README.md); this folder is for the unified `uLOBPCG` sources.

## Target & Tracked Sources

- **[`lobpcg.m`](../blopex_lobpcg_m/src/lobpcg.m) (Rev. 4.19+, BLOPEX)**: Canonical reference implementation, developed in [`../blopex_lobpcg_m/`](../blopex_lobpcg_m/README.md) since 2026-12-23 and before that in `lobpcg/blopex` (current SHA-256 `3ed9e86e2d956c0a`; historical Rev. 4.19 audit snapshot `060014fb91d250db` in [`audit_rev_4_19_f1c6afd.md`](../blopex_lobpcg_m/docs/audit_rev_4_19_f1c6afd.md)), featuring:
  - All seven post-2007 stabilization safeguards (including explicit Cholesky `rayleigh_ritz`, sticky scaling-invariant `explicitGramFlag`, capped precision-scaled `condestG`, consistent $\widehat{AX}^* W_{\mathcal{I}}$ Gram assembly, and final exact Rayleigh--Ritz), plus skew-Hermiticity $P$-drift guards, on-demand SVQB rank-reduction fallback for $R$ and $P$, automatic small-$n$ dense eigensolver fallback ($n - s < 5k$, including constraints), and optional non-Hermitian Gram warnings (`verbosityLevel > 0`).
  - Unified primal–dual **non-$`(A,B)`$-invariant linear constraints** $Y^* B x = 0$ with CholeskyQR2 bases, Schur-complement projected preconditioning $P_T T P_T^\ast$, and zero-matvec constraint-drift stabilization.
  - Native `single`/`double` real/complex, sparse/dense/function-handle, mixed-precision, and MATLAB `codistributed` support.
- **[`lobpcg_Rev_4_13.m`](../blopex_lobpcg_m/src/lobpcg_Rev_4_13.m)**: Archived historical reference revision (dated 2011-10-16, commit `6563c5c`) for regression comparison.
- **[`lobpcg_examples.m`](../blopex_lobpcg_m/src/lobpcg_examples.m)**: Runnable usage walkthrough covering unpreconditioned, MIC(0)-preconditioned, sequential constrained, generalized, selective/nonlinear preconditioner, single-precision, clustered, and `codistributed` examples.
- **`blopex_matlab/` (historical)**: Legacy MEX gateway to 2007 C BLOPEX (`lobpcg.c`).
