# Knyazev (2026) — Unified Non-$`(A,B)`$-Invariant Linear Constraints in LOBPCG

*(Part of [`agnostic/algorithms/`](README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Companion manuscript *Non-Invariant Linear Constraints in LOBPCG* (Alg. 3.1) & reference MATLAB/Octave implementation in [`lobpcg/blopex`](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m) audited at commit [`f1c6afd`](https://github.com/lobpcg/blopex/commit/f1c6afda5e135c710ee9d32835d180ce24477e4d) (2026-12-16) |
| **Authors / Maintainers** | Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) |
| **License** | MIT / Apache-2.0 |
| **Primary Publication(s)** | A. V. Knyazev (2026), *Non-Invariant Linear Constraints in LOBPCG* (companion SIAM SISC manuscript); briefly cross-referenced in *Toward Efficient and Stable LOBPCG* ([`../../docs/paper/main.pdf`](../../docs/paper/main.pdf)) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $m$ eigenpairs of constrained Hermitian pencils $P_C A P_C^* x = \lambda P_C B P_C^* x$ subject to general (not necessarily $(A,B)$-invariant) linear constraints $Y^* B x = 0$ ($B = B^* \succ 0$, real/complex `double` and `single`).
- **Constraint Basis Setup (Zero-Matvec Representation)**:
  - Forms well-conditioned constraint basis $Y$ with Cholesky factor $R_{YB}^* R_{YB} = Y^* B Y$ and an orthonormal basis $Q_C = \mathrm{orth}(BY)$ via two-pass CholeskyQR2 (`blockVectorQC`, `coordBY`, `cholYB`, [`lobpcg.m` L456–L525](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L456-L525)).
  - Precomputes $A Y$ once (`blockVectorAY`, [L689–L707](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L689-L707)) so all subsequent constraint-drift projections update cached $AX, AP, BX, BP$ at **zero extra $A$- or $B$-matvecs**!
  - Precomputes $T Q_C$ and Schur complement $G_{YT} = Q_C^* T Q_C$ when $T$ is present ([L535–L545](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L535-L545)).
- **Dual Projected Residual**: Projects $R = \widehat{AX} - \widehat{BX}\Lambda$ onto the dual feasible space via $P_C = I - Q_C Q_C^\ast$ (two-pass DGKS, [L802–L825](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L802-L825)) so $\lVert P_C R \rVert_2 = 0$ characterizes constrained eigenpairs even when $A(\mathrm{span}(Y)) \not\subseteq \mathrm{span}(BY)$.
- **Symmetric Schur-Complement Preconditioner**: Replaces conventional one-sided projection (which breaks HPD symmetry and stalls on non-invariant $Y$) with the symmetric Schur-complement constrained preconditioner $P_T T P_T^\ast$ ([L848–L865](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L848-L865)):
  ```math
  W_{\mathcal{I}} \gets \bigl(I - (T Q_C) G_{YT}^{-1} Q_C^*\bigr)\, T\, \bigl(I - Q_C G_{YT}^{-1} (T Q_C)^*\bigr)\, R_{\mathcal{I}},
  ```
  falling back cleanly to $P_C T R_{\mathcal{I}}$ if $G_{YT}$ is non-PD.
- **Zero-Matvec Drift Control & Final Postprocessing**: Applies two-pass feasible projection $V \gets V - Y (Y^* B Y)^{-1} (BY)^* V$ (updating cached $BV, AV$ linearly via `coordBY` and `blockVectorAY` with zero operator calls) to $W_{\mathcal{I}}$ ([L922–L952](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L922-L952)), $P_{\mathcal{I}}$ ([L1064–L1108](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L1064-L1108)), and $X$ ([L1290–L1324](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L1290-L1324)), and re-projects $X$ and final residuals before/after final exact Rayleigh--Ritz ([L1341–L1355](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L1341-L1355), [L1429–L1437](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L1429-L1437)).

## Recommendations for This Specific Algorithm

### Architectural and Numerical Improvements
- **Use pivoted QR or rank-revealing SVD fallback for $Q_C = \mathrm{orth}(BY)$ and $G_{YT}$** when user-supplied constraints $Y$ are numerically rank-deficient (dropping linearly dependent constraint columns gracefully instead of failing Cholesky).
- **Cache the factorized `Constraint` state** (`Y, Q_C, cholYB, coordBY, AY, TQC, G_YT`) in an optional reusable struct/object for repeated solves sharing $Y$.

### Missing Functionality
- Support inside the small-$`n`$ dense eigensolver fallback (projecting onto the orthogonal complement of $Q_C$ before calling dense `eig`/`eigh`).
- Ports outside MATLAB/Octave (currently absent in SciPy `scipy#27265`, PETSc/SLEPc, hypre, Trilinos/Anasazi, Julia, and Rust).

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Make this **unified primal--dual Schur-complement formulation** the standard linear-constraint engine of `uLOBPCG` (seamlessly reducing to invariant deflation whenever $Y$ happens to be $(A,B)$-invariant, while eliminating silent failure on non-invariant constraints!).
- **Python prototype specifics**: Port Alg. 3.1 directly into Python `uLOBPCG` / SciPy (`scipy#27265`), including the small-$`n`$ constrained dense fallback and a reusable `ConstraintState` cache.
- **Do not adopt**: Maintaining separate `CONVENTIONAL_CONSTRAINTS` vs. `SYMMETRIC_CONSTRAINTS` branches or single-pass constraint projections that allow $Y$-component drift.

## References & PDFs

- Reference implementation: [`lobpcg.m` (`f1c6afd`)](https://github.com/lobpcg/blopex/blob/f1c6afda5e135c710ee9d32835d180ce24477e4d/blopex_tools/matlab/lobpcg/lobpcg.m#L456-L545) and [`../../octaveMATLAB/blopex_lobpcg_m/README.md`](../../octaveMATLAB/blopex_lobpcg_m/README.md); developed since 2026-12-23 in [`../../octaveMATLAB/blopex_lobpcg_m/src/lobpcg.m`](../../octaveMATLAB/blopex_lobpcg_m/src/lobpcg.m).
- Companion synthesis paper: [`../../docs/paper/main.pdf`](../../docs/paper/main.pdf).
