# `diaglib` (Fortran 95, CFOUR Interface)

*(Part of [`fortran/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`Molecolab-Pisa/diaglib`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90) audited at commit [`81bf1c29`](https://github.com/Molecolab-Pisa/diaglib/commit/81bf1c29) (2026-09-18; `lobpcg_driver.f90` 571 lines, [`dgl_orthogonalizations.f90`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90) 823 lines) |
| **Authors / Maintainers** | Tommaso Nottoli ([`@tnottoli`](https://github.com/tnottoli)), Ivan Giannì ([`@i-gianni`](https://github.com/i-gianni)), Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), Filippo Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)), Felix Broecker ([`@FelixBroecker`](https://github.com/FelixBroecker)) |
| **License** | LGPL-3.0 |
| **Primary Publication(s)** | T. Nottoli, I. Giannì, A. Levitt, & F. Lipparini (2023), *Theor. Chem. Acc.* 142(8):69, DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y) (`arXiv:2305.06668v1`) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest `n_eig` eigenpairs of standard ($B = I$) and generalized ($B = B^T \succ 0$) **real `double precision` (FP64)** symmetric pencils (`lobpcg_driver.f90`).
- **Trial Subspace & Operator Cost/Iter**: Mutually orthonormal Hetmaniuk--Lehoucq 3-block basis $V = [X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ with orthogonal basis updates for $AX, BX$. Costs **1 block $A$-call and 1 block $B$-call** ($\le n_{\mathrm{act}}$ vector apps) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Supports optional per-root eigenvalue-shift injection (`precnd_shift`, passing $-\lambda_j$ into `precnd`, [`lobpcg_driver.f90` L35](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L35), [L262](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L262), [L450](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L450)). Checks dual RMS and max-entry residual norms with in-order soft locking ([L279–L280](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L279-L280), [L355–L384](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L355-L384)).
- **Orthogonalization & Basis Selection**:
  - Standard path (`ortho_vs_x` / `orthonormalize_vs_x`, [`dgl_orthogonalizations.f90` L694–L821](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L694-L821)): Mutually orthogonalizes $W_{\mathcal{I}} \perp [X, P_{\mathcal{I}}]$ via **shifted iterated CholeskyQR2** (`ortho_cd`: diagonal scaling, `dpotrf`, adaptive shift $\max(\varepsilon \alpha, \tau_{\mathrm{ortho}})$ starting at $\alpha = 100$ multiplying by $10$, `dtrtri`, cheap triangular norm bound `norm_est`, stopping when $\varepsilon\,\kappa(L)^2 < \tau_{\mathrm{ortho}} = 2\varepsilon_{\mathrm{mach}}$ with no shift, [L8](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L8), [L219–L410](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L219-L410)).
  - **Growth-monitored MGS fallback (`gs_fallback`)**: Whenever `ortho_cd` fails, `linv_norm > max_growth_cd` ($10^{10}$, [L10](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L10)), a vector collapses to roundoff, or 3 passes fail to converge, switches to two-pass Kahan--Parlett Gram--Schmidt (`keep_ratio = 0.5`) replacing numerically dependent columns with random vectors ([L523–L631](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L523-L631), [L779–L815](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L779-L815)).
  - Generalized path (`b_ortho_vs_x` + `b_ortho`): projects $B$-orthogonally against $[X, P]$ ([`lobpcg_driver.f90` L456](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L456)), then applies **single-pass** $B$-CholeskyQR `b_ortho` ([`lobpcg_driver.f90` L318](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L318), [`dgl_orthogonalizations.f90` L84–L200](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L84-L200)).
  - Extracts orthogonal $P$ implicitly in coefficient space via `ortho_vs_x(ld_current, n_max, n_act, u_x, u_p)` ([`lobpcg_driver.f90` L562](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L562)).
- **Gram Assembly & Rayleigh--Ritz**: Explicit projected $V^T A V$ guarded by `dgl_check_finite` and solved via standard dense LAPACK `dsyev` ([`lobpcg_driver.f90` L334–L342](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90#L334-L342)).
- **Stabilization, Restarts & Failure Recovery**: Uses `gs_fallback` on Cholesky growth; **no** steepest-descent drop-$P$ recovery if `b_ortho` or `dsyev` fails, and **no** operator-drift refresh.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Harden generalized `b_ortho` ([L84–L200](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L84-L200))**: Replace single-pass generalized $B$-CholeskyQR with shifted $B$-CholeskyQR2 + $B$-MGS fallback (or drop-$P$ generalized RR fallback) when $\kappa_2(B)$ is large.
- **Add steepest-descent drop-$P$ recovery, condition-triggered $AX/BX$ refresh, and final exact Rayleigh--Ritz** so recursive drift cannot corrupt tight-tolerance solutions.
- **Scale `max_growth_cd = 1e10`** ([L10](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90#L10)) to $\varepsilon_{\mathrm{mach}}^{-1/2}$ if extending to `real32`.

### Missing Functionality
- Complex Hermitian (`complex(dp)`) and single/mixed precision (`real(sp)`).
- Linear constraints $Y$ (invariant and non-invariant) and `largest` eigenvalue selection.
- `bestblockVectorX` tracking and windowed block-size decoupling.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt `diaglib`'s **growth-monitored shifted CholeskyQR2 $\to$ two-pass MGS fallback** (with precision-scaled `max_growth_cd = O(eps^(-1/2))`) as the on-demand fallback orthogonalizer when 1-pass $B$-CholeskyQR fails, plus **pre-LAPACK finiteness checks (`dgl_check_finite`)** and **optional eigenvalue-shift injection (`precnd_shift`)** for Davidson-style diagonal preconditioners.
- **Do not adopt**: Limiting generalized $B \succ 0$ to unguarded single-pass `b_ortho` or omitting drop-$P$ restarts and final exact Rayleigh--Ritz.

## References & PDFs

- Upstream source: [`lobpcg_driver.f90`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90) and [`dgl_orthogonalizations.f90`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90).
- Local open-access PDF (CC-BY 4.0): [`pdfs/nottoli2023_tca_oa_ccby4.pdf`](pdfs/nottoli2023_tca_oa_ccby4.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
