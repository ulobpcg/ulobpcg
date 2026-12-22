# ABINIT (`m_lobpcg2.F90` & `m_xg_ortho_RR.F90`)

*(Part of [`fortran/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`abinit/abinit`](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90) audited at commit [`edbeb660`](https://github.com/abinit/abinit/commit/edbeb660) (2026-08-07; `src/48_diago/m_lobpcg2.F90` 918 lines, [`src/45_xgTools/m_xg_ortho_RR.F90`](https://github.com/abinit/abinit/blob/edbeb660/src/45_xgTools/m_xg_ortho_RR.F90) 977 lines) |
| **Authors / Maintainers** | Jordan Bieder, Lucas Baguet ([`@lbaguet`](https://github.com/lbaguet)), Marc Torrent ([`@mtorrent`](https://github.com/mtorrent)), Marc Sarraute ([`@marcsrt`](https://github.com/marcsrt)); 2008 3-level parallelization: François Bottin, Stéphane Leroux, Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), Gilles Zérah |
| **License** | GPL-3.0 |
| **Primary Publication(s)** | F. Bottin, S. Leroux, A. Knyazev, & G. Zérah (2008), *Comput. Mater. Sci.* 42(2):329–336, DOI [`10.1016/j.commatsci.2007.07.019`](https://doi.org/10.1016/j.commatsci.2007.07.019) (`arXiv:0707.3405`) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest `neigenpairs` eigenpairs of standard ($B = I$) and generalized ($B = S \succ 0$) Hermitian pencils in real (`SPACE_CR`) or complex (`SPACE_C`) IEEE `double precision` (FP64) (`lobpcg_run`, [L340](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L340)).
- **Trial Subspace & Operator Cost/Iter**: Sequential block-windowed LOBPCG (`iblock = 1..nblock`, each block of width `blockdim`): 3-block `[X, W, P]` with recursive `AX, BX, AP, BP` updates. Costs **1 block $(A,B)$-call** (`getAX_BX` of width `blockdim`, [L566](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L566)) per inner iteration `iline`, plus one full-block `getAX_BX(AllX0)` only if `ierr /= 0` occurred ([L705–L728](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L705-L728)).
- **Preconditioning, Residual, Stopping & Locking**: Diagonal kinetic-energy preconditioner `pcond`; **block-level stopping only** (no per-vector soft locking inside a block): terminates block `iblock` once `maxResidu < tolerance` over non-buffer states (`nbdbuf`, or occupation-weighted residuals when `nbdbuf == -101`, [L524–L543](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L524-L543), [L651–L669](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L651-L669)).
- **Orthogonalization & Basis Selection**:
  - Sequentially $B$-orthogonalizes current block $X$ and $W$ against all previously converged blocks `1..iblock-1` (`lobpcg_orthoXwrtBlocks`, [L468](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L468), [L554](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L554), [L803–L840](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L803-L840)).
  - Jointly $B$-orthonormalizes the entire combined `[X, W, P]` (or `[X, W]`) block via **single-pass $B$-CholeskyQR** (`xg_Borthonormalize`: `gemm` + `potrf('u')` + `trsm` on `X, BX, AX`, [`m_lobpcg2.F90` L583](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L583), [L601](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L601), [`m_xg_ortho_RR.F90` L86–L150](https://github.com/abinit/abinit/blob/edbeb660/src/45_xgTools/m_xg_ortho_RR.F90#L86-L150)).
- **Gram Assembly & Rayleigh--Ritz**: Standard dense Hermitian Rayleigh--Ritz on the $B$-orthonormalized combined block (`xg_RayleighRitz` via LAPACK `heevd`/`heev` or distributed ScaLAPACK `xgScalapack_heev`, [`m_xg_ortho_RR.F90` L251](https://github.com/abinit/abinit/blob/edbeb660/src/45_xgTools/m_xg_ortho_RR.F90#L251), [L440–L453](https://github.com/abinit/abinit/blob/edbeb660/src/45_xgTools/m_xg_ortho_RR.F90#L440-L453)).
- **Stabilization, Restarts & Failure Recovery**: Automatic **drop-$P$ fallback (`XWP -> XW`)** whenever `iline == 1`, `minResidu < 1e-27` (hardcoded FP64 constant), or `xg_Borthonormalize(XWP)` / `xg_RayleighRitz` fails (`ierr /= 0`, incrementing `nrestart`, [L581–L628](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L581-L628)). If `[X, W]` itself fails CholeskyQR, breaks inner loop and triggers full `AllX0` operator recomputation ([L705–L750](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L705-L750)).
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant block-to-block sequential deflation only; performs a **global subspace Rayleigh--Ritz** across all `neigenpairs` (`AllX0`) after all blocks finish ([L747–L750](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L747-L750)) using cached `AllAX0/AllBX0` (fresh `getAX_BX` only when `ierr /= 0`).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Add per-vector soft locking inside each block** to avoid wasted `getAX_BX` work on converged states within large blocks.
- **Replace single-pass `xg_Borthonormalize` failure break** ([L587](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L587), [L615](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L615)) with shifted CholeskyQR2 + MGS/rank-revealing fallback, and replace the hardcoded `minResidu < 1e-27` ([L581](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90#L581)) with a precision- and spectrum-scaled condition threshold.
- **Unconditionally refresh `AllAX0, AllBX0` before the global final Rayleigh--Ritz** (or check drift) when tight residual tolerances are requested.

### Missing Functionality
- Single/mixed precision (`float32` early-SCF $\to$ `float64` final-SCF) and general non-$(A,B)$-invariant linear constraints $Y$.
- `largest` eigenvalue selection and guard-vector overlap across sequential blocks.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt ABINIT's **clean `XWP -> XW` drop-$P$ fallback on joint CholeskyQR failure**, **buffer-band (`nbdbuf`) convergence masking** (checking convergence only on the first `m - nbdbuf` eigenpairs while using `nbdbuf` extra columns as guard vectors!), and **global final subspace Rayleigh--Ritz** after sequential block-windowed runs.
- **Do not adopt**: Hardcoded `1e-27` FP64 drop thresholds, omitting per-vector soft locking inside a block, or skipping fresh operator evaluation before final Rayleigh--Ritz.

## References & PDFs

- Upstream source: [`src/48_diago/m_lobpcg2.F90`](https://github.com/abinit/abinit/blob/edbeb660/src/48_diago/m_lobpcg2.F90) and [`src/45_xgTools/m_xg_ortho_RR.F90`](https://github.com/abinit/abinit/blob/edbeb660/src/45_xgTools/m_xg_ortho_RR.F90).
- Local open-access PDF: [`pdfs/bottin2008_abinit_lobpcg_arxiv_0707.3405.pdf`](pdfs/bottin2008_abinit_lobpcg_arxiv_0707.3405.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
