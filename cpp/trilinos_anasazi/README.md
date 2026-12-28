# Trilinos / Anasazi (`Anasazi::LOBPCG` & `LOBPCGSolMgr`)

*(Part of [`cpp/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`trilinos/Trilinos`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp) audited at commit [`7af7f4c8`](https://github.com/trilinos/Trilinos/commit/7af7f4c8) (2024-06-24; `AnasaziLOBPCG.hpp` 2,309 lines, [`AnasaziLOBPCGSolMgr.hpp`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCGSolMgr.hpp) 1,076 lines) |
| **Authors / Maintainers** | Ulrich L. Hetmaniuk, Richard B. Lehoucq, Heidi K. Thornquist ([`@hkthorn`](https://github.com/hkthorn)), Christopher G. Baker ([`@cgbaker`](https://github.com/cgbaker)) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | U. L. Hetmaniuk & R. B. Lehoucq (2006), *J. Comput. Phys.* 218(1):324–332, DOI [`10.1016/j.jcp.2006.02.007`](https://doi.org/10.1016/j.jcp.2006.02.007); C. G. Baker et al. (2009), *ACM TOMS* 36(3):13, DOI [`10.1145/1527286.1527287`](https://doi.org/10.1145/1527286.1527287) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest or largest eigenpairs of standard ($M = I$) and generalized ($K x = \lambda M x$, $M = M^* \succ 0$) Hermitian pencils; templated `ScalarType` (`float`/`double`, real/complex).
- **Trial Subspace & Operator Cost/Iter**: Three-block $[X, H, P]$ (where $H$ is the preconditioned residual block) with recursive updates of $K X, M X, K P, M P$. Costs **1 block $K$-call and 1 block $M$-call** ($\le \text{blockSize}$ vectors) per iteration inside `iterate()` ([L1318–L1540](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1318-L1540)).
- **Preconditioning, Residual, Stopping & Locking**: Preconditions $R = K X - M X \Theta$ to $H$; stopping and **external hard locking** live in `LOBPCGSolMgr` with configurable tighter **`Locking Tolerance`** (default `0.1 * tol`), `Relative Locking Tolerance`, `Locking Quorum`, and `Max Locked` ([`AnasaziLOBPCGSolMgr.hpp` L177–L180](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCGSolMgr.hpp#L177-L180), [L359–L407](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCGSolMgr.hpp#L359-L407)).
- **Orthogonalization & Basis Selection**: Direct realization of Hetmaniuk & Lehoucq (2006) Alg. 2 (`fullOrtho_ = true` by default, [L627](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L627)):
  - Projects and $M$-orthonormalizes $H \perp_M [\text{auxVecs}, X, P]$ via pluggable `MatOrthoManager` (SVQB or DGKS, [L1386–L1405](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1386-L1405)).
  - Constructs $M$-orthonormal $P \perp_M X_{\mathrm{new}}$ implicitly in $O(m^3)$ coefficient space using LAPACK `POTRF('U', ...)` + BLAS `TRSM` on $C^H M C$ ([L1623–L1718](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1623-L1718)).
  - Optional `Full Ortho = false` mode reverts to non-mutually-orthogonal $[X, H, P]$ with generalized Rayleigh--Ritz.
- **Gram Assembly & Rayleigh--Ritz**: Always assembles full explicit `KK, MM` Gram matrices and solves via `Utils::directSolver` ([L1549–L1591](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1549-L1591)).
- **Stabilization, Restarts & Failure Recovery**: Throws `LOBPCGRitzFailure` when `nevLocal_ != localSize` (indefinite projected mass matrix, [L1589–L1590](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1589-L1590)); however, `LOBPCGSolMgr` recovery from `LOBPCGRitzFailure` (switching to `Full Ortho` or dropping $P$) is **inactive when `Full Ortho = true`**, and Cholesky failure at [L1682–L1701](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1682-L1701) throws an unrecovered `std::logic_error`/exception. No operator-drift refresh or `condestG` monitor.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant auxiliary deflation vectors (`auxVecs_`, [L897–L905](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L897-L905), [L1087](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1087)); **no** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Enable drop-$P$ / rank-revealing recovery under `Full Ortho = true`**: Catch Cholesky failure in `POTRF` ([L1682–L1701](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1682-L1701)) and `LOBPCGRitzFailure` ([L1589](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp#L1589)) even when `fullOrtho_ == true`, falling back to steepest descent $[X, H]$ or rank-revealing `svqbDrop`.
- **Add condition-triggered $KX, MX$ refreshes** and **final exact Rayleigh--Ritz** across locked + converged vectors to eliminate accumulated drift in FP32 or tight-tolerance FP64.
- **Add precision-scaled explicit-Gram / FP32 safeguards** for `ScalarType = float` / `std::complex<float>`.

### Missing Functionality
- Unified non-$(A,B)$-invariant linear constraints $Y$ (beyond invariant `auxVecs_`).
- `bestblockVectorX` tracking and graceful non-fatal return on late-stage breakdown.
- Single-pass cheap fast-path orthogonalizer with automatic on-demand escalation to `Full Ortho` only when conditioning requires it.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt Anasazi's **pluggable orthogonalization policy interface** (defaulting to low-cost 1-pass $B$-CholeskyQR + $W \perp_B X$, escalating on demand to HL full orthogonalization / SVQB / shifted CholeskyQR2).
- **Adopt with hard locking only**: The **tighter locking tolerance (`0.1 * tol`) + locking quorum**. With soft locking, locked columns stay in the Rayleigh--Ritz step, which can rotate a locked column of a multiple eigenvalue with one still iterated, whatever the margin; iterate a column again once its residual norm exceeds `tol` instead (see [`lobpcg.m`](../../octaveMATLAB/blopex_lobpcg_m/README.md)).
- **Do not adopt**: Disabling drop-$P$ failure recovery under full orthogonalization, throwing unrecovered exceptions on `POTRF` failure, or omitting final exact Rayleigh--Ritz.

## References & PDFs

- Upstream source: [`AnasaziLOBPCG.hpp`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp) and [`AnasaziLOBPCGSolMgr.hpp`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCGSolMgr.hpp).
- Local reference PDF (git-ignored publisher): `pdfs/local_pdfs/hetmaniuk_lehoucq_2006_jcp.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
