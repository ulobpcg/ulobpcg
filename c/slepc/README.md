# SLEPc (`EPSLOBPCG` & `EPSBLOPEX`)

*(Part of [`c/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`slepc/slepc`](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c) audited at commit [`1afcbd45`](https://gitlab.com/slepc/slepc/-/commit/1afcbd45) (2026-09-21; native `src/eps/impls/cg/lobpcg/lobpcg.c` 720 lines, BLOPEX wrapper [`src/eps/impls/external/blopex/blopex.c`](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/external/blopex/blopex.c) 424 lines) |
| **Authors / Maintainers** | Jose E. Roman ([`@joseeroman`](https://github.com/joseeroman)), Alejandro Lamas Daviña, Eloy Romero ([`@eromero-vlc`](https://github.com/eromero-vlc)) |
| **License** | BSD-2-Clause |
| **Primary Publication(s)** | V. Hernández, J. E. Román, & V. Vidal (2005), *ACM TOMS* 31(3):351–362, DOI [`10.1145/1089014.1089019`](https://doi.org/10.1145/1089014.1089019) |

## LOBPCG Algorithmic Setup Implemented

### Native `EPSLOBPCG` (`src/eps/impls/cg/lobpcg/lobpcg.c`)
- **Problem & Precision**: Smallest or largest eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) real or complex Hermitian pencils at compile-time PETSc scalar precision (`float32`/`float64`/`float128`).
- **Trial Subspace & Operator Cost/Iter**: Three-block subspace $Z = [X, R, P]$ of width $nv \le 3\,bs$ with **no $AX/BX$ reuse inside Gram assembly**: every step calls `BVMatProject(Z, A, Z, M)` (width $nv \le 3\,bs$, [L353](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L353)) plus `BVMatMult(X, A, AX)` (width $bs$, [L378](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L378)) — **2 block $A$-calls ($\le 4\,bs$ single-vector apps)** and analogously **2 block $B$-calls ($\le 4\,bs$ apps)** when $B \neq I$ ([L180](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L180), [L357](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L357)).
- **Preconditioning, Residual, Stopping & Locking**: Applies PETSc `ST` preconditioner; optionally checks $\operatorname{Re}(r_j^* w_j) < 0$ (disabled by default, enabled via `-eps_lobpcg_checkprecond`, aborting on negative inner product, [L92](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L92), [L111](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L111), [L300–L313](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L300-L313)). Combines in-order soft locking with **block-windowed hard locking and guard vectors** (`restart = 0.9`, `guard = min((1-restart)*bs + 0.45, bs - 1)`, [L72–L76](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L72-L76), [L220–L282](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L220-L282)), decoupling `nev` from block width `bs`.
- **Orthogonalization & Basis Selection**: Orthogonalizes $W$ against locked/deflation basis $Y$ (`BVOrthogonalizeVec(Y, w, ...)`, [L317](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L317)), then orthonormalizes $R$ and $P$ **separately** via `BVOrthogonalize` (DGKS/CGS, [L331–L334](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L331-L334)), **without** explicit $W_{\mathcal{I}} \perp_B X$.
- **Gram Assembly & Rayleigh--Ritz**: Recomputes full explicit $Z^* A Z$ and $Z^* B Z$ via `BVMatProject` every iteration and solves dense generalized RR via `DSSolve` (`DSGHEP`, [L353–L362](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L353-L362)).
- **Stabilization, Restarts & Failure Recovery**: No drop-$P$ recovery on `DSSolve` breakdown, no `condestG` monitor, no `bestblockVectorX` tracking.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant deflation subspace $Y$ (`EPSSetDeflationSpace`, [L242](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L242), [L317](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L317)); **no** final exact Rayleigh--Ritz across locked + active blocks.

### External BLOPEX Wrapper `EPSBLOPEX` (`src/eps/impls/external/blopex/blopex.c`)
- Wraps 2007 BLOPEX `lobpcg_solve_double`/`complex` inside an outer sequential block loop (`while (eps->reason == EPS_CONVERGED_ITERATING)`, [L201–L228](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/external/blopex/blopex.c#L201-L228)), passing `eps->nds + eps->nconv` leading vectors of `eps->V` as invariant `constraints` ([L206](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/external/blopex/blopex.c#L206)). Inherits all 2007 BLOPEX C limitations (including `sizeP = 0` bug).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Eliminate $4\times$ operator overhead in `EPSLOBPCG`**: Maintain cached $AX, BX, AP, BP$ updated via small dense multiplications (cutting operator cost to 1 block call of width $\le bs$ per step), reserving full `BVMatProject` for condition-triggered refreshes and final exact Rayleigh--Ritz.
- **Add explicit $W_{\mathcal{I}} \perp_B X$ before `BVOrthogonalize(R)`** ([L331](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L331)) and **steepest-descent drop-$P$ recovery** when `DSSolve` encounters an indefinite projected Gram matrix.
- **Change `-eps_lobpcg_checkprecond` ([L300–L313](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c#L300-L313)) from hard abort to warning** so indefinite/shifted preconditioners remain usable.
- **Add final exact Rayleigh--Ritz** over the full locked + converged subspace.

### Missing Functionality
- Unified non-$(A,B)$-invariant linear constraints $Y$.
- Runtime mixed-precision preconditioning / FP32+FP64 hybrid modes (beyond compile-time PETSc scalar precision).
- Precision-scaled `condestG` monitoring and `bestblockVectorX` tracking.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt SLEPc's **automatic block-windowed hard locking with configurable guard vectors** (`restart` fraction & `guard` count) whenever `nev > blockSize`, plus an opt-in non-fatal diagnostic warning for $\operatorname{Re}(r_j^* w_j) < 0$.
- **Do not adopt**: Recomputing `BVMatProject(Z, A, Z)` + `BVMatMult(X, A, AX)` every iteration ($4\times$ operator cost), omitting $W_{\mathcal{I}} \perp_B X$, or hard-aborting on indefinite preconditioners.

## References & PDFs

- Upstream source: [`src/eps/impls/cg/lobpcg/lobpcg.c`](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c) and [`src/eps/impls/external/blopex/blopex.c`](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/external/blopex/blopex.c).
- Local open-access PDF (Ma et al. 2025 SLEPc extension, see also [`../../agnostic/algorithms/ma_2025_amcs.md`](../../agnostic/algorithms/ma_2025_amcs.md)): [`pdfs/ma2025_amcs_projection_lobpcg_oa.pdf`](pdfs/ma2025_amcs_projection_lobpcg_oa.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
