# `ndarray-linalg` (`ndarray_linalg::lobpcg`)

*(Part of [`rust/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`rust-ndarray/ndarray-linalg`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs) audited at commit [`19232cc3`](https://github.com/rust-ndarray/ndarray-linalg/commit/19232cc3) (2026-06-02; `lobpcg.rs` 617 lines, [`eig.rs`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/eig.rs), [`svd.rs`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/svd.rs)) |
| **Authors / Maintainers** | Lorenz Schmidt ([`@bytesnake`](https://github.com/bytesnake)), Toshiki Teramura ([`@termoshtt`](https://github.com/termoshtt)) |
| **License** | MIT OR Apache-2.0 |
| **Primary Publication(s)** | API documentation: [`docs.rs/ndarray-linalg/latest/ndarray_linalg/lobpcg/`](https://docs.rs/ndarray-linalg/latest/ndarray_linalg/lobpcg/) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest or largest (`Order::Smallest`/`Order::Largest`) eigenpairs of **standard ($B = I$) real symmetric ONLY** (`A: Float + Scalar + Lapack` supports `f32`/`f64`, excludes complex `c32`/`c64`, [L140–L150](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L140-L150)).
- **Trial Subspace & Operator Cost/Iter**: Three-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ modeled on SciPy with recursive $AX, AP$ updates. Costs **1 block $A$-call** ($\le m$ vectors) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Optional in-place preconditioner `m`; out-of-order soft locking (`activemask`). **Two stopping/tolerance bugs**: (1) accepts **`tol: f32`** ([L149](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L149)), truncating `f64` tolerances to single precision; (2) breaks with **`Ok` when `iter == 0`** (`if current_block_size == 0 || iter == 0`, [L256](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L256)), returning **`LobpcgResult::Ok(...)` even when `maxiter` expires without converging** ([L438](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L438))!
- **Orthogonalization & Basis Selection**: Explicit $W_{\mathcal{I}} \perp X$ + single-pass CholeskyQR (`orthonormalize`, [L102–L118](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L102-L118)). **Panic bug**: calls `close_l2(..., 1e-5)` inside production `orthonormalize` ([L106–L109](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L106-L109)), panicking on ill-conditioned or large-norm blocks!
- **Gram Assembly & Rayleigh--Ritz**: **Hardcodes `explicit_gram_flag = true` from iteration 1** ([L212](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L212)), rendering the SciPy-1.4 threshold switch ([L279–L289](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L279-L289)) dead code. Uses SciPy-style mixed off-diagonal blocks (`X^T AR`, `R^T AP`) and solves generalized RR via LAPACK `sorted_eig` ([L35–L55](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L35-L55)).
- **Stabilization, Restarts & Failure Recovery**: Automatic **drop-$P$ fallback** via `.or_else(...)` ([L372](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L372)) on $P$-orthonormalization or 3-block `eigh` failure; tracks `best_result` minimizing sum of residual norms ([L203](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L203), [L232–L238](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L232-L238)) and returns strongly typed `LobpcgResult::{Ok, Err, NoResult}` ([L28](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L28)). No `condestG` monitor or drift refresh.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant linear constraints $Y$ only (`apply_constraints`, [L76–L97](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L76-L97), panicking via `.unwrap()` on rank-deficient $Y$ at [L87](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L87), [L94](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L94), [L173](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L173)); **no** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix all four verified bugs**: (1) return `LobpcgResult::Err` (not `Ok`) when `iter == 0` with `current_block_size > 0` ([L256](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L256), [L438](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L438)); (2) change `tol: f32` to `tol: A::Real` ([L149](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L149)); (3) remove the panicking `close_l2` check from production `orthonormalize` ([L106–L109](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L106-L109)); (4) replace `.unwrap()` in `apply_constraints` / `cholesky_yy` ([L87](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L87), [L173](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L173)) with `LobpcgResult::NoResult` error propagation.
- **Align Gram & postprocessing with `lobpcg.m` Rev. 4.19**: Use consistent off-diagonal blocks (`AX^T W`, `AX^T P`, `(AW)^T P`), initialize `explicit_gram_flag = false` with scale-aware switching ([L212](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs#L212)), add precision-scaled capped `condestG` restarts, and add final exact Rayleigh--Ritz.

### Missing Functionality
- Generalized Hermitian pencils $B = B^* \succ 0$.
- Complex Hermitian types (`c32`, `c64` with conjugate transpose `.t().mapv(Conj)`).
- Unified non-$(A,B)$-invariant linear constraints $Y$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Adopt `ndarray-linalg`'s **structured result status design** (cleanly returning best partial iterates alongside explicit convergence/failure status, e.g., a Python result dataclass / MATLAB `failureFlag` + `bestblockVectorX`) and its **`TruncatedSvd` thin wrapper** built on top of `uLOBPCG`.
- **Do not adopt**: Hardcoding `tol: f32`, returning `Ok` when `maxiter` expires unconverged, putting test assertions (`close_l2`) inside production CholeskyQR, or skipping final exact Rayleigh--Ritz.

## References & PDFs

- Upstream source: [`lobpcg.rs` (`19232cc3`)](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs), [`eig.rs`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/eig.rs), [`svd.rs`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/svd.rs).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
