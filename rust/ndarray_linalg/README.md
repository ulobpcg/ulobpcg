# `ndarray-linalg` (`ndarray_linalg::lobpcg`)

> Memory-safe Rust LOBPCG implementation inspired by SciPy 1.4–1.10 with strongly typed `LobpcgResult` return enums, best-iterate tracking, automatic drop-$P$ fallback, and high-level `TruncatedEig` / `TruncatedSvd` builders.

*(Part of [`rust/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`rust-ndarray/ndarray-linalg`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs) (`src/lobpcg/{lobpcg.rs,eig.rs,svd.rs,mod.rs}`) |
| **Audited Revision / Reference** | Audited at commit [`19232cc3`](https://github.com/rust-ndarray/ndarray-linalg/commit/19232cc3) (2026-06-02, `lobpcg.rs` lines 1–617, `eig.rs`, `svd.rs`) |
| **Key Authors / Maintainers** | Lorenz Schmidt ([`@bytesnake`](https://github.com/bytesnake), primary author of `src/lobpcg/`), Toshiki Teramura ([`@termoshtt`](https://github.com/termoshtt), crate maintainer) |
| **License** | MIT OR Apache-2.0 |
| **Primary Publication(s)** | Crate API documentation: [`docs.rs/ndarray-linalg/latest/ndarray_linalg/lobpcg/`](https://docs.rs/ndarray-linalg/latest/ndarray_linalg/lobpcg/) |

## Directory Structure

```text
ndarray_linalg/
├── README.md        # This architectural audit, comparative assessment, and adoption guide
├── src/             # Source pointers, audited excerpts, patches, or adapters
├── tests/           # Parity, precision, and regression tests
├── benchmarks/      # Reproducible accuracy and timing harnesses
├── docs/            # Line-by-line audit notes and issue tracking
├── papers/          # TeX notes and BibTeX references
└── pdfs/            # Open-access PDFs and git-ignored local_pdfs/
```

## Architecture & Algorithmic Profile

| Dimension | Audited Behavior |
| :--- | :--- |
| **Pencil & Precision** | **Standard ($B = I$) real symmetric ONLY**: trait bound `A: Float + Scalar + Lapack` (line 140) supports `f32`/`f64` and excludes complex `c32`/`c64` (uses `.t()` transpose without conjugation throughout!). |
| **Operator Cost / Iter** | **1 block $A$-call** ($\le m$ single-vector apps, line 262: `let ar = a(r.view())`). |
| **Basis & Orthogonalization** | In-place preconditioning `m(...)`, invariant $Y$-deflation via prefactored `cholesky_yy` (lines 176–180, 250–252), explicit $W_{\mathcal{I}} \perp X$ (`active_block_r -= &x.dot(&x.t().dot(&active_block_r))`, line 255), and single-pass CholeskyQR (`orthonormalize`, lines 101–118). |
| **Gram Assembly & Rayleigh--Ritz** | **Always assembles explicit Gram matrices from iteration 1**: `let mut explicit_gram_flag = true;` is hardcoded at line 206 (rendering the SciPy-1.4-style `1.0`/`1e-8` threshold check at lines 265–276 a no-op). Uses SciPy-style off-diagonal blocks `x.t().dot(&ar)` and `r.t().dot(active_ap)`; LAPACK generalized `eigh` (`sorted_eig`, lines 34–55). |
| **Locking & Stopping** | Out-of-order soft locking (`activemask`, lines 233–237); Euclidean residual norm checked against **`tol: f32`** (line 148, truncating `f64` tolerances to single precision!); caps `iter = min(n * 10, maxiter)` (line 172). |
| **Failure Recovery & Restarts** | Automatic **drop-$P$ fallback** via Rust `.or_else(...)` (lines 346–365) whenever $P$-orthonormalization or the 3-block `eigh` fails; tracks `best_result` by minimum sum of residual norms (lines 222–230) and returns `LobpcgResult::{Ok, Err(vals, vecs, rnorm, err), NoResult(err)}`. |
| **Constraints $Y$ & Final Exact RR** | Invariant linear constraints $Y$ only (`apply_constraints`, lines 76–97); **No** final exact Rayleigh--Ritz (returns cached `best_result`). |
| **Parallelism & API** | Rust `ndarray` + OpenBLAS/MKL/Netlib LAPACK bindings; high-level `TruncatedEig` (`eig.rs`) and `TruncatedSvd` (`svd.rs`) wrappers. |

## Verified Findings & Notable Limitations

- **Direct audit corrected an earlier claim**: `lobpcg()` is restricted to **real `f32`/`f64` only** (line 140 `A: Float`), NOT complex `c32`/`c64`, and does NOT support generalized pencils $B \neq I$.
- **Hardcoded `explicit_gram_flag = true`** (line 206) makes the SciPy-style switching code at lines 265–276 dead logic (explicit Gram is always active from iteration 1).
- **Tolerance precision truncation**: `tol: f32` (line 148) prevents requesting tight FP64 tolerances below `f32` precision (or loses precision on tolerances like `1e-12`).
- **Debug-style assertion in production `orthonormalize`** (lines 105–109): calls `close_l2(&gram_vv, &L*L^T, 1e-5)` on every Cholesky factorization, which can panic on ill-conditioned or large-norm blocks!
- Uses `unwrap()` inside `apply_constraints` (lines 85, 92, 177), panicking on rank-deficient constraints $Y$ instead of returning `LobpcgResult::NoResult`.

## Comparative Assessment

Cleanest typed error-handling API (`LobpcgResult` carrying partial best iterates safely on failure) and strong `TruncatedSvd` ergonomics, plus 1-block-call efficiency with $W \perp X$, explicit Gram matrices, and drop-$P$ fallback. Trails `lobpcg.m` Rev. 4.19 and SciPy on generalized $B \succ 0$, complex support, `f64` tolerance typing, `condestG` monitoring, consistent off-diagonal Gram assembly, non-invariant constraints $Y$, and final exact Rayleigh--Ritz.

## Adoption Recommendations for `uLOBPCG`

Adopt Rust's **`LobpcgResult` typed convergence enum** (returning partial iterates cleanly without silent corruption) and **`TruncatedSvd` builder** across `uLOBPCG` APIs; build a trait-generic Rust `ulobpcg` crate (supporting `ndarray` and pure-Rust `faer`) fixing `tol: A::Real`, complex conjugation, `B != I`, `unwrap()` panics, `close_l2` panics, `condestG`, final exact RR, and non-invariant $Y$.

## References & PDFs

- Upstream source: [`ndarray-linalg/src/lobpcg/lobpcg.rs`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/lobpcg.rs), [`eig.rs`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/eig.rs), and [`svd.rs`](https://github.com/rust-ndarray/ndarray-linalg/blob/19232cc3/ndarray-linalg/src/lobpcg/svd.rs).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
