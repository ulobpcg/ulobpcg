# Rust LOBPCG Implementations (`rust/`)

Memory-safe, BLAS/LAPACK-backed and pure-Rust implementations, tests, benchmarks, and direct source-code audits for **LOBPCG**.

## Directory Structure

```text
rust/
├── README.md        # This overview, Rust audit summary, and adoption roadmap
├── src/             # Unified uLOBPCG Rust crate sources (`Cargo.toml`, `src/lib.rs`)
├── tests/           # Unified uLOBPCG f32/f64/complex and constraint integration tests
├── benchmarks/      # Criterion / sparse matrix-free Rust benchmark suites
├── docs/            # Direct audit of ndarray-linalg::lobpcg and pure-Rust (`faer`/`sprs`) design notes
├── papers/          # Technical notes and papers referencing Rust eigensolvers
├── pdfs/            # Open-access documents & git-ignored local_pdfs/
└── ndarray_linalg/  # `rust-ndarray/ndarray-linalg` (`src/lobpcg/`, directly audited)
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Audited Open-Source Implementation

| Implementation | Audited Commit & Date | Key Authors / Maintainers | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**`ndarray-linalg::lobpcg`**](ndarray_linalg/README.md) | `rust-ndarray/ndarray-linalg` [`19232cc3`](https://github.com/rust-ndarray/ndarray-linalg/commit/19232cc3) (2026-06-02, `lobpcg.rs` L1–617) | `@bytesnake`, `@termoshtt` | 1 $A$ ($\le m$ vecs; **$B = I$ only**) | $W \perp X$ + 1-pass CholeskyQR (w/ `close_l2` assert L106) | **`explicit_gram_flag = true` hardcoded L212**; LAPACK `eigh` + `.or_else` drop $P$; **real `f32`/`f64` only** (`tol: f32`; `iter==0` returns `Ok`!) | Invariant $Y$ (`unwrap` panics) / No (returns `best_result`) |

### Emerging Pure-Rust Linear Algebra Backends
- Modern pure-Rust SIMD crates such as **`faer`** and **`sprs`** eliminate external C/Fortran LAPACK build dependencies and are ideal backends for a standalone `ulobpcg` Rust crate.

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Adopt Rust's typed `LobpcgResult::{Ok, Err(vals, vecs, rnorm, err), NoResult}` API** and **`TruncatedEig`/`TruncatedSvd` builder pattern** across `uLOBPCG` language bindings.
2. **Fix verified `ndarray-linalg` limitations in Rust `uLOBPCG`**: Change `tol: f32` to `tol: A::Real`, remove the panicking `close_l2(..., 1e-5)` check inside `orthonormalize` and `unwrap()` calls in `apply_constraints`, add complex Hermitian (`c32`/`c64`) conjugate transposes and generalized pencils $B \succ 0$, fix consistent off-diagonal Gram assembly, and add capped `condestG` restarts, unified non-invariant constraints $Y$, and final exact Rayleigh--Ritz.
