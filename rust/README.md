# Rust LOBPCG Implementations (`rust/`)

Memory-safe, BLAS/LAPACK-backed and pure-Rust implementations, tests, benchmarks, and audits for **LOBPCG**.

## Directory Structure

```text
rust/
├── README.md        # This overview, Rust crate survey, and adoption roadmap
├── src/             # Rust reference / uLOBPCG crate sources (`Cargo.toml`, `src/lib.rs`)
├── tests/           # Rust unit, f32/f64/complex, and constraint integration tests
├── benchmarks/      # Criterion / sparse matrix-free Rust benchmark suites
├── docs/            # Audit of ndarray-linalg::lobpcg and pure-Rust (faer/sprs) design notes
├── papers/          # Technical notes and papers referencing Rust eigensolvers
└── pdfs/            # Open-access documents & git-ignored local_pdfs/
```

## Surveyed Open-Source Implementations

### 1. `ndarray-linalg` (`ndarray_linalg::lobpcg`)
- **Repository**: [`rust-ndarray/ndarray-linalg`](https://github.com/rust-ndarray/ndarray-linalg) (`src/lobpcg/`)
- **Key Authors / Maintainers**: Lorenz Schmidt ([`@bytesnake`](https://github.com/bytesnake), primary author of `src/lobpcg/`), Toshiki Teramura ([`@termoshtt`](https://github.com/termoshtt), crate maintainer).
- **API Documentation**: [`docs.rs/ndarray-linalg/latest/ndarray_linalg/lobpcg/`](https://docs.rs/ndarray-linalg/latest/ndarray_linalg/lobpcg/)
- **Key Components**:
  - `lobpcg` solver function for large symmetric/Hermitian operators (`f32`, `f64`, `c32`, `c64` via `ndarray` + OpenBLAS/MKL/Netlib LAPACK bindings).
  - `TruncatedEig`: high-level builder/trait API for truncated extreme eigenpairs (`TruncatedOrder::Largest` / `Smallest`).
  - `TruncatedSvd` (`src/lobpcg/svd.rs`): truncated singular value decomposition built directly atop LOBPCG.
  - `LobpcgResult`: strongly typed convergence enum (`Ok`, `Err(LobpcgError)` carrying partial iterates on non-convergence).
- **Operator Cost / Iter**: 1 block $A$-call ($\le m$ vecs).

### 2. Emerging Pure-Rust Linear Algebra Ecosystems
- Modern pure-Rust linear algebra crates such as **`faer`** and **`sprs`** provide high-performance SIMD dense/sparse primitives without external Fortran/C LAPACK build dependencies and are natural targets for a standalone `ulobpcg-rs` crate.

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

- **Strengths of Rust / `ndarray-linalg::lobpcg`**: Strong compile-time precision and mutability safety (preventing accidental caller-array mutation bugs like `scipy#27264`), ergonomic `LobpcgResult` enum returning partial iterates safely on non-convergence, and first-class `TruncatedSvd` wrapper.
- **Gaps Relative to Stabilized Production LOBPCG**: Needs full audit and parity upgrades for generalized HPD pencils $B \succ 0$, sticky scale-aware explicit Gram switching in `f32`/`c32`, precision-scaled `condestG` drop-$P$ restarts, consistent off-diagonal Gram assembly, final exact Rayleigh--Ritz postprocessing, and unified non-invariant constraints $Y$.
- **Adoption Targets in `rust/`**:
  1. Adopt Rust's **typed `Result` / convergence-state enum** design and **`TruncatedSvd` front-end** across `uLOBPCG` APIs.
  2. Build a trait-generic `ulobpcg` Rust crate supporting both `ndarray` and pure-Rust `faer` backends with zero-allocation preallocated workspaces (`Iterator` / `step!`) and full parity with the seven post-2007 safeguards and non-invariant constraints $Y$.
