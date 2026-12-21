# `IterativeSolvers.jl` (`src/lobpcg.jl`)

> Pure-Julia LOBPCG implementation featuring a clean zero-allocation stateful iterator and preallocated workspace API (`LOBPCGIterator`/`lobpcg!`/`Blocks`) and the earliest verified `Float32`/`ComplexF32` test cases (2019-01-15), over an unstabilized 2007 BLOPEX numerical core.

*(Part of [`julia/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`JuliaLinearAlgebra/IterativeSolvers.jl`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl) |
| **Audited Revision / Reference** | Audited at commit [`06269bd0`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/commit/06269bd0) (2019-01-15, `src/lobpcg.jl` lines 31, 117–175, 365–749; `test/lobpcg.jl` lines 31–43) |
| **Key Authors / Maintainers** | Mohamed Tarek ([`@mohdibntarek`](https://github.com/mohdibntarek), primary author of `src/lobpcg.jl`), Lorenzo Stella ([`@lostella`](https://github.com/lostella)) |
| **License** | MIT |
| **Primary Publication(s)** | JuliaLinearAlgebra documentation; historical `Float32`/`ComplexF32` priority documented in Section 2 & Appendix B of *Toward Efficient and Stable LOBPCG* |

## Directory Structure

```text
iterativesolvers_jl/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); generic Julia types including `Float32`, `Float64`, `ComplexF32`, `ComplexF64` (`test/lobpcg.jl` lines 31–43 as early as 2019-01-15). |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector apps each). |
| **Basis & Orthogonalization** | 2007 BLOPEX template: single-pass $B$-CholeskyQR; **no** $W_{\mathcal{I}} \perp_B X$ projection. |
| **Gram Assembly & Rayleigh--Ritz** | 2007 BLOPEX implicit diagonal Gram blocks solved via generalized dense `eigen`. |
| **Locking & Stopping** | Out-of-order soft locking; Euclidean residual norm stopping. |
| **Failure Recovery & Restarts** | **None** (no sticky explicit-Gram switch, no `condestG`, no drop-$P$ recovery, no drift refresh). |
| **Constraints $Y$ & Final Exact RR** | Invariant linear constraints $Y$ via a `Constraint` struct accepting precomputed $BY$ (lines 144–175); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Zero-allocation **stateful iterator and preallocated workspace API** (`LOBPCGIterator`, in-place `lobpcg!`, `Blocks` workspace, lines 31, 117–143). |

## Verified Findings & Notable Limitations

- **Historical FP32 priority**: `test/lobpcg.jl` lines 31–43 exercised `Float32` and `ComplexF32` LOBPCG by 2019-01-15 (five months before `lobpcg.m` Rev. 4.17 and SciPy 1.4.0), though without FP32-specific explicit-Gram stabilization.
- Numerically inherits every failure mode of the 2007 BLOPEX baseline (no $W \perp_B X$, no explicit Gram switch, no drop-$P$ recovery, no final exact RR).

## Comparative Assessment

Software architecture (preallocated `Blocks`, stateful `LOBPCGIterator`, precomputed `BY` in `Constraint`) is cleaner than monolithic function-only drivers, but its numerical core lags far behind `lobpcg.m` Rev. 4.19, SciPy, and `LOBPCGEigensolver.jl`.

## Adoption Recommendations for `uLOBPCG`

Adopt `IterativeSolvers.jl`'s **preallocated workspace and stateful iterator API** (extending `Constraint` to cache $Q_C, Y, AY, TQ_C$ for non-invariant constraints), while completely replacing its unstabilized 2007 numerical core with `uLOBPCG`'s seven safeguards.

## References & PDFs

- Upstream source: [`src/lobpcg.jl`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl) and [`test/lobpcg.jl`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/test/lobpcg.jl#L31-L43).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
