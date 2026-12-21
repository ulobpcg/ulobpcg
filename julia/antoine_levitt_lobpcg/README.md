# `antoine-levitt/LOBPCG` (`lobpcg.jl`)

> Standalone Julia research reference implementation by Antoine Levitt introducing shifted iterated CholeskyQR with cheap `normest(invR)` growth-factor bounds and Hetmaniuk--Lehoucq coefficient-space $P$-updates—direct precursor to `DFTK.jl` / `LOBPCGEigensolver.jl`.

*(Part of [`julia/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`antoine-levitt/LOBPCG`](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl) *(verified Julia source; relocated from `python/` to `julia/`)* |
| **Audited Revision / Reference** | Audited at commit [`a8d6a053`](https://github.com/antoine-levitt/LOBPCG/commit/a8d6a053) (2021-06-06, `lobpcg.jl` lines 1–362) |
| **Key Authors / Maintainers** | Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)) |
| **License** | No explicit license file in repository |
| **Primary Publication(s)** | Precursor research code to T. Nottoli, I. Giannì, A. Levitt, & F. Lipparini, *Theor. Chem. Acc.* 142(8):69 (2023), DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y) |

## Directory Structure

```text
antoine_levitt_lobpcg/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); generic real/complex Julia `eltype` (`Float32`/`Float64`/`Complex`). |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector apps each) via orthogonal rotations of `AX, BX`. |
| **Basis & Orthogonalization** | Hetmaniuk--Lehoucq full mutual orthogonalization `ortho(R, [full_X, P], [full_BX, BP])` using **shifted iterated CholeskyQR** (`safe_cholesky`, $\alpha = 100\varepsilon \times 10$ up to 10 retries, lines 19–51), `normest(invR)` error bound (`eps * condR^2 < tol`, line 92), `drop!` randomizing columns below $2\varepsilon$ (lines 103–113), and single-pass $B$-CholeskyQR for $B \neq I$ (lines 344–352). |
| **Gram Assembly & Rayleigh--Ritz** | Standard dense `eigen(Hermitian(X'AX))` (lines 13–16); extracts orthogonal $P$ in coefficient space via `cP = ortho(cX - e, cX, cX)` (lines 296–302). |
| **Locking & Stopping** | In-order soft locking (`nlocked`, lines 265–279) with configurable `m_to_check <= M` guard vectors. |
| **Failure Recovery & Restarts** | Shifted Cholesky retries + randomizing near-zero columns in `drop!`; throws hard `error(...)` after 10 Cholesky/ortho retries (lines 45, 94, 152); no SVD/MGS fallback, no drop-$P$ restart, no drift refresh. |
| **Constraints $Y$ & Final Exact RR** | **None** (no linear constraints $Y$); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Single-file, 362-line pure-Julia reference prototype. |

## Verified Findings & Notable Limitations

- Direct source verification confirmed this repository is **100% Julia (`lobpcg.jl`)**, not Python (correcting an earlier directory misplacement).
- Documents the exact algorithmic origin of `LOBPCGEigensolver.jl`'s shifted CholeskyQR + `normest(invR)` estimator and `m_to_check` guard-vector locking.
- Relies on explicit `inv(R)` (line 74: `invR = inv(R); X = X*invR`), single-pass generalized $B$-CholeskyQR (assuming well-conditioned $B$, line 345 comment), and lacks MGS/rank-revealing SVD fallback.

## Comparative Assessment

Clean, readable 362-line research prototype that directly birthed `LOBPCGEigensolver.jl` and `diaglib`, but superseded for production use by `LOBPCGEigensolver.jl` (which adds GPU support, Duersch $P$-update, and `precondprep!`) and lacking `lobpcg.m` Rev. 4.19's generalized explicit-Gram, constraint, and postprocessing safeguards.

## Adoption Recommendations for `uLOBPCG`

Retain as historical provenance for shifted CholeskyQR + `normest(invR)` + `drop!` column replacement (which is mathematically safer than blind polar $UV^*$ when a column collapses to zero!), while using `trsm` instead of `inv(R)` and adding MGS/rank-revealing SVD fallback.

## References & PDFs

- Upstream source: [`antoine-levitt/LOBPCG/lobpcg.jl`](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl).
- Successor library: [`../lobpcgeigensolver_jl/README.md`](../lobpcgeigensolver_jl/README.md).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
