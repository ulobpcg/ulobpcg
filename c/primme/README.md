# PRIMME (`PRIMME_LOBPCG_OrthoBasis` & `_Window`)

> High-performance MPI+GPU C eigensolver realizing LOBPCG as a specialized preset of its orthonormal generalized-Davidson (`GD+k`) engine with windowed block-size decoupling and dynamic method switching.

*(Part of [`c/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`primme/primme`](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c) |
| **Audited Revision / Reference** | Audited at commit [`e5d75807`](https://github.com/primme/primme/commit/e5d75807) (2021-01-18, lines 275–276, 462–495) |
| **Key Authors / Maintainers** | Andreas Stathopoulos ([`@stathopoulos`](https://github.com/stathopoulos)), Eloy Romero ([`@eromero-vlc`](https://github.com/eromero-vlc)) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | A. Stathopoulos & J. R. McCombs, *PRIMME: PReconditioned Iterative MultiMethod Eigensolver*, *ACM TOMS* 37(2):21:1–21:30 (2010), DOI [`10.1145/1731022.1731031`](https://doi.org/10.1145/1731022.1731031); L. Wu, E. Romero, & A. Stathopoulos, *SIAM J. Sci. Comput.* 39(5):S248–S271 (2017), `arXiv:1607.01404` |

## Directory Structure

```text
primme/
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
| **Pencil & Precision** | Standard ($B = I$) Hermitian (and SVD via `PRIMME_SVDS`); real and complex `half`/`float`/`double` (recent PRIMME releases add mixed-precision matvec/ortho options). |
| **Operator Cost / Iter** | **1 block $A$-call** ($\le m$ single-vector apps) via orthonormal `GD(block, 3*block)+block` (`maxPrevRetain = block`, `RightX = 1`). |
| **Basis & Orthogonalization** | Full orthonormal `GD+k` subspace managed internally with iterated classical Gram--Schmidt / SVQB. |
| **Gram Assembly & Rayleigh--Ritz** | Explicit projected $V^* A V$ solved via standard dense Hermitian eigensolver (`syev`/`heev`); avoids generalized Rayleigh--Ritz. |
| **Locking & Stopping** | Hard locking + **windowed block-size decoupling** (`maxBlockSize < numEvals` via `PRIMME_LOBPCG_OrthoBasis_Window`); single-vector interior safeguard (`maxBasisSize = 4, minRestartSize = 2`, lines 477–483). |
| **Failure Recovery & Restarts** | Managed by the `GD+k` restart engine; supports runtime `PRIMME_DYNAMIC` switching to wider `GD+k`/JDQMR when LOBPCG stalls (line 495). |
| **Constraints $Y$ & Final Exact RR** | Invariant deflation vectors (`initSize` locked constraints) only; **No** final exact Rayleigh--Ritz postprocessing. |
| **Parallelism & API** | MPI, OpenMP, CUDA, HIP/MAGMA; C, Fortran, Python, MATLAB, R bindings. |

## Verified Findings & Notable Limitations

- Configuring `GD(block, 3*block)+block` mathematically recovers orthonormal LOBPCG while preserving 1 block $A$-call/iter and decoupling block width from total requested eigenpairs.
- Generalized pencils $B \neq I$ are not natively supported in PRIMME's core symmetric eigensolver (requires Cholesky transformation or shift-invert).
- Lacks sticky FP32 explicit-Gram controls, non-invariant constraints $Y$, and final exact Rayleigh--Ritz verification.

## Comparative Assessment

Unifies LOBPCG with wider restarted Davidson (`GD+k`) and Jacobi--Davidson under one battle-tested MPI/GPU library at 1 $A$-call/iter, but adds structural Davidson overhead, omits native $B \neq I$ and non-invariant $Y$, and lacks final exact Rayleigh--Ritz.

## Adoption Recommendations for `uLOBPCG`

Adopt PRIMME's **windowed block-size decoupling** (`maxBlockSize < numEvals` with `maxPrevRetain = maxBlockSize`) to bound memory and $O(m^3)$ RR cost for large `numEvals`, plus an optional **subspace-width parameter** ($k \ge 3$ blocks) seamlessly generalizing 3-block LOBPCG to `GD+k` when extra memory is available.

## References & PDFs

- Upstream source: [`src/eigs/primme_interface.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c#L462-L495).
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/wu2017_primme_svds_arxiv_1607.01404.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
