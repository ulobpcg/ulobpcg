# Netgen / NGSolve (`ngsolve.solvers.LOBPCG`)

> Compact Python LOBPCG driver layered directly over NGSolve's C++ `MultiVector` finite-element operators (`mata`, `matm`, `pre`), using the classic $[X^{(i)}, X^{(i-1)}, W^{(i)}]$ trial space with full $M$-Gram--Schmidt orthogonalization and `scipy.linalg.eigh`.

*(Part of [`python/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`NGSolve/ngsolve`](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py) (`python/eigenvalues.py` lines 129–182; see also `docs/i-tutorials/unit-2.2-eigenvalues/pinvit.ipynb`) |
| **Audited Revision / Reference** | Audited at commit [`b508c813`](https://github.com/NGSolve/ngsolve/commit/b508c813) (2026-12-18, `python/eigenvalues.py` lines 129–182) |
| **Key Authors / Maintainers** | Joachim Schöberl ([`@JSchoeberl`](https://github.com/JSchoeberl)) and NGSolve developers |
| **License** | LGPL-2.1 |
| **Primary Publication(s)** | J. Schöberl, *C++11 Implementation of Finite Elements in NGSolve*, ASC Report 30/2014, TU Wien (2014) |

## Directory Structure

```text
ngsolve/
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
| **Pencil & Precision** | Generalized ($A x = \lambda M x$, $M \succ 0$) with preconditioner `pre`; real or complex `double` via NGSolve C++ `BaseMatrix`/`MultiVector` + `scipy.linalg.eigh`. |
| **Operator Cost / Iter** | **2 block $A$-calls and 2 block $M$-calls per iteration** (`mata * vecs[0:num]` width $m$ for residual + `mata * vecs` width $3m$ for explicit Gram, totaling **$4m$ $A$-apps and $4m$ $M$-apps per step**). |
| **Basis & Orthogonalization** | Uses **$[X^{(i)}, X^{(i-1)}, W^{(i)}]$** directly (`vecs[num:2*num] = vecs[0:num]` at line 172) rather than $[X^{(i)}, W^{(i)}, P^{(i)}]$, orthogonalizing all $3m$ vectors jointly every step via C++ `vecs.Orthogonalize(matm)` ($M$-Gram--Schmidt, line 159). |
| **Gram Assembly & Rayleigh--Ritz** | Full explicit $3m \times 3m$ `asmall = InnerProduct(vecs, mata * vecs)` and `msmall = InnerProduct(vecs, matm * vecs)` solved via `scipy.linalg.eigh(a=asmall, b=msmall)` (lines 161–164). |
| **Locking & Stopping** | **No residual stopping criterion and no locking**: executes a fixed `for i in range(maxit):` loop (line 154) and returns `(lams, uvecs)`. |
| **Failure Recovery & Restarts** | **None** (no drop-$P$/drop-$X^{(i-1)}$ restart, no `LinAlgError` handling, no condition monitor). |
| **Constraints $Y$ & Final Exact RR** | **None** (no explicit constraints $Y$ parameter; Dirichlet/nullspace projections must be baked into `pre`); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Python front-end invoking shared-memory/MPI C++ NGSolve `MultiVector` operators; supports `largest=False/True` and custom `initial`. |

## Verified Findings & Notable Limitations

- Direct source audit of `python/eigenvalues.py` lines 129–182 reveals this is a compact educational/FEM helper rather than a hardened production solver: it runs for a fixed `maxit` with **no residual tolerance check** and **no soft/hard locking**.
- Storing $X^{(i-1)}$ directly instead of $P^{(i)} = X^{(i)} - X^{(i-1)}$ (lines 172, 179) makes `vecs[0:2*num]` progressively collinear as $X^{(i)}$ converges, relying entirely on `vecs.Orthogonalize(matm)` to prevent `scipy.linalg.eigh` failure.
- Recomputing `mata * vecs` and `matm * vecs` over all $3m$ vectors plus residual matvecs incurs $4\times$ the operator applications of one-block-call LOBPCG.

## Comparative Assessment

Cleanly demonstrates how few lines of Python suffice to drive C++ FEM `MultiVector` operators in generalized eigenproblems, but incurs $4\times$ operator cost per step, lacks a stopping criterion, locking, constraints, and failure recovery, and uses the collinear $[X^{(i)}, X^{(i-1)}, W^{(i)}]$ basis instead of $[X^{(i)}, W^{(i)}, P^{(i)}]$.

## Adoption Recommendations for `uLOBPCG`

Adopt NGSolve's ergonomic **C++ `MultiVector` operator interoperability** pattern for Python-wrapped FEM ecosystems, but **never** use $[X^{(i)}, X^{(i-1)}, W^{(i)}]$ without $P$-extraction, fixed-iteration loops without residual checks, or $4m$-matvec Gram recomputation.

## References & PDFs

- Upstream source: [`python/eigenvalues.py`](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L129-L182) and [`pinvit.ipynb`](https://github.com/NGSolve/ngsolve/blob/b508c813/docs/i-tutorials/unit-2.2-eigenvalues/pinvit.ipynb).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
