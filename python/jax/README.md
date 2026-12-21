# JAX (`jax.experimental.sparse.linalg.lobpcg_standard`)

> Static-shape, XLA-compilable functional LOBPCG solver for standard ($B = I$) largest-eigenvalue problems on CPUs, GPUs, and TPUs using branch-light `lax.while_loop` and aggressive two-pass CGS + SVQB orthogonalization.

*(Part of [`python/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`jax-ml/jax`](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py) |
| **Audited Revision / Reference** | Audited at commit [`ee6cce56`](https://github.com/jax-ml/jax/commit/ee6cce56) (2026-05-07, lines 38–101, 164–223, 310–457) |
| **Key Authors / Maintainers** | Vladimir Feinberg ([`@vlad17`](https://github.com/vlad17), initial PR #3112), Jake VanderPlas ([`@jakevdp`](https://github.com/jakevdp)), Peter Hawkins ([`@hawkinsp`](https://github.com/hawkinsp)) |
| **License** | Apache-2.0 |
| **Primary Publication(s)** | J. Bradbury et al., *JAX: Composable Transformations of Python+NumPy Programs* (2018) |

## Directory Structure

```text
jax/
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
| **Pencil & Precision** | **Standard ($B = I$) largest eigenvalues only**; real `float32`/`float64` on XLA CPU/GPU/TPU. |
| **Operator Cost / Iter** | **2 block $A$-calls** (`A(XPR)` width $\le 3m$ + `A(X)` width $m$, totaling **$\le 4m$ equivalent vector apps**) — no $AX$ reuse. |
| **Basis & Orthogonalization** | Always-orthonormal static-shape basis via 2-pass CGS + 2-pass SVQB + strict column norm drop ($< 0.99$) + QR for $P$ (lines 310–432). |
| **Gram Assembly & Rayleigh--Ritz** | Full explicit $S^* A S$ recomputed every iteration; dense `eigh`. |
| **Locking & Stopping** | **No locking** (uses static-shape truncation inside `lax.while_loop` to satisfy XLA fixed-shape constraints); residual norm stopping. |
| **Failure Recovery & Restarts** | Drops nearly collinear basis columns whose norm after orthogonalization falls below $0.99$ (replacing with zeros inside fixed-width arrays); no drop-$P$ restart or refresh. |
| **Constraints $Y$ & Final Exact RR** | **None** (no preconditioning $T$, no $B \neq I$, no constraints $Y$); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Pure functional XLA-jitted `lax.while_loop` executing cleanly on multi-device GPU/TPU backends without dynamic slicing. |

## Verified Findings & Notable Limitations

- Strict static-shape execution avoids XLA recompilation and dynamic allocation overhead, and 2-pass CGS + 2-pass SVQB yields well-conditioned bases.
- Omitting preconditioning $T$, generalized pencils $B \neq I$, smallest-eigenvalue targeting (except by negating $A$), constraints $Y$, locking, and $AX$ reuse severely limits applicability to stiff PDE or sparse scientific eigenproblems.

## Comparative Assessment

Strong on XLA-compiled TPU/GPU ML workloads requiring static shapes and functional purity, but far narrower in mathematical scope and $3\text{--}4\times$ higher in operator count per step than production SciPy and `lobpcg.m`.

## Adoption Recommendations for `uLOBPCG`

Adopt an optional **static-shape, allocation-free execution mode** (masking/padding inactive columns in place rather than dynamically slicing) for JIT/XLA/CUDA-graph targets, plus JAX's deterministic 2-pass CGS + SVQB as a branch-light orthogonalizer option. Do **not** abandon preconditioning, $AX$ reuse, generalized pencils, or locking.

## References & PDFs

- Upstream source: [`jax/experimental/sparse/linalg.py`](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
