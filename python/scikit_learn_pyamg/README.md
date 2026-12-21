# `scikit-learn` + `PyAMG` Spectral Embedding Pipeline

> High-impact downstream consumer integrating `scipy.sparse.linalg.lobpcg` with PyAMG's smoothed-aggregation algebraic multigrid preconditioner for large-scale spectral clustering and manifold embedding.

*(Part of [`python/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`scikit-learn/scikit-learn`](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py) & [`pyamg/pyamg`](https://github.com/pyamg/pyamg) |
| **Audited Revision / Reference** | Audited `sklearn/manifold/_spectral_embedding.py` at commit [`3426b1c6`](https://github.com/scikit-learn/scikit-learn/commit/3426b1c6) (2026-12-20, lines 13, 146, 192–221, 326–440) and `pyamg/pyamg` at [`d2afa8f2`](https://github.com/pyamg/pyamg/commit/d2afa8f2) (2026-11-12; verified PyAMG itself has no native LOBPCG solver) |
| **Key Authors / Maintainers** | scikit-learn developers; PyAMG maintainers Luke Olson ([`@lukeolson`](https://github.com/lukeolson)), Jacob Schroder ([`@jbschroder`](https://github.com/jbschroder)) |
| **License** | BSD-3-Clause (`scikit-learn`), MIT (`pyamg`) |
| **Primary Publication(s)** | F. Pedregosa et al., *Scikit-learn: Machine Learning in Python*, *JMLR* 12:2825–2830 (2011), `arXiv:1201.0490`; N. Bell, L. N. Olson, & J. B. Schroder, *PyAMG: Algebraic Multigrid Solvers in Python*, *JOSS* 7(72):4142 (2022), DOI [`10.21105/joss.04142`](https://doi.org/10.21105/joss.04142) |

## Directory Structure

```text
scikit_learn_pyamg/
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
| **Pencil & Precision** | Standard symmetric graph Laplacian ($B = I$, normalized or unnormalized); `float32`/`float64` CSR sparse matrices. |
| **Operator Cost / Iter** | Delegates to `scipy.sparse.linalg.lobpcg` (**1 block $A$-call, $\le m$ vecs/iter**) plus 1 PyAMG smoothed-aggregation V-cycle per active column. |
| **Basis & Orthogonalization** | Inherited from `scipy.sparse.linalg.lobpcg` ($W \perp X$ + 1-pass CholeskyQR). |
| **Gram Assembly & Rayleigh--Ritz** | Inherited from `scipy.sparse.linalg.lobpcg`; short-circuits small graphs ($n < 5m + 1$) directly to dense `scipy.linalg.eigh` (lines 326–339, 434–440) or ARPACK. |
| **Locking & Stopping** | Inherited from SciPy; defaults `eigen_tol="auto"` → `tol=None` (SciPy heuristic). |
| **Failure Recovery & Restarts** | Regularizes singular graph Laplacian via diagonal shift $+10^{-5} I$ solely while constructing PyAMG's `smoothed_aggregation_solver`, then unshifts before calling `lobpcg` (lines 404–420); ARPACK `RuntimeError` falls back to LOBPCG (lines 378–390). |
| **Constraints $Y$ & Final Exact RR** | Does **not** pass the known constant/degree nullspace vector $d$ as a constraint $Y$; instead seeds column 0 of $X$ with `dd` (`X[:, 0] = dd.ravel()`, line 424) and computes $m + 1$ eigenpairs. Inherits SciPy's final exact RR. |
| **Parallelism & API** | Exposed via `SpectralClustering(eigen_solver='amg'|'lobpcg')` and `SpectralEmbedding`. |

## Verified Findings & Notable Limitations

- Shifts the singular graph Laplacian by $+10^{-5} I$ for PyAMG hierarchy construction (preventing singular-matrix AMG breakdown, citing Knyazev's recommendation) and immediately removes the shift before calling `lobpcg`.
- Explicitly warns about `pyamg#139` global `np.random.seed` non-determinism when `eigen_solver='amg'` (lines 205–210).
- Seeding the known trivial eigenvector `dd` into `X[:, 0]` instead of deflating it via `Y=dd` wastes a block slot (and misses exact deflation when `drop_first=True`).

## Comparative Assessment

Represents one of the largest real-world user bases of LOBPCG in data science. Demonstrates both the power of pairing LOBPCG with AMG preconditioning and practical workarounds needed around singular Laplacians, small-graph thresholds, and reproducible seeding.

## Adoption Recommendations for `uLOBPCG`

Adopt the **singular-Laplacian shift-for-preconditioner-only pattern** and **automatic dense fallback threshold** in `uLOBPCG` graph-Laplacian tutorials/drivers, and demonstrate exact deflation of the known trivial graph-Laplacian eigenvector via `Y` (saving a block column and preventing nullspace leakage).

## References & PDFs

- Upstream source: [`sklearn/manifold/_spectral_embedding.py`](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L326-L440).
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/pedregosa2011_sklearn_arxiv_1201.0490.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
