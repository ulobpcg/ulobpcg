# `scikit-learn` + `PyAMG` Spectral Embedding Driver

*(Part of [`python/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`scikit-learn/scikit-learn`](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L325-L470) audited at commit [`3426b1c6`](https://github.com/scikit-learn/scikit-learn/commit/3426b1c6) (2026-12-20, lines 325–470); [`pyamg/pyamg`](https://github.com/pyamg/pyamg) audited at [`d2afa8f2`](https://github.com/pyamg/pyamg/commit/d2afa8f2) (verified PyAMG supplies only the AMG preconditioner, no LOBPCG solver) |
| **Authors / Maintainers** | scikit-learn developers; PyAMG maintainers Luke Olson ([`@lukeolson`](https://github.com/lukeolson)), Jacob Schroder ([`@jbschroder`](https://github.com/jbschroder)) |
| **License** | BSD-3-Clause (`scikit-learn`), MIT (`pyamg`) |
| **Primary Publication(s)** | F. Pedregosa et al. (2011), *JMLR* 12:2825–2830, `arXiv:1201.0490`; N. Bell, L. N. Olson, & J. B. Schroder (2022), *JOSS* 7(72):4142, DOI [`10.21105/joss.04142`](https://doi.org/10.21105/joss.04142) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest `n_components + 1` eigenpairs of a standard ($B = I$) real symmetric graph Laplacian (`float32`/`float64`, `largest=False`) by delegating directly to `scipy.sparse.linalg.lobpcg` ([L423](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L423), [L456–L458](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L456-L458)).
- **Trial Subspace & Operator Cost/Iter**: Inherits SciPy's 3-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ at **1 block $A$-call ($\le m$ vectors/iter)** plus 1 PyAMG smoothed-aggregation V-cycle per active column when `eigen_solver="amg"`.
- **Preconditioning, Residual, Stopping & Locking**: Regularizes the singular graph Laplacian via a diagonal shift $+10^{-5} I$ solely while building PyAMG's `smoothed_aggregation_solver`, then unshifts (`laplacian -= diag_shift`) before invoking `lobpcg(..., M=ml.aspreconditioner())` ([L403–L416](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L403-L416)). Uses `maxiter=2000` for unpreconditioned `lobpcg` ([L456–L458](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L456-L458)), default `maxiter=20` for `amg` ([L423](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L423)), and `tol=None` when `eigen_tol="auto"`.
- **Orthogonalization, Gram Assembly & Rayleigh--Ritz**: Delegated to `scipy.sparse.linalg.lobpcg` (see [`../scipy/README.md`](../scipy/README.md)); bypasses LOBPCG to ARPACK when `amg` and $n < 5m$ ([L325–L336](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L325-L336)) or to dense `scipy.linalg.eigh` when `lobpcg` and $n < 5m + 1$ ([L435–L440](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L435-L440)).
- **Stabilization, Restarts & Failure Recovery**: Falls back from ARPACK `RuntimeError` to `lobpcg` ([L378–L384](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L378-L384)); otherwise inherits SciPy's recovery.
- **Linear Constraints $Y$ & Final Postprocessing**: Does **not** pass the known trivial nullspace vector `dd` via SciPy's constraint argument `Y`; instead seeds `X[:, 0] = dd.ravel()` and requests `n_components + 1` columns ([L418–L420](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L418-L420), [L450–L454](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L450-L454)). Inherits SciPy's final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Deflate the known trivial eigenvector `dd` via `Y=dd[:, None]`** when `drop_first=True` (and the graph is connected) instead of seeding `X[:, 0] = dd` and solving for `n_components + 1` vectors ([L418–L423](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L418-L423), [L450–L458](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L450-L458)), eliminating nullspace contamination and saving a block column.
- **Raise `maxiter` on the `eigen_solver="amg"` call** ([L423](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L423)), which currently relies on SciPy's tiny default `maxiter=20`.
- **Scale the $+10^{-5} I$ AMG shift relative to `diag(laplacian)`** when unnormalized Laplacians have large degree scale, and inspect LOBPCG convergence rather than discarding returned eigenvalues (`_, diffusion_map`).

### Missing Functionality
- Support for generalized unnormalized Laplacian pencils $L u = \lambda D u$ directly via `B=D` without explicit $D^{-1/2} L D^{-1/2}$ similarity scaling.
- Deterministic RNG passing into PyAMG aggregation (`pyamg#139` global seed caveat noted at [L205–L210](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L205-L210)).

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Include the **shift-for-preconditioner-construction-only pattern** ($L + \sigma I$ for AMG setup, unshifted $L$ for LOBPCG) and exact nullspace deflation via `Y` in `uLOBPCG` graph-Laplacian benchmarks and examples.
- **Do not adopt**: Leaving SciPy's `maxiter=20` default on AMG-preconditioned calls or seeding a known exact nullspace vector into `X[:, 0]` instead of deflating it via `Y`.

## References & PDFs

- Upstream source: [`sklearn/manifold/_spectral_embedding.py` (`3426b1c6`)](https://github.com/scikit-learn/scikit-learn/blob/3426b1c6/sklearn/manifold/_spectral_embedding.py#L325-L470).
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/pedregosa2011_sklearn_arxiv_1201.0490.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
