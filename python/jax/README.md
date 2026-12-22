# JAX (`jax.experimental.sparse.linalg.lobpcg_standard`)

*(Part of [`python/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`jax-ml/jax`](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py) audited at commit [`ee6cce56`](https://github.com/jax-ml/jax/commit/ee6cce56) (2026-05-07, 625 lines) |
| **Authors / Maintainers** | Vladimir Feinberg ([`@vlad17`](https://github.com/vlad17)), Jake VanderPlas ([`@jakevdp`](https://github.com/jakevdp)), Peter Hawkins ([`@hawkinsp`](https://github.com/hawkinsp)) |
| **License** | Apache-2.0 |
| **Primary Publication(s)** | J. Bradbury et al. (2018), *JAX: Composable Transformations of Python+NumPy Programs* |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: **Largest** $k$ eigenpairs of **standard ($B = I$) real** symmetric operators in `float32`/`float64` inside a static-shape `jax.lax.while_loop` ([L38–L139](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L38-L139), [L238](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L238)).
- **Trial Subspace & Operator Cost/Iter**: Fixed-width $3k$ array `XPR = [X, P, R]` initialized with deterministic block Householder orthogonal complement `P = _extend_basis(X, k)` ([L138–L139](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L138-L139), [L464–L512](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L464-L512)). **No $AX$ reuse**: each step makes **2 block $A$-calls** — `A(XPR)` of width $3k$ inside `_rayleigh_ritz_orth` ([L170](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L170), [L294](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L294)) and `A(X)` of width $k$ for residuals ([L199](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L199)), totaling **$4k$ equivalent vector applications/iter**.
- **Preconditioning, Residual, Stopping & Locking**: **No preconditioning** (`M` commented out as `TODO`, [L161–L163](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L161-L163)); **no locking** ([L203–L204](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L203-L204)). Residual $R = AX - X\operatorname{diag}(\theta)$ checked against `resid_norms < tol * (||AX||_2 + theta[:k]) * n * 10` ([L218–L222](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L218-L222)) — **bug**: omits `abs(theta[:k])`, breaking when eigenvalues are negative!
- **Orthogonalization & Basis Selection**: Projects $R$ orthogonal to $[X, P]$ via 2-pass CGS + 2-pass SVQB (`_project_out` / `_svqb`, [L166](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L166), [L310–L427](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L310-L427)), zeroing columns with post-orthogonalization norm $< 0.99$ (`U *= (normU >= 0.99)`, [L424](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L424)). Extracts orthogonal $P$ via QR of `Q[:k, k:].T` (Duersch Alg. 7 style, [L192–L196](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L192-L196)).
- **Gram Assembly & Rayleigh--Ritz**: Recomputes full explicit $3k \times 3k$ $S^T A S$ and solves standard dense `eigh` (`_rayleigh_ritz_orth`, `_eigh_ascending`, [L170](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L170), [L288–L308](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L288-L308)).
- **Stabilization, Restarts & Failure Recovery**: Zeroes near-dependent $R$ columns (`normU < 0.99`) inside fixed-width arrays; no drop-$P$ restart or `condestG` monitor.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix negative-spectrum stopping bug** ([L218](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L218)): Use `jnp.abs(theta[:k])` in `reltol = jnp.linalg.norm(AX, ord=2, axis=0) + jnp.abs(theta[:k])`.
- **Maintain cached $AX, AP$** to reduce operator cost from $4k$ to $k$ vector applications/iter, paired with condition-triggered refreshes.
- **Soft-mask converged columns inside static shapes** (zeroing converged residuals while keeping fixed-width arrays) and add final exact Rayleigh--Ritz postprocessing.

### Missing Functionality
- Preconditioning $T$ (noted as `TODO` at [L161–L163](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L161-L163)).
- Smallest-eigenvalue selection (`largest=False`), generalized pencils $B = B^* \succ 0$, complex Hermitian operators, and linear constraints $Y$.
- Optional FP64 Rayleigh--Ritz on FP32 inputs (noted as `TODO` at [L127](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py#L127)).

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python prototype**: Adopt JAX's **static-shape, branch-light masked execution option** (for XLA/JIT/CUDA-graph backends) and its deterministic **2-pass CGS + 2-pass SVQB** orthogonalizer option (with rank-threshold column zeroing).
- **Do not adopt**: Recomputing `A(XPR)` + `A(X)` ($4k$ matvecs/iter), omitting preconditioning/generalized $B$/smallest-eigenvalue selection, or `theta[:k]` without `abs()` in relative stopping.

## References & PDFs

- Upstream source: [`jax/experimental/sparse/linalg.py` (`ee6cce56`)](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
