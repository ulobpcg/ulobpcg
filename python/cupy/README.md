# CuPy (`cupyx.scipy.sparse.linalg.lobpcg`)

*(Part of [`python/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`cupy/cupy`](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py) audited at commit [`216394dc`](https://github.com/cupy/cupy/commit/216394dc) (2025-06-05, 676 lines) |
| **Authors / Maintainers** | [`@venkywonka`](https://github.com/venkywonka), Masayuki Takagi ([`@takagi`](https://github.com/takagi)), Kenichi Maehashi ([`@kmaehashi`](https://github.com/kmaehashi)) |
| **License** | MIT |
| **Primary Publication(s)** | R. Okuta et al. (2017), *NeurIPS Workshop on LearningSys* |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest or largest (`largest=True/False`) $m$ eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) pencils on GPU (`float32`/`float64`; complex path broken by missing `.conj()` in `_b_orthonormalize` and `_eigh`, [L136](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L136), [L178](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L178)). Small-$n$ dense fallback via `_eigh` ([L295–L315](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L295-L315)).
- **Trial Subspace & Operator Cost/Iter**: Three-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ modeled on SciPy 1.4.0 with recursive $AX, BX$ updates ([L585–L645](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L585-L645)). Costs **1 block $A$-call** ([L447](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L447)) and **1 block $B$-call** ([L127](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L127), [L444](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L444)) of width $|\mathcal{I}| \le m$ per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Recursive residual $R = \widehat{AX} - \widehat{BX}\operatorname{diag}(\lambda)$ ([L381–L386](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L381-L386)), monotonic out-of-order soft locking ([L394–L396](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L394-L396)), preconditioner `M` applied to active residuals ([L422](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L422)). Default tolerance hardcodes `cupy.sqrt(1e-15) * n` even for `float32` ([L317–L318](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L317-L318)); `while iterationNumber < maxiter` starting at `-1` runs `maxiter + 1` steps ([L375–L379](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L375-L379)).
- **Orthogonalization & Basis Selection**: Explicit $W_{\mathcal{I}} \perp_B X$ ([L431–L441](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L431-L441)) + single-pass $B$-CholeskyQR (`_b_orthonormalize`, [L120–L151](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L120-L151)). **Bugs**: normalizes columns by `blockVectorV.max(axis=0) + eps` (missing `abs()`, breaking non-positive columns, [L122–L123](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L122-L123)); computes `linalg.inv(VBV.T)` instead of conjugate triangular solve ([L136](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L136)); never checks `activeBlockVectorR is None` before calling `A(activeBlockVectorR)` ([L444–L447](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L444-L447)).
- **Gram Assembly & Rayleigh--Ritz**: Sticky explicit-Gram switch on `float32` only (omits `complex64`, [L469–L480](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L469-L480)); SciPy-style mixed off-diagonal Gram blocks ([L490–L525](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L490-L525)); generalized Rayleigh--Ritz via manual `_eigh` using `linalg.inv(R)` and `linalg.inv(R.T)` (missing `.conj()` and `trsm`, [L167–L182](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L167-L182)).
- **Stabilization, Restarts & Failure Recovery**: Single drop-$P$ retry on `LinAlgError`; lacks graceful exit, `restartControl`, `condestG`, and `bestblockVectorX` tracking.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant linear constraints $Y$ via dense `linalg.solve(YBY, YBV)` ([L111–L117](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L111-L117), [L321–L339](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L321-L339)); **no** final exact Rayleigh--Ritz (marked `# Future work:`, [L655–L661](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L655-L661)).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix `_b_orthonormalize` and `_eigh` critical bugs**: Use `cupy.abs(blockVectorV).max(axis=0)` ([L122](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L122)), replace `linalg.inv(VBV.T)` / `linalg.inv(R)` / `linalg.inv(R.T)` ([L136](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L136), [L177–L178](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L177-L178)) with conjugate triangular solves (`solve_triangular`), and guard `activeBlockVectorR is None` before `A(activeBlockVectorR)` ([L445–L447](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L445-L447)).
- **Fix precision/iteration logic**: Use `cupy.finfo(X.dtype).eps` in default tolerance ([L318](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L318)), handle `complex64` and eigenvalue scaling in explicit-Gram switching ([L469–L480](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L469-L480)), and fix the `maxiter + 1` loop bound ([L378](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L378)).
- **Modernize stabilization to match `lobpcg.m` Rev. 4.19 / SciPy 1.18**: Add consistent off-diagonal Gram assembly, precision-scaled capped `condestG`, `bestblockVectorX` tracking, graceful exit, and final exact Rayleigh--Ritz (implementing [L655–L661](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py#L655-L661)).

### Missing Functionality
- Unified non-$(A,B)$-invariant linear constraints $Y$ and Cholesky-factored constraint solves (`cho_factor`/`cho_solve`).
- Complex Hermitian support (`complex64`, `complex128`) with full verification tests.
- Explicit convergence status flag and `tol = 0` forced-iteration support.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python prototype**: Target GPU execution directly from a single **Python Array API** `uLOBPCG` core (running on NumPy, CuPy, PyTorch, JAX) using 1-block-call updates and triangular solves (`solve_triangular`) so CuPy never drifts years behind CPU stabilization.
- **Do not adopt**: Explicit `linalg.inv` on Cholesky factors, unguarded `max(axis=0)` column scaling, hardcoded `1e-15` tolerances, or omitting final exact Rayleigh--Ritz.

## References & PDFs

- Upstream source: [`cupyx/scipy/sparse/linalg/_lobpcg.py` (`216394dc`)](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
