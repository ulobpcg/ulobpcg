# PyTorch (`torch.lobpcg`)

*(Part of [`python/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`pytorch/pytorch`](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py) audited at commit [`ff41e4ae`](https://github.com/pytorch/pytorch/commit/ff41e4ae) (2026-07-29, 1,178 lines) |
| **Authors / Maintainers** | Pearu Peterson ([`@pearu`](https://github.com/pearu), initial `torch/_lobpcg.py` 2020-03-11) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | A. Paszke et al. (2019), *NeurIPS* 32, `arXiv:1912.01703` |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest or largest (`largest=True/False`) $k$ eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) **real** `float32`/`float64` symmetric pencils, with batched 3-D tensor support and custom reverse-mode differentiation (`LOBPCGAutogradFunction`, [L254–L310](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L254-L310)).
- **Trial Subspace & Operator Cost/Iter**: Maintains stacked basis $S = [X, P, W]$ (up to $3k$ columns) with **no recursive $AX$ or $BX$ updates**; every iteration calls `A` and `B` inside `_utils.qform(self.A, S_)` (width $\le 3k$) and again inside `update_residual()` (`A @ X`, `B @ X`, width $k$, [L782–L785](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L782-L785), [L886–L888](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L886-L888), [L926](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L926)), plus `B @ U` inside `_get_ortho` ([L1118–L1141](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L1118-L1141)) — costing **2 block $A$-calls ($\le 4k$ vector apps) and $\ge 2$ block $B$-calls per iteration**.
- **Preconditioning, Residual, Stopping & Locking**:
  - **Critical bug**: Default `method="ortho"` ([L904–L947](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L904-L947)) **never applies preconditioner `self.iK`**! `self.iK` is invoked only in `method="basic"` ([L882](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L882), [L899](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L899)).
  - **Step-0 bug**: `_update_ortho` at `istep == 0` assigns `_E, Z = _utils.symeig(M, largest)` ([L916](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L916)) without updating `self.E`, so `update_residual()` at [L918](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L918) computes $A X - 0$ instead of $A X - B X \Lambda$.
  - Stopping uses Duersch et al.'s backward-stable scale-invariant criterion $\|r_j\|_2 / (\|x_j\|_2 (\|A\| + |\theta_j|\|B\|)) < \text{tol}$ with **in-order hard locking** (`converged_count`, [L787–L817](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L787-L817)); raises `AssertionError` if `count < prev_count` ([L811–L815](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L811-L815)).
- **Orthogonalization & Basis Selection**:
  - `method="ortho"` (default): Applies `_get_ortho(R[:, nc:], S[:, :n+np])` ([L945](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L945), [L1073–L1165](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L1073-L1165)) using iterated $B$-projection + `_get_svqb`, with `ortho_use_drop = False` by default ([L652](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L652)) and swapped `tau_drop`/`tau_replace` ordering on `j == 0` vs `j >= 1` ([L1123–L1131](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L1123-L1131)). Extracts $P$ via Duersch's orthogonal complement `_utils.basis(Z[:n-nc, n-nc:].mT)` ([L933](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L933)).
  - `method="basic"`: No $W \perp_B X$ or $W/P$ orthonormalization; sets `P = mm(S_, mm(Ri, Z[:, n : 2*n - nc]))` (trailing Ritz vectors instead of $W C_W + P C_P$, [L891](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L891)).
- **Gram Assembly & Rayleigh--Ritz**: Always recomputes explicit $S^T A S$ (and $S^T B S$ in `basic` / step 0) via `_utils.qform`; reduces via diagonal-scaled Cholesky `_get_rayleigh_ritz_transform` ([L949–L985](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L949-L985)) and solves standard dense `_utils.symeig` ([L888](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L888), [L926](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L926)).
- **Stabilization, Restarts & Failure Recovery**: No steepest-descent drop-$P$ restart, no `condestG` monitor, no graceful non-PD recovery.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix preconditioner bug in `_update_ortho`**: Apply `self.iK` to `self.R` (step 0) and `self.R[:, nc:]` (step $> 0$) before `_get_ortho` ([L922](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L922), [L945](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L945)).
- **Fix step-0 eigenvalue assignment in `_update_ortho`**: Assign `self.E[:] = _E` at [L916](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L916) before calling `update_residual()`.
- **Fix $P$-extraction in `_update_basic`** ([L891](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L891)): Form $P$ from the $[W, P]$ coefficients of the Ritz vectors rather than the next $n - n_c$ eigenvectors `Z[:, n : 2*n - nc]`.
- **Fix `_get_ortho` drop/replace logic** ([L1123–L1131](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L1123-L1131)) to match Duersch Alg. 5 (`replace` first when `j == 0`, `drop` on subsequent passes, or enable `ortho_use_drop=True` safely).
- **Cache recursive $AX, BX, AP, BP$** to cut operator cost from $\le 4k$ down to $\le k$ vector applications per step, add drop-$P$ restart recovery, replace the hard `AssertionError` at [L811–L815](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py#L811-L815) with monotonic locking `max(prev_count, count)`, and add final exact Rayleigh--Ritz.

### Missing Functionality
- Complex Hermitian tensors (`complex64`, `complex128`).
- Linear constraints $Y$ (invariant and non-invariant).
- Explicit convergence status flag / residual history return (beyond custom `tracker` callbacks).
- Guard vectors (`k_check > k`) and `bestblockVectorX` tracking.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python prototype**: Adopt PyTorch's **backward-stable scale-invariant stopping option** (with monotonic `max(prev_count, count)` locking), **lightweight `tracker` iteration callback**, and **optional implicit/adjoint reverse-mode differentiation hook** on top of an Array API 1-block-call core.
- **Adopt in Octave/MATLAB prototype**: Optional backward-stable scale-invariant stopping criterion and optional in-order hard-locking mode.
- **Do not adopt**: Recomputing `A @ S` and `A @ X` every step ($4\times$ matvec cost), dropping `self.iK` in orthogonalized mode, throwing `AssertionError` on residual fluctuations, or omitting drop-$P$ recovery.

## References & PDFs

- Upstream source: [`torch/_lobpcg.py` (`ff41e4ae`)](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py).
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/paszke2019_pytorch_arxiv_1912.01703.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
