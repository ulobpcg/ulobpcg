# NVIDIA `nvGRAPH` / Legacy RAPIDS `cuGraph` (`lobpcg_simplified`)

*(Part of [`cuda/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`rapidsai/cugraph`](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu) audited directly at commit [`63c41109`](https://github.com/rapidsai/cugraph/commit/63c41109) (2019-05-28, `cpp/src/nvgraph/lobpcg.cu`, 983 lines; later deleted from `cugraph` in `bc08c673`, 2020-04-21) |
| **Authors / Maintainers** | Maxim Naumov (no verified active personal GitHub handle), Timothy Moon, Alex Fender ([`@afender`](https://github.com/afender)) |
| **License** | Apache-2.0 (`cuGraph` historical commit); NVIDIA Technical Report NVR-2016-001 |
| **Primary Publication(s)** | M. Naumov & T. Moon (2016), *Parallel Spectral Graph Partitioning*, NVIDIA Tech. Report NVR-2016-001 (Alg. 2, pp. 11–14) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $k$ eigenpairs of **positive semidefinite** real symmetric standard ($L x = \lambda x$) and diagonal-mass generalized ($L x = \lambda D x$ via compile-time flag `use_normalized_laplacian`, [L290](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L290), [L470](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L470), [L618](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L618)) graph Laplacians; templated `float` and `double` (`sp = sizeof == 4`).
- **Trial Subspace & Operator Cost/Iter**: Contiguous stacked 3-block $Y = [X, R, P]$ ($Q = [BX, BR, BP]$, $Z = [AX, AR, AP]$, width `sz = 2k` or `3k`) with recursive $X, BX, AX, P, BP, AP$ GEMM updates ([L819–L861](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L819-L861)). Costs **1 block $L$-SpMM** (`L->mm(k, ..., R, ..., AR)`, [L752](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L752)) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Optional preconditioner `M` (applied to $R$ before orthogonalization); **no locking** (all $k$ columns stay contiguous in GPU memory). **Stopping bug**: checks convergence **only on the last column** `h_nrmR[k-1] < tol` (checked every 2nd step when `use_throttle` is enabled, [L569–L592](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L569-L592)), silently ignoring unconverged leading columns $0 \dots k-2$!
- **Orthogonalization & Basis Selection**: Optional compile-time $W \perp_B X$ (`use_R_orthogonalization`, [L291](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L291), [L605–L615](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L605-L615)) + single-pass $B$-CholeskyQR (`cusolverXpotrf` + `cublasXtrsm`) on $R$ ([L637–L648](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L637-L648)) and $P$ ([L877–L888](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L877-L888)), without checking `potrf` `devInfo`.
- **Gram Assembly & Rayleigh--Ritz**: Always computes **explicit** $G = Y^T B Y$ ([L659](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L659)) and $H = Y^T A Y$ ([L759](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L759)), reduces $H \gets S^{-T} H S^{-1}$ via `cusolverXpotrf` + two `cublasXtrsm` ([L774–L783](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L774-L783)), and **solves the reduced eigenproblem via SVD `cusolverXgesvd`** + descending-to-ascending reversal ([L800–L801](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L800-L801)) — **valid ONLY for PSD $A \succeq 0$** (breaks on indefinite/negative eigenvalues!). Furthermore, computing `kappa` via `cusolverXgesvd(G)` ([L686](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L686)) destroys $G$, forcing a **second** full $O(n\,\mathrm{sz}^2)$ `cublasXgemm` `G = Y'*Q` every step ([L745](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L745))!
- **Stabilization, Restarts & Failure Recovery**: Notably introduces a precision-scaled `max_kappa = (sp) ? 4 : 8` ([L287](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L287), predating `lobpcg.m` Rev. 4.19) with `lobpcg.m` Rev. 4.13 moving-average drop-$P$ restart (`sz = k2` when `(kappa/kappa_average > 2 && kappa > 2) || kappa > max_kappa`, [L707–L709](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L707-L709)). Does not check Cholesky `devInfo` for graceful fallback.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no constraints $Y$; explicitly comments at [L900–L902](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L900-L902) that MATLAB's final Rayleigh--Ritz section was omitted).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Replace `cusolverXgesvd` in Rayleigh--Ritz ([L800](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L800)) with a symmetric eigensolver (`cusolverDnXsyevd`)** so indefinite/negative spectra are handled correctly.
- **Stop recomputing `G = Y'*Q` twice per step** ([L659](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L659), [L745](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L745)): copy the tiny $\mathrm{sz} \times \mathrm{sz}$ matrix $G$ before computing its condition number rather than repeating the $O(n\,\mathrm{sz}^2)$ GEMM.
- **Check convergence across ALL $k$ columns** (`max_j h_nrmR[j] < tol`, not just `h_nrmR[k-1]`, [L574–L589](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu#L574-L589)), enable `use_R_orthogonalization` unconditionally, check `cusolverXpotrf` `devInfo`, and add final exact Rayleigh--Ritz.

### Missing Functionality
- General SPD mass operator $B$ (beyond diagonal normalized Laplacian), complex Hermitian support, linear constraints $Y$, and soft/hard locking for large $k$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python (GPU Array API) & Octave/MATLAB prototypes**: Adopt the **contiguous no-compaction option** for small GPU blocks ($m \le 32$), the **precision-scaled `max_kappa` threshold** (already generalized in `lobpcg.m` Rev. 4.19's `condScale`), and **explicit Cholesky RR reduction (`potrf` + `trsm` + `syevd`)**.
- **Do not adopt**: Using SVD (`gesvd`) in place of symmetric eigensolvers for Rayleigh--Ritz, destroying $G$ and repeating `Y'*Q`, checking only column $k-1$ for stopping, or omitting final exact Rayleigh--Ritz.

## References & PDFs

- Archived upstream source: [`cpp/src/nvgraph/lobpcg.cu` (`63c41109`)](https://github.com/rapidsai/cugraph/blob/63c41109/cpp/src/nvgraph/lobpcg.cu).
- Local reference PDF (git-ignored technical report): `pdfs/local_pdfs/naumov2016_nvgraph_spectral_nvr2016001.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
