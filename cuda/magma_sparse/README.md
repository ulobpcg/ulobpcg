# MAGMA-Sparse (`magma_{s,d,c,z}lobpcg`)

*(Part of [`cuda/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`icl-utk-edu/magma`](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp) audited at commit [`c5bb5ce1`](https://github.com/icl-utk-edu/magma/commit/c5bb5ce1) (2026-12-17, `sparse/src/zlobpcg.cpp` 654 lines) |
| **Authors / Maintainers** | Hartwig Anzt ([`@hartwiganzt`](https://github.com/hartwiganzt)), Stanimire Tomov ([`@stomov`](https://github.com/stomov)), Mark Gates ([`@mgates3`](https://github.com/mgates3)), Jack Dongarra |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | H. Anzt, S. Tomov, & J. Dongarra (2015), *Proc. HPC '15* (SCS, ISBN `978-1-51080-101-1`) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $n$ eigenpairs of **standard ($B = I$) Hermitian** matrices; real and complex `float`/`double` generated from `zlobpcg.cpp` (`slobpcg`, `dlobpcg`, `clobpcg`, `zlobpcg`).
- **Trial Subspace & Operator Cost/Iter**: Three-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ with recursive `blockAX`, `blockAP` updates. Costs **1 block $A$-call** ($\le n$ vector apps) per step via blocked GPU SpMM `magma_z_bspmv_tuned` ([L80](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L80), [L301](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L301)).
- **Preconditioning, Residual, Stopping & Locking**: Left/right GPU preconditioning (`applyprecond_left`/`right`, [L279–L280](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L279-L280)); out-of-order GPU soft locking via `magma_zcompact` ([L263–L264](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L263-L264)). **Premature stopping bug**: exits the loop as soon as column 0 satisfies `residualNorms(0, iter) < r0` ([L496–L505](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L496-L505)), even when columns $1 \dots n-1$ remain unconverged!
- **Orthogonalization & Basis Selection**: Explicit $W \perp X$ **only when `precond_par->solver != Magma_NONE`** ([L283–L288](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L283-L288)); explicit $P \perp [X, W]$ ([L311–L320](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L311-L320)); GPU QR `magma_zgegqr_gpu(ikind=3)` on $W$ and $P$ ([L292](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L292), [L323](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L323)). **Critical `PRECISION_s` bug**: `#if defined(PRECISION_s)` executes `SWAP(blockX, dwork)` before re-orthogonalizing `blockR`/`blockP` ([L293–L296](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L293-L296), [L324–L327](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L324-L327)) and **never swaps back**, corrupting `blockX`!
- **Gram Assembly & Rayleigh--Ritz**: Always uses **implicit diagonal blocks** (`gramB` initialized to $I$ at [L366](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L366); `X'AX` commented out at L410–L415). Copies $G_B$ to host CPU for `lapackf77_zheev` (`condestG`, [L378–L387](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L378-L387)), then copies `gramB` to host a second time and solves generalized RR via host `lapackf77_zhegvd` ([L432–L438](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L432-L438)).
- **Stabilization, Restarts & Failure Recovery**: Uses `lobpcg.m` Rev. 4.13's `condestG` drop-$P$ restart (`(condestG/condestGmean > 2 && condestG > 2) || condestG > 8`, unscaled for `float`, [L387–L391](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L387-L391)); **moving-average indexing bug** averages `condestGhistory[0 .. iterationNumber-iter]` starting at uninitialized index `0` instead of `iter` ([L345–L349](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L345-L349)). No sticky explicit-Gram switch.
- **Linear Constraints $Y$ & Final Postprocessing**: **No** linear constraints $Y$. **Yes — performs final exact Rayleigh--Ritz** (`magma_z_bspmv_tuned` + `magma_zheevd_gpu`, [L545–L575](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L545-L575), the only audited GPU library doing so), but unconditionally writes a hardcoded `"residualNorms"` file to disk ([L576–L599](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L576-L599)).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix the three verified bugs**: (1) remove the broken `SWAP(blockX, dwork)` in `PRECISION_s` ([L295](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L295), [L326](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L326)); (2) fix the `condestGmean` loop bounds to `for (i = iter; i <= iterationNumber; i++)` ([L346–L349](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L346-L349)); (3) stop only when `cBlockSize == 0` (all eigenpairs converged), not solely on `residualNorms(0, iter)` ([L496–L505](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L496-L505)).
- **Always apply $W \perp X$** even when `precond_par->solver == Magma_NONE` ([L283](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp#L283)), add **sticky scale-aware explicit Gram switching** and **precision-scaled capped `condestG`** thresholds for `slobpcg`/`clobpcg`, and remove hardcoded `"residualNorms"` file I/O.

### Missing Functionality
- Generalized Hermitian pencils $B = B^* \succ 0$.
- Linear constraints $Y$ (invariant and non-invariant).
- `largest` eigenvalue selection and `bestblockVectorX` tracking.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python (GPU Array API) & Octave/MATLAB prototypes**: Preserve MAGMA-Sparse's **final exact Rayleigh--Ritz on device (`heevd`)** and **1-block-call blocked SpMM** paradigm.
- **Do not adopt**: Conditioning $W \perp X$ on `precond != NONE`, stopping on column 0 only, unscaled FP32 `condestG` thresholds, or hardcoded filesystem side effects.

## References & PDFs

- Upstream source: [`sparse/src/zlobpcg.cpp` (`c5bb5ce1`)](https://github.com/icl-utk-edu/magma/blob/c5bb5ce1/sparse/src/zlobpcg.cpp).
- H. Anzt, S. Tomov, & J. Dongarra (2015), DBLP [`conf/springsim/AnztTD15`](https://dblp.org/rec/conf/springsim/AnztTD15).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
