# PRIMME (`PRIMME_LOBPCG_OrthoBasis` & `_Window`)

*(Part of [`c/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`primme/primme`](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c#L462-L495) audited at commit [`e5d75807`](https://github.com/primme/primme/commit/e5d75807) (2021-01-18; `primme_interface.c` 1,837 lines, [`main_iter.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/main_iter.c), [`ortho.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/ortho.c), [`solve_projection.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/solve_projection.c), [`restart.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/restart.c)) |
| **Authors / Maintainers** | Andreas Stathopoulos ([`@stathopoulos`](https://github.com/stathopoulos)), Eloy Romero ([`@eromero-vlc`](https://github.com/eromero-vlc)) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | A. Stathopoulos & J. R. McCombs (2010), *ACM TOMS* 37(2):21, DOI [`10.1145/1731022.1731031`](https://doi.org/10.1145/1731022.1731031); L. Wu, E. Romero, & A. Stathopoulos (2017), *SIAM J. Sci. Comput.* 39(5):S248–S271, `arXiv:1607.01404` |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest, largest, or interior target eigenpairs of **standard ($B = I$) Hermitian** operators (real/complex `half`/`float`/`double`).
- **Trial Subspace & Operator Cost/Iter**: Realizes orthonormal LOBPCG as a specialized Generalized Davidson preset `GD(b, 3b)+b` ([`primme_interface.c` L462–L490](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c#L462-L490)):
  - `PRIMME_LOBPCG_OrthoBasis`: `maxBasisSize = 3*numEvals`, `minRestartSize = numEvals`, `maxPrevRetain = numEvals`, `maxInnerIterations = 0`, `RightX = 1`, `SkewX = 0` ([L462–L471](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c#L462-L471)).
  - `PRIMME_LOBPCG_OrthoBasis_Window`: decouples `maxBlockSize < numEvals` (`maxBasisSize = 3*maxBlockSize`, `minRestartSize = maxBlockSize`, `maxPrevRetain = maxBlockSize`; special single-vector interior guard `maxBasisSize = 4, minRestartSize = 2, maxPrevRetain = 1`, [L473–L490](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c#L473-L490)).
  - Costs **1 block $A$-call** (`matrixMatvec_Sprimme` of width $\le \text{blockSize}$, [`main_iter.c` L801](https://github.com/primme/primme/blob/e5d75807/src/eigs/main_iter.c#L801)) per expansion step via orthonormal basis updates.
- **Preconditioning, Residual, Stopping & Locking**: Applies user preconditioner to active residuals with `maxInnerIterations = 0`; hard locking with windowed replacement and configurable residual tolerances (`eps` / `aNorm`).
- **Orthogonalization & Basis Selection**: Full mutual orthonormalization of new expansion vectors against current basis $V$ and locked vectors via **iterated classical Gram--Schmidt with Daniel's reorthogonalization criterion** (up to 2 reorthogonalizations before randomizing dependent columns via `Num_larnv_Sprimme`, [`ortho.c` L188–L305](https://github.com/primme/primme/blob/e5d75807/src/eigs/ortho.c#L188-L305), [L363](https://github.com/primme/primme/blob/e5d75807/src/eigs/ortho.c#L363)).
- **Gram Assembly & Rayleigh--Ritz**: Incrementally updates explicit projected $H = V^* A V$ and solves standard dense Hermitian Rayleigh--Ritz (`solve_H_RR_Sprimme` calling `Num_hegv_Sprimme` with `VtBV = NULL` -> `syev`/`heev`, [`solve_projection.c` L176–L210](https://github.com/primme/primme/blob/e5d75807/src/eigs/solve_projection.c#L176-L210)); supports harmonic and refined projections for interior targets ([L97–L118](https://github.com/primme/primme/blob/e5d75807/src/eigs/solve_projection.c#L97-L118)).
- **Stabilization, Restarts & Failure Recovery**: Thick + previous-Ritz restart (`restart_Sprimme` retaining `numPrevRetained` orthogonalized prior Ritz components = $P$ equivalent, [`main_iter.c` L1086](https://github.com/primme/primme/blob/e5d75807/src/eigs/main_iter.c#L1086), [`restart.c` L200–L345](https://github.com/primme/primme/blob/e5d75807/src/eigs/restart.c#L200-L345)); `PRIMME_DYNAMIC` ([`primme_interface.c` L495–L505](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c#L495-L505)) can switch dynamically to wider `GD+k`/JDQMR.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant deflation via pre-locked `initSize` vectors only; **no** final exact Rayleigh--Ritz with fresh $A X$.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- Add **final exact Rayleigh--Ritz postprocessing** (fresh $AX$ + residual verification) when operating in reduced precision (`half`/`float`) or near stagnation.
- Expose a direct **condition-triggered $AX$ drift refresh** inside the `PRIMME_LOBPCG_OrthoBasis` preset without forcing full Davidson restart overhead.

### Missing Functionality
- Native **generalized Hermitian pencils** $A x = \lambda B x$ ($B = B^* \succ 0$) without external Cholesky reduction or shift-invert.
- Unified **non-$(A,B)$-invariant linear constraints** $Y^* B x = 0$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt PRIMME's **windowed block-size decoupling** (`maxBlockSize < numEvals` with `maxPrevRetain = maxBlockSize`) to bound $O(m^3)$ Gram cost for large `numEvals`, plus an optional **subspace-width knob** ($k \ge 3$ blocks generalizing 3-block LOBPCG to `GD+k`) and Daniel's reorthogonalization criterion + column randomization as an orthogonalizer fallback option.
- **Do not adopt**: Restricting the solver architecture to standard $B = I$ only or pulling full JDQMR/Davidson machinery into the lightweight `uLOBPCG` core.

## References & PDFs

- Upstream source: [`primme_interface.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c#L462-L495), [`ortho.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/ortho.c), [`solve_projection.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/solve_projection.c), [`restart.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/restart.c).
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/wu2017_primme_svds_arxiv_1607.01404.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
