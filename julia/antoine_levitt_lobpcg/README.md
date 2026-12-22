# `antoine-levitt/LOBPCG` (`lobpcg.jl`)

*(Part of [`julia/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`antoine-levitt/LOBPCG`](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl) audited at commit [`a8d6a053`](https://github.com/antoine-levitt/LOBPCG/commit/a8d6a053) (2021-06-06, `lobpcg.jl`, 362 lines) |
| **Authors / Maintainers** | Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)) |
| **License** | No explicit license file in repository |
| **Primary Publication(s)** | Precursor prototype to T. Nottoli, I. Giannì, A. Levitt, & F. Lipparini (2023), *Theor. Chem. Acc.* 142(8):69, DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $M$ eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) Hermitian pencils; generic real/complex Julia `eltype` ([L171](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L171)).
- **Trial Subspace & Operator Cost/Iter**: Mutually orthonormal Hetmaniuk--Lehoucq 3-block basis $Y = [X, R, P]$ with recursive orthogonal rotations of `AX, BX, AP, BP`. Costs **1 block $A$-call and 1 block $B$-call** ($\le M - n_{\mathrm{locked}}$ vectors) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioner `precon` applied to active residuals; Euclidean residual norms checked on unlocked columns with **in-order soft locking** (`nlocked`) and configurable guard-column count `m_to_check <= M` (stops once `nlocked >= m_to_check`, [L173–L177](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L173-L177), [L250–L267](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L250-L267)).
- **Orthogonalization & Basis Selection**:
  - Standard path (`ortho`, [L58–L165](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L58-L165)): Shifted iterated CholeskyQR (`safe_cholesky`, starting at shift $\alpha = 100\varepsilon$ multiplying by $10$ up to 10 retries, [L20–L51](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L20-L51)), using explicit matrix inverse `invR = inv(R)` ([L73](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L73)), cheap condition bound `eps * condR^2 < tol = 2*eps`, and `drop!` randomizing columns whose norm falls below $2\varepsilon$ ([L104–L113](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L104-L113)).
  - Generalized path ($B \neq I$): Single-pass $B$-CholeskyQR assuming well-conditioned $B$ ([L344–L352](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L344-L352)).
  - Extracts orthogonal $P$ implicitly in coefficient space via `cP = ortho(cX - e, cX, cX)` ([L283–L290](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L283-L290)).
- **Gram Assembly & Rayleigh--Ritz**: Explicit projected $Y^* A Y$ solved via standard dense `eigen(Hermitian(Y'AY))` (`RR`, [L13–L16](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L13-L16), [L227](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L227)).
- **Stabilization, Restarts & Failure Recovery**: Shifted Cholesky retries + randomizing zeroed columns in `drop!`; throws hard `error(...)` after 10 retries (no MGS/rank-revealing SVD fallback, no drop-$P$ restart, no drift refresh).
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Replace explicit `inv(R)` ([L73](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl#L73))** with triangular solves (`rdiv!` / `trsm`).
- **Add MGS or rank-revealing QR/SVD fallback** before throwing `error(...)` after 10 Cholesky retries, plus **steepest-descent drop-$P$ recovery**, **generalized $B$-conditioning safeguards**, and **final exact Rayleigh--Ritz** (or direct users to hardened `LOBPCGEigensolver.jl`).

### Missing Functionality
- Linear constraints $Y$, `largest` eigenvalue selection, `precondprep!` hook, and an explicit open-source license file.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt the **`m_to_check <= M` guard-column stopping parameter** and **`drop!` column-collapse detection + orthogonal replacement** (safer than polar $U V^*$ in `LOBPCGEigensolver.jl` when a column vanishes), using `trsm` instead of `inv(R)`.
- **Do not adopt**: Explicit `inv(R)` multiplication or throwing unrecovered errors without drop-$P$/MGS fallback.

## References & PDFs

- Upstream source: [`antoine-levitt/LOBPCG/lobpcg.jl` (`a8d6a053`)](https://github.com/antoine-levitt/LOBPCG/blob/a8d6a053/lobpcg.jl).
- Successor library: [`../lobpcgeigensolver_jl/README.md`](../lobpcgeigensolver_jl/README.md).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
