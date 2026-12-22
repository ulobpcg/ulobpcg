# `LOBPCGEigensolver.jl` (`DFTK.jl`)

*(Part of [`julia/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`JuliaMolSim/LOBPCGEigensolver.jl`](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl) audited at commit [`2f5d34c7`](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/commit/2f5d34c7) (2026-10-28, `src/lobpcg_impl.jl`, 648 lines) |
| **Authors / Maintainers** | Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), Michael F. Herbst ([`@mfherbst`](https://github.com/mfherbst)), Augustin Bussy ([`@abussy`](https://github.com/abussy)); paper co-authors Tommaso Nottoli ([`@tnottoli`](https://github.com/tnottoli)), Ivan Giannì ([`@i-gianni`](https://github.com/i-gianni)), Filippo Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)) |
| **License** | MIT |
| **Primary Publication(s)** | T. Nottoli, I. Giannì, A. Levitt, & F. Lipparini (2023), *Theor. Chem. Acc.* 142(8):69, DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y); M. F. Herbst, A. Levitt, & E. Cancès (2021), *Proc. JuliaCon Conf.* 3(26):69, DOI [`10.21105/jcon.00069`](https://doi.org/10.21105/jcon.00069) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest or largest (`largest`) $M$ eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) Hermitian pencils; generic Julia `eltype` (`Float32`, `Float64`, `ComplexF32`, `ComplexF64`) across CPU/GPU array backends (`src/lobpcg_impl.jl`).
- **Trial Subspace & Operator Cost/Iter**: Mutually orthonormal Hetmaniuk--Lehoucq 3-block basis $Y = [X, R, P]$ with recursive orthogonal updates of `AX, BX, AP, BP`. Costs **1 block $A$-call and 1 block $B$-call** ($\le M - n_{\mathrm{locked}}$ vector apps) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Invokes per-iteration preconditioner refresh hook `precondprep!(precon, new_X)` ([L568](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L568)); computes columnwise Euclidean residual norms on unlocked vectors with **in-order soft locking** (`nlocked`, [L477–L505](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L477-L505)) and optional guard columns (`n_conv_check <= M`).
- **Orthogonalization & Basis Selection**:
  - Standard path (`ortho!`, [L210–L315](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L210-L315)): Shifted iterated CholeskyQR2 with cheap *a posteriori* triangular condition/growth estimation (`normest(invR)`, stopping when `eps * condR^2 < tol = 2*eps`, [L210–L254](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L210-L254), [L265–L300](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L265-L300)).
  - **Polar SVD fallback caveat**: If shifted CholeskyQR2 fails, computes thin SVD `U, _, V = svd(X)` and overwrites `X` with `U * V'` ([L223–L225](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L223-L225), [L303–L309](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L303-L309)) — replacing near-zero singular values with $1$ amplifies roundoff noise and can introduce arbitrary directions outside $\operatorname{span}(X)$!
  - Generalized path (`B_ortho!`, [L172–L205](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L172-L205)): Single-pass $B$-CholeskyQR.
  - Extracts orthogonal $P$ implicitly in coefficient space via Duersch Alg. 7 (`get_new_P_duersch`, [L347–L352](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L347-L352), or HL `get_new_P`, [L337–L345](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L337-L345)).
- **Gram Assembly & Rayleigh--Ritz**: Explicit projected $Y^* A Y$ solved via standard dense `eigen` (`rayleigh_ritz`, [L459](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L459)).
- **Stabilization, Restarts & Failure Recovery**: Throws a **hard error** if normalization drifts beyond $\sqrt{\varepsilon}$ ([L575–L578](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L575-L578)) instead of refreshing $AX, BX$ or dropping $P$; no drop-$P$ steepest-descent recovery and no `condestG` monitor.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Replace polar SVD `U * V'` ([L223](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L223), [L303](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L303))** with rank-revealing SVD or pivoted-QR truncation (dropping columns with $\sigma_j \le \tau_{\mathrm{drop}} \sigma_{\max}$ or replacing them cleanly with random orthogonal directions, never blindly inflating $\sigma_j \to 1$).
- **Replace the hard normalization-drift abort ([L575–L578](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L575-L578))** with an automatic $AX, BX$ operator refresh (preserving $P$ where possible, falling back to drop-$P$ steepest descent if needed).
- **Harden generalized `B_ortho!` ([L172](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl#L172))** with explicit-Gram / drop-$P$ recovery for ill-conditioned $B \succ 0$, and add **final exact Rayleigh--Ritz** postprocessing.

### Missing Functionality
- Linear constraints $Y$ (invariant and unified non-$(A,B)$-invariant).
- `bestblockVectorX` tracking and graceful non-fatal return on stagnation.
- Windowed block-size decoupling (`blockSize < nev`).

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt `LOBPCGEigensolver.jl`'s **cheap `normest(invR)` orthogonality error bound**, **Duersch coefficient-space $P$-update (`get_new_P_duersch`)** inside the on-demand HL orthogonalizer path, and **per-iteration `precondprep!(T, X)` hook** for dynamic/shifted preconditioners.
- **Do not adopt**: Blind polar $U V^*$ recovery for rank-deficient blocks, hard error aborts on normalization drift instead of operator refresh, or omitting final exact Rayleigh--Ritz.

## References & PDFs

- Upstream source: [`src/lobpcg_impl.jl` (`2f5d34c7`)](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl).
- Local open-access PDF (CC-BY 4.0): [`pdfs/nottoli2023_tca_oa_ccby4.pdf`](pdfs/nottoli2023_tca_oa_ccby4.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
