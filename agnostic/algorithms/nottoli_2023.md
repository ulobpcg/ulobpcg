# Nottoli, Giannì, Levitt, & Lipparini (2023) — Shifted Iterated CholeskyQR2 LOBPCG

*(Part of [`agnostic/algorithms/`](README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Paper specification: T. Nottoli, I. Giannì, A. Levitt, & F. Lipparini (2023), *Theor. Chem. Acc.* 142(8):69, DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y) (`arXiv:2305.06668v1`, Sect. 3.1–3.3, Algs. 1–3, eqs. (1)–(4)); open-source implementations in [`diaglib`](../../fortran/diaglib/README.md) (Fortran 95) and [`LOBPCGEigensolver.jl`](../../julia/lobpcgeigensolver_jl/README.md) (Julia) |
| **Authors / Maintainers** | Tommaso Nottoli ([`@tnottoli`](https://github.com/tnottoli)), Ivan Giannì ([`@i-gianni`](https://github.com/i-gianni)), Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), Filippo Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)) |
| **License** | Open-access article (Springer CC-BY 4.0) |
| **Primary Publication(s)** | T. Nottoli et al. (2023), *A Robust, Open-Source Implementation of the Locally Optimal Block Preconditioned Conjugate Gradient for Large Eigenvalue Problems in Quantum Chemistry*, *Theor. Chem. Acc.* 142(8):69 |

## LOBPCG Algorithmic Setup Specified

- **Problem & Precision**: Smallest $m$ eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) Hermitian pencils targeting tight tolerances ($\tau \le 10^{-10}$) in FP64 (Sect. 2–4; generic precision in Julia successor).
- **Trial Subspace & Operator Cost/Iter**: Mutually orthonormal Hetmaniuk--Lehoucq 3-block basis $V = [X, W, P]$ with recursive orthogonal rotations of $AV, BV$ (Alg. 1, Sect. 3.1). Costs **1 block $A$-call and 1 block $B$-call** ($\le m_{\mathrm{act}}$ vectors) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioner $T$ (with optional per-root eigenvalue shift in `diaglib`); in-order soft locking with single orthogonalization tolerance $\tau_{\mathrm{ortho}} = 10^{-14}$ in the paper (refined to $2\varepsilon_{\mathrm{mach}}$ in live codes, Sect. 3.1–3.2).
- **Orthogonalization & Basis Selection**:
  - **Shifted iterated CholeskyQR (Alg. 2, Sect. 3.2)**: Loops until $\|V^* V - I\|_F < \tau_{\mathrm{ortho}}$; whenever Cholesky of $M = V^* V$ fails, shifts $M \gets M + \alpha \|V\| I$ starting at $\alpha = 100\varepsilon_{\mathrm{mach}}$ and multiplying $\alpha$ by $10$ on retry (capped at 4 passes).
  - **Iterated orthogonal projection `ortho(V, Y)` (Alg. 3, Sect. 3.2)**: Alternates block projection $V \gets V - Y(Y^* V)$ with Alg. 2 shifted CholeskyQR until both $\|Y^* V\|_F$ and $\|V^* V - I\|_F$ fall below $\tau_{\mathrm{ortho}}$ (no direction dropping in paper Algs. 2–3; live `diaglib` adds growth-monitored MGS fallback, while `LOBPCGEigensolver.jl` adds `normest(invR)` + polar SVD fallback).
  - **Orthogonal $P$-extraction (Alg. 1, Sect. 3.1)**: Follows Hetmaniuk & Lehoucq Alg. 2 step 13, orthogonalizing small coefficient block $U_P \perp U_X$ inside the orthonormal $V$-basis so $P = V U_P$, $AP = (AV) U_P$.
  - **Generalized $B$-orthogonalization (Sect. 3.3)**: Applies `ortho(W, [BX, BP])` followed by **single-pass** $B$-CholeskyQR on $W$ using $BW$.
- **Gram Assembly & Rayleigh--Ritz**: Explicit projected $V^* A V$ solved via standard dense Hermitian `dsyev`/`syevd` (Alg. 1).
- **Stabilization, Restarts & Failure Recovery**: Parameter-lean shifted CholeskyQR2 prevents $O(u\,\kappa^2)$ loss of orthogonality on standard problems; paper Alg. 1 omits drop-$P$ restarts, operator-drift refreshes, and generalized $B$-ill-conditioning recovery.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Algorithm

### Architectural and Numerical Improvements
- **Add rank-revealing fallback for truly dependent columns** (as `diaglib` later did with Kahan--Parlett MGS, or via pivoted-QR/rank-revealing SVD, avoiding blind polar $UV^*$ in `LOBPCGEigensolver.jl`).
- **Harden the generalized branch (Sect. 3.3)** beyond single-pass $B$-CholeskyQR by adding explicit-Gram generalized fallback / drop-$P$ recovery for ill-conditioned $B \succ 0$.
- **Add condition-triggered $AX/BX$ refreshes and final exact Rayleigh--Ritz** for FP32 and tight-tolerance FP64 reliability.

### Missing Functionality
- Precision-scaled `float32`/mixed-precision stabilization, linear constraints $Y$ (invariant and non-invariant), and `bestblockVectorX` tracking.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt **shifted iterated CholeskyQR2 (Algs. 2–3)** with precision-scaled shift $\alpha\varepsilon_{\mathrm{mach}}$ and cheap triangular growth bound `normest(invR)` as the primary **BLAS-3 fallback / full-ortho kernel** whenever 1-pass $B$-CholeskyQR exhibits high condition growth, paired with a **single-parameter tolerance** $\tau_{\mathrm{ortho}} = O(\varepsilon_{\mathrm{mach}})$ and $O(m^3)$ coefficient-space $P$-extraction.
- **Do not adopt**: Relying purely on single-pass $B$-CholeskyQR in the generalized branch without explicit-Gram/drop-$P$ fallback, or omitting final exact Rayleigh--Ritz.

## References & PDFs

- T. Nottoli et al. (2023), DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y).
- Open-access PDF (CC-BY 4.0): [`../../fortran/diaglib/pdfs/nottoli2023_tca_oa_ccby4.pdf`](../../fortran/diaglib/pdfs/nottoli2023_tca_oa_ccby4.pdf).
- Code audits: [`../../fortran/diaglib/README.md`](../../fortran/diaglib/README.md) and [`../../julia/lobpcgeigensolver_jl/README.md`](../../julia/lobpcgeigensolver_jl/README.md).
