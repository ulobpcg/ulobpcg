# Hetmaniuk & Lehoucq (2006) — Full-Orthogonalization Basis Selection in LOBPCG

*(Part of [`agnostic/algorithms/`](README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Paper algorithmic specification: U. L. Hetmaniuk & R. B. Lehoucq (2006), *J. Comput. Phys.* 218(1):324–332, DOI [`10.1016/j.jcp.2006.02.007`](https://doi.org/10.1016/j.jcp.2006.02.007) (Sect. 2.2 eqs. (3)–(4) & Fig. 1; Sect. 3.1–3.4; Sect. 4.1 Alg. 2 steps 1–16, pp. 329–330); reference open-source realization in [`Trilinos/Anasazi`](../../cpp/trilinos_anasazi/README.md) |
| **Authors / Maintainers** | Ulrich L. Hetmaniuk & Richard B. Lehoucq (no verified public personal GitHub handles) |
| **License** | Publisher PDF (git-ignored `local_pdfs/`) |
| **Primary Publication(s)** | U. L. Hetmaniuk & R. B. Lehoucq (2006), *Basis Selection in LOBPCG*, *J. Comput. Phys.* 218(1):324–332 |

## LOBPCG Algorithmic Setup Specified

- **Problem & Precision**: Smallest $m$ eigenpairs of Hermitian generalized pencils $K x = \lambda M x$ ($M = M^* \succ 0$, real/complex, FP64 analysis).
- **Trial Subspace & Operator Cost/Iter**: Mutually $M$-orthonormal 3-block basis $S = [X, H, P]$ (Alg. 2, pp. 329–330), where $H$ is the preconditioned residual block. Maintains recursive $K X, M X, K P, M P$ updates, costing **1 block $K$-call and 1 block $M$-call** ($m$ vectors/iter).
- **Preconditioning, Residual, Stopping & Locking**: Preconditions $R = K X - M X \Theta$ to $H = T R$ (Alg. 2 step 6); Alg. 2 is presented at fixed block width $m$ (hard locking added externally in Anasazi `LOBPCGSolMgr`).
- **Orthogonalization & Basis Selection**:
  - Motivated by four exact-arithmetic rank-deficiency mechanisms for $[X, H, P]$ (Sect. 3.1–3.4, pp. 327–329) and empirical proof that Cholesky-reduced pencils suffer $\|C^* G_M C - I\|_2 = O(u\,\kappa_2(G_M))$ orthogonality loss (Sect. 2.2, eqs. (3)–(4), Fig. 1, pp. 326–327).
  - Step 7 (p. 330): Enforces full mutual $M$-orthogonalization $H \perp_M [X, P]$ via a level-3 BLAS `ORTHO` routine (iterated CGS/DGKS or SVQB), yielding $S^* M S = I_{3m}$ up to machine precision.
  - Step 13 (p. 330): Avoids explicitly orthogonalizing $P$ in $\mathbb{R}^{n \times m}$ by forming $C_P \perp C_X$ implicitly in $O(m^3)$ coefficient space ($C_P = [0; C_H; C_P']$ orthogonalized against $C_X$ via Cholesky of $C_P^* C_P$ after removing $C_X$ components), then computing $P = S C_P$, $KP = (KS) C_P$, $MP = (MS) C_P$.
- **Gram Assembly & Rayleigh--Ritz**: Assembles explicit $S^* K S$ (and optionally $S^* M S$); because $S$ is mutually $M$-orthonormal, Rayleigh--Ritz reduces to a well-conditioned standard Hermitian eigensolve (Alg. 2 steps 9–11, p. 330).
- **Stabilization, Restarts & Failure Recovery**: Critiques dropping $P$ as delaying convergence and leaving $[X, H]$ exposed to rank deficiency (Sect. 2.2 p. 327, Sect. 4.1 p. 330); relies on full mutual orthogonalization rather than drop-$P$ restarts, `condestG` monitoring, or operator-drift refreshes.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant deflation only (orthogonalizing against $Y$ inside `ORTHO`); no final exact Rayleigh--Ritz specified.

## Recommendations for This Specific Algorithm

### Architectural and Numerical Improvements
- **Add rank-revealing column dropping (`svqbDrop` or pivoted-QR/MGS)** inside `ORTHO` so exact or near-exact rank deficiency in $H$ does not cause Cholesky/SVQB failure or inject noise directions.
- **Retain drop-$P$ steepest-descent recovery, condition-triggered $KX/MX$ refreshes, and final exact Rayleigh--Ritz** even under full orthogonalization (preventing unrecovered failure under FP32 or extreme $\kappa_2(M)$).
- **Replace direct Cholesky in step 13** with Duersch et al.'s Householder LQ ($O(m^3)$, Alg. 7) to avoid squaring condition numbers during coefficient-space $P$-extraction.

### Missing Functionality
- Soft/hard locking with guard vectors, FP32/mixed-precision safeguards, and unified non-$(A,B)$-invariant linear constraints $Y$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Already adopted $W_{\mathcal{I}} \perp_B X$ (the lightweight subset of Alg. 2 step 7) as the default fast path; adopt **full mutual $B$-orthogonalization $W_{\mathcal{I}} \perp_B [X, P_{\mathcal{I}}]$ + $O(m^3)$ coefficient-space $P$-extraction** as an **on-demand escalation mode** (or user-selectable policy) when single-pass $B$-CholeskyQR loses rank at large $m$ or high $\kappa_2(B)$.
- **Do not adopt**: Paying full $W \perp_B [X, P]$ inner-product cost unconditionally on small/moderate well-conditioned blocks, or disabling drop-$P$ failure recovery when full orthogonalization is active.

## References & PDFs

- U. L. Hetmaniuk & R. B. Lehoucq (2006), DOI [`10.1016/j.jcp.2006.02.007`](https://doi.org/10.1016/j.jcp.2006.02.007).
- Reference C++ realization: [`../../cpp/trilinos_anasazi/README.md`](../../cpp/trilinos_anasazi/README.md).
