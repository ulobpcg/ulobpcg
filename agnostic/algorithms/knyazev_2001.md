# Knyazev (2001) — Foundational LOBPCG Algorithm

*(Part of [`agnostic/algorithms/`](README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Paper algorithmic specification: A. V. Knyazev (2001), *SIAM J. Sci. Comput.* 23(2):517–541, DOI [`10.1137/S1064827500366124`](https://doi.org/10.1137/S1064827500366124) (Report UCD-CCM 149, 2000; Sect. 2–5 & 9, Algs. 4.1, 5.1, 5.2, eqs. (2.1)–(5.2), (9.1)–(9.2)); evolved in production MATLAB/Octave [`lobpcg.m`](../../octaveMATLAB/blopex_lobpcg_m/README.md) |
| **Authors / Maintainers** | Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) |
| **License** | Author-owned technical report UCD-CCM 149 in [`../pdfs/knyazev2000_ucdccm149_lobpcg.pdf`](../pdfs/knyazev2000_ucdccm149_lobpcg.pdf) |
| **Primary Publication(s)** | A. V. Knyazev (2001), *Toward the Optimal Preconditioned Eigensolver: Locally Optimal Block Preconditioned Conjugate Gradient Method*, *SIAM J. Sci. Comput.* 23(2):517–541 |

## LOBPCG Algorithmic Setup Specified

- **Problem & Precision**: Smallest $m$ eigenpairs of Hermitian generalized pencils $A x = \lambda B x$ ($B = B^* \succ 0$, real/complex, exact-arithmetic specification with finite-precision discussion in Sect. 5 & 9).
- **Trial Subspace & Operator Cost/Iter**:
  - Single-vector LOPCG (Alg. 4.1, Sect. 4): 3-D locally optimal Rayleigh--Ritz over $\operatorname{span}\{x^{(i)}, w^{(i)}, p^{(i)}\}$ with conjugate direction $p^{(i+1)} = w^{(i)} + \gamma^{(i)} p^{(i)}$ rather than $\operatorname{span}\{x^{(i)}, w^{(i)}, x^{(i-1)}\}$ to avoid collinearity of $x^{(i)}$ and $x^{(i-1)}$ near convergence.
  - Block LOBPCG (Alg. 5.1, Sect. 5, eqs. (5.1)–(5.2)): 3-block Rayleigh--Ritz over $\operatorname{span}\{X^{(i)}, W^{(i)}, P^{(i)}\}$ with $P^{(i+1)} = W^{(i)} C_W + P^{(i)} C_P$ and $X^{(i+1)} = X^{(i)} C_X + P^{(i+1)}$, using recursive $A$- and $B$-product combinations so each iteration requires **1 block $A$-call, 1 block $B$-call, and 1 preconditioner call $T$** of width $m$.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioned residual $W^{(i)} = T(A X^{(i)} - B X^{(i)} \Lambda^{(i)})$; Alg. 5.1 specifies full-block updates without locking (soft locking introduced later in 2007 BLOPEX Alg. 2.2), and Alg. 5.2 sketches constrained deflation against an invariant subspace.
- **Orthogonalization & Basis Selection**: Alg. 5.1 specifies conceptual Rayleigh--Ritz on $[X^{(i)}, W^{(i)}, P^{(i)}]$ without mandating a specific finite-precision orthogonalizer, while Sect. 5 & 9 explicitly warn that $[X^{(i)}, W^{(i)}, P^{(i)}]$ becomes nearly rank-deficient near convergence and discuss explicit basis orthonormalization.
- **Gram Assembly & Rayleigh--Ritz**: Small $3m \times 3m$ generalized Hermitian Rayleigh--Ritz problem $S^* A S C = S^* B S C \Lambda$ selecting the $m$ smallest Ritz pairs.
- **Stabilization, Restarts & Failure Recovery**: No soft locking, no explicit $W \perp_B X$, no sticky explicit-Gram switch, no `condestG` monitor, no drop-$P$ recovery, and no final exact Rayleigh--Ritz specified in Alg. 5.1 (all added in 2007 BLOPEX and post-2007 `lobpcg.m`/SciPy).
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant deflation only (Sect. 5 / Alg. 5.2); no final exact Rayleigh--Ritz.

## Recommendations for This Specific Algorithm

### Architectural and Numerical Improvements
- Do not implement Alg. 5.1 verbatim in finite-precision software: augment it with all seven post-2007 stabilization mechanisms of Algorithm 2.3 ([`../../octaveMATLAB/blopex_lobpcg_m/README.md`](../../octaveMATLAB/blopex_lobpcg_m/README.md)): explicit $W_{\mathcal{I}} \perp_B X$, sticky scale-aware explicit Gram switching, explicit Cholesky Rayleigh--Ritz, precision-scaled capped `condestG` drop-$P$ restarts, soft/hard locking, and final exact Rayleigh--Ritz.

### Missing Functionality
- Soft/hard locking and guard vectors.
- Single/mixed precision safeguards and unified non-$(A,B)$-invariant linear constraints $Y$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Preserve Knyazev (2001) Alg. 5.1's foundational **three-block $[X, W, P]$ formulation** ($P = W C_W + P C_P$, never $[X^{(i)}, W^{(i)}, X^{(i-1)}]$) and **1-block-call recursive $AX/BX$ architecture** as the mathematical backbone of `uLOBPCG`.
- **Do not adopt**: Implementing unstabilized Alg. 5.1 without $W_{\mathcal{I}} \perp_B X$, locking, explicit-Gram switching, drop-$P$ restarts, and final exact Rayleigh--Ritz.

## References & PDFs

- A. V. Knyazev (2001), DOI [`10.1137/S1064827500366124`](https://doi.org/10.1137/S1064827500366124).
- Local open-access PDF: [`../pdfs/knyazev2000_ucdccm149_lobpcg.pdf`](../pdfs/knyazev2000_ucdccm149_lobpcg.pdf).
