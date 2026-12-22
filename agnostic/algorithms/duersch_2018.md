# Duersch, Shao, Yang, & Gu (2018) — Large-Block `orthoDrop` / `svqbDrop` & Householder-LQ LOBPCG

*(Part of [`agnostic/algorithms/`](README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Standalone paper code not publicly archived (partially adopted in [`PyTorch`](../../python/pytorch/README.md) and [`LOBPCGEigensolver.jl`](../../julia/lobpcgeigensolver_jl/README.md)); audited directly from *SIAM J. Sci. Comput.* 40(5):C655–C676 (2018) / `arXiv:1704.07458v3` (Sect. 3–6, Algs. 3–8, eqs. (5)–(14)) |
| **Authors / Maintainers** | Jed A. Duersch, Meiyue Shao ([`@myshao`](https://github.com/myshao)), Chao Yang ([`@chaolbl`](https://github.com/chaolbl)), Ming Gu |
| **License** | arXiv non-exclusive PDF (git-ignored `local_pdfs/`); standalone code unavailable |
| **Primary Publication(s)** | J. A. Duersch, M. Shao, C. Yang, & M. Gu (2018), *A Robust and Efficient Implementation of LOBPCG*, *SIAM J. Sci. Comput.* 40(5):C655–C676, DOI [`10.1137/17M1129830`](https://doi.org/10.1137/17M1129830) (`arXiv:1704.07458v3`) |

## LOBPCG Algorithmic Setup Specified

*(Code unavailable publicly; setup cited directly to `arXiv:1704.07458v3` Algorithms 3–8 and Sections 3–5.)*

- **Problem & Precision**: Smallest $m$ eigenpairs (tested up to $m = 1{,}200$, Sect. 6.1 Table 1) of standard ($B = I$) and generalized ($B = B^* \succ 0$) Hermitian pencils in IEEE `double` (FP64, tested at loose $\tau = 10^{-4}$, Sect. 6.1–6.2).
- **Trial Subspace & Operator Cost/Iter**: Mutually $B$-orthonormal 3-block basis $S = [X, W, P]$ with recursive $AX, BX, AP, BP$ updates (Alg. 8, Sect. 5.3) and NUMA row-chunked tall-skinny GEMM updates (Sect. 5.1). Costs **1 block $A$-call and 1 block $B$-call** ($\le m_{\mathrm{act}}$ vectors) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioner $T$ applied to unlocked residuals; **in-order soft locking with guard vectors** (Sect. 4.3, Alg. 8) preventing missed interior modes on clustered spectra; **backward-stable scale-invariant stopping criterion** (Sect. 4.3):
  $$\frac{\|r_j\|_2}{\bigl(\|A\|_2^{(\Omega)} + |\theta_j|\|B\|_2^{(\Omega)}\bigr)\|x_j\|_2} \le \tau, \qquad \|A\|_2^{(\Omega)} := \frac{\|\Omega A\|_F}{\|\Omega\|_F} \le \|A\|_2.$$
- **Orthogonalization & Basis Selection**:
  - **`orthoDrop` (Alg. 5) & `svqbDrop` (Alg. 6)** (Sect. 4.1): Iterated block CGS against $[X, P]$ paired with an inner SVQB loop that floors small Gram eigenvalues on pass 1 and **drops** rank-deficient columns below $\tau_{\mathrm{drop}} \max_i |\theta_i|$ on passes 2–3, avoiding spurious Ritz values from floored noise directions.
  - **Householder LQ basis selection for $P$ (Alg. 7, Sect. 4.2)**: Computes $L_{1\perp} Q_{1\perp} = Z_{1\perp}$ via LAPACK `xGELQF` on the Ritz coefficient block, forming $B$-orthonormal $P$ satisfying $X^* B P = 0$ and $X^* A P = 0$ in $O(m^3)$ work while eliminating 4 block inner products per iteration.
  - **`Skip-Ortho` (Sect. 5.3, Alg. 8)**: Starts with cheap Cholesky-reduced Rayleigh--Ritz (no full orthogonalization) and switches **irreversibly** to `orthoDrop` + Alg. 7 once $\operatorname{cond}_2(R)^{-3} < \tau_{\mathrm{skip}}$.
- **Gram Assembly & Rayleigh--Ritz**: Assumes implicit $X^* A X = \Theta$ and $X^* B X = I$ in the `Skip-Ortho` phase and $S^* B S = I$ after switching (`explicitGramFlag` omitted); solves standard dense Hermitian RR after orthogonalization.
- **Stabilization, Restarts & Failure Recovery**: Recovers from rank-deficient $W$ via `svqbDrop` without dropping $P$; omits sticky explicit-Gram switching, `condestG` monitoring, operator-drift refreshes, and FP32 precision scaling.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Algorithm

### Architectural and Numerical Improvements
- **Add sticky scale-aware explicit-Gram switching** (Alg. 2.3) and **final exact Rayleigh--Ritz** so tight-tolerance FP64 ($\tau \le 10^{-10}$) and FP32 runs remain accurate without relying on $X^* A X = \Theta$ or $X^* B X = I$.
- **Replace the unscaled $\operatorname{cond}_2(R)^{-3} < \tau_{\mathrm{skip}}$ trigger** with a precision-scaled reversible conditioning trigger (in FP32, $\operatorname{cond}_2(R)^{-3}$ fires prematurely at modest condition numbers).
- **Add condition-triggered $AX, BX$ operator refreshes** (Sect. 5.1 identifies implicit update drift when $B \neq I$ but Alg. 8 does not refresh).

### Missing Functionality
- Single/mixed precision (`float32`), unified non-$(A,B)$-invariant linear constraints $Y$, and a publicly archived reference implementation.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt four high-value mechanisms: (1) **in-order soft locking with guard vectors** and **scale-invariant stopping** (optional mode alongside absolute Euclidean norms); (2) **rank-revealing `svqbDrop` (Alg. 6)** triggered strictly as an **on-demand fallback** when 1-pass $B$-CholeskyQR fails at large $m$ or $\kappa_2(B) \gg 10^4$; (3) **Householder LQ $P$-selection (Alg. 7)** whenever full mutual orthogonalization is active; and (4) **row-chunked tall-skinny GEMM blocking** for multi-socket CPU/NUMA performance.
- **Do not adopt**: Irreversible `Skip-Ortho` keyed on unscaled $\operatorname{cond}_2(R)^{-3}$, omitting `explicitGramFlag`, or omitting final exact Rayleigh--Ritz.

## References & PDFs

- J. A. Duersch, M. Shao, C. Yang, & M. Gu (2018), DOI [`10.1137/17M1129830`](https://doi.org/10.1137/17M1129830), `arXiv:1704.07458v3`.
- Partial open-source realizations: [`../../python/pytorch/README.md`](../../python/pytorch/README.md) and [`../../julia/lobpcgeigensolver_jl/README.md`](../../julia/lobpcgeigensolver_jl/README.md).
