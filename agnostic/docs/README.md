# Language-Agnostic Theoretical & Analytical Documentation (`agnostic/docs/`)

Summaries of formal finite-precision proofs, comparative assessments across code-unavailable papers, and open research problems in **LOBPCG**.

## Key Analytical Results

1. **Implicit Gram Definiteness & Single-Pass $B$-CholeskyQR Sensitivity (Proposition A.1)**
   - Weyl threshold $\|E_B\|_2 < \lambda_{\min}(G_B) \implies \widehat{G}_B^{\mathrm{imp}} \succ 0$, with a non-circular constructive proof for every $B \succ 0$ and $n \ge q \ge 2$ using $G_B = \begin{bmatrix} 1+\eta & 1+\delta \\ 1+\delta & 1+\eta \end{bmatrix} \oplus I_{q-2}$ ($0 \le \delta < \eta \le 1$).
   - Single-pass $B$-CholeskyQR defect scales as $\|I_{m_a} - W_{\mathcal{I}}^* B W_{\mathcal{I}}\|_2 = O(c(n,m_a,c_B)\,u\,\kappa_2(B)\,\kappa_B(W_{\mathcal{I}}^{\mathrm{raw}})^2)$.
   - Distinguishes removal of implicit-identity diagonal error $E_B^{\mathrm{diag}}$ from remaining cached-product drift $\operatorname{sym}(X^* E_{BX})$ and $\operatorname{sym}(P_{\mathcal{I}}^* E_{BP})$ in explicit Gram matrices.
2. **Exact 2-Block & 3-Block Gram Drift Identities (Proposition A.2)**
   - Exact closed-form drift matrices $\Delta G_A^{\mathrm{rec}}$, $\Delta G_A^{\mathrm{mixed}}$, and $\Delta G_A^{\mathrm{scipy}}$ (including SciPy's $(2,3)$ block $W_{\mathcal{I}}^* E_{AP}$ from `gramRAP`) plus their generalized-$B$ counterparts $\Delta G_B^{\bullet}$.
   - Explains algebraically why mixing $X^*(AW_{\mathcal{I}})$ with $\widehat{AX}^* P_{\mathcal{I}}$ injects an $O(\|E_{AX}\|_2 / \|\delta\|_B)$ off-diagonal coupling producing spurious negative Ritz values on nearly dependent $[W_{\mathcal{I}}, P_{\mathcal{I}}]$.
3. **Matched-Iterate Recursive vs. True Residual Floors (Remark A.3)**
   - Recursive residuals fall to $O(u\lambda_j)$ while true residuals remain $O(u\|A\|_2)$, producing a $\sim 10^3\times$ gap at the exact same iterate on 3-D Laplacians and demonstrating why final exact Rayleigh--Ritz postprocessing is essential.
4. **Non-Invariant Linear Constraints Theorem (Companion Manuscript)**
   - Proves breakdown of conventional deflation under non-invariant $Y$, exactness of dual projected residuals $P_C r$, HPD preservation of the Schur-complement preconditioner $P_T T P_T^*$ on $\mathcal{S} = C^\perp$, and zero-matvec drift control.

## Open Research Problems

- Matched ablations isolating `FP32xFP32->FP64` Gram accumulation gains over stabilized uniform `FP32`.
- Block ($m > 1$) generalization of peak-triggered temporal augmentation (`TPCGa`) without external spectral shift bounds $\sigma < \lambda_1$.
- Convergence theory for oblique-projection inner-PCG recycling (Ma et al., 2025).
- Optimal adaptive policy combining low-cost 1-pass $B$-CholeskyQR with on-demand rank-revealing fallbacks across extreme block sizes and $\kappa_2(B)$.
