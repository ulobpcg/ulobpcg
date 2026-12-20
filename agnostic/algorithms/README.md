# Language-Agnostic Algorithms (`agnostic/algorithms/`)

Formal, language-independent pseudocode specifications and algorithmic variants of **LOBPCG**.

## Cataloged Algorithms (from *Toward Efficient and Stable LOBPCG* & *Non-Invariant Linear Constraints in LOBPCG*)

1. **Algorithm 2.1 — Baseline 2007 BLOPEX Algorithm** (Knyazev et al., 2007, Alg. 2.2): 3-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$, soft locking, 1-pass $B$-CholeskyQR, implicit diagonal Gram matrices, invariant deflation $W_{\mathcal{I}} \gets W_{\mathcal{I}} - Y(Y^*BY)^{-1}(BY)^*W_{\mathcal{I}}$.
2. **Algorithm 2.2 — Explicit Cholesky Rayleigh--Ritz Solver**: Factor $G_B = R_B^* R_B$ once, form symmetrized $H = \frac{1}{2}(R_B^{-*} G_A R_B^{-1} + \text{h.c.})$, solve standard Hermitian eigendecomposition $H Z = Z \Theta$, and back-transform $C = R_B^{-1} Z_m$ (no silent QZ fallback).
3. **Algorithm 2.3 — Stabilized Post-2007 Production LOBPCG** (`lobpcg.m` Rev. 4.19 & SciPy 1.10–1.18): Incorporates all seven stabilization mechanisms ($W_{\mathcal{I}} \perp_B X$, sticky scale-aware explicit Gram switching triggered once $\max_j \|r_j\|_2 \le \max(1, \max_j|\lambda_j|)\varepsilon_{\mathrm{eff}}^{0.6}$, explicit Cholesky RR, precision-scaled capped `condestG` with drop-$P$ restart & graceful exit, native FP32/mixed execution, drift/refresh safeguards, consistent off-diagonal Gram assembly, and final exact Rayleigh--Ritz).
4. **Algorithm 3.1 (Companion Paper) — Unified Non-$(A,B)$-Invariant Linear Constraints**: CholeskyQR2 bases for $Y$ and $Q_C = \operatorname{orth}(BY)$, dual residual projection $P_C = I - Q_C Q_C^*$, symmetric Schur-complement preconditioner $P_T T P_T^*$, and zero-matvec constraint-drift stabilization.
5. **Surveyed Research Variants**:
   - **Duersch et al. (2018), Algs. 5–8**: `orthoDrop`/`svqbDrop`, Householder LQ for $P$, `Skip-Ortho`, in-order soft locking + scale-invariant stopping.
   - **Kressner et al. (2023), Algs. 2–3**: Mixed-precision QR + two-stage FP32$\to$FP64 refinement.
   - **Nottoli et al. (2023), Algs. 1–3**: Hetmaniuk–Lehoucq shifted iterated CholeskyQR2 + orthogonal coefficient extraction for $P$.
   - **Ma et al. (2025), Alg. 2**: Oblique minimum-2-norm-residual inner-PCG direction recycling.
   - **Fattebert & Prokopenko (2026), Algs. 2–4**: Reduced-precision FP32 multivectors + FP64-accumulated explicit Gram + BF16 multigrid + $\operatorname{cond}_2(M)$-triggered refreshes.
   - **Zhou & Neymeyr (2026), Algs. 2.3 & 4.2**: Single-vector temporal augmentation (`LOPCGa` and peak-triggered `TPCGa`).
6. **Ultimate LOBPCG (`uLOBPCG`) Unified Blueprint**: Synthesizes Algorithm 2.3 + Algorithm 3.1 + selective rank-revealing fallback + tighter locking/windowing + portable mixed-precision & API ergonomics.
