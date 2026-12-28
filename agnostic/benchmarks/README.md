# Language-Agnostic Benchmark Specifications (`agnostic/benchmarks/`)

Mathematical problem definitions, reference-solution formulas, deterministic seeding rules, and reporting standards shared across all language implementations in `ulobpcg`.

## Standard Benchmark Problem Families

1. **3-D Dirichlet Laplacians (Anisotropic $49 \times 50 \times 51$ & Isotropic $50 \times 50 \times 50$)**
   - 7-point stencil, $n = 124{,}950$ (distinct smallest modes) and $n = 125{,}000$ (eigenvalue multiplicities $1, 3, 3, 3, 1, 6, 2$ among the lowest $m = 19$ modes), exact closed-form trigonometric eigenvalues and eigenvectors, MIC(0) preconditioner vs. unpreconditioned.
   - **Attainable-accuracy mode ($\tau = 0$)**: $1{,}000$ unpreconditioned / $400$ MIC(0) forced iterations in `double` and `single`, measuring matched-iterate recursive vs. exact true residuals at the same iterate $i_{\min}$ as well as final postprocessed residuals.
   - **Performance mode ($\tau = 10^{-8}$)**: 3+ in-session repeats reporting `median [min, max]` wall time, convergence flag, and gated speedup (`lobpcg.m` Rev. 4.19 truthfully returns `failureFlag = 1` on $50^3$: the Rayleigh--Ritz method rotates the columns of a multiple eigenvalue, so the residual norm of a locked one can exceed $\tau$ again).
   - **Subspace error metric**: One-sided RMS Frobenius leakage
     $$e_{\mathrm{sub}}(X, Q_{\mathrm{ref}}) := m^{-1/2}\|X - Q_{\mathrm{ref}}(Q_{\mathrm{ref}}^* X)\|_F,$$
     where $Q_{\mathrm{ref}} \in \mathbb{R}^{n \times d_{\mathrm{ref}}}$ spans all exact modes with $\lambda \le \lambda_m + 100\,\varepsilon_{\mathrm{mach,d}}\max(1, |\lambda_m|)$ (specifically $d_{\mathrm{ref}} = 20$ on $50^3$ for $m = 19$).
2. **Generalized `MikotaPair` ($n \in \{128, 256, 512, 1024, 2048\}, m = 10$)**
   - Tridiagonal stiffness $K$ and diagonal mass $M$ with exact integer eigenvalues $\lambda_j = j^2$. Solved in `double` to $\tau = 10^{-4}$ with both (a) FP32-computed tridiagonal Cholesky factor applied with FP64 solves (`dpbtrs` / `double` sparse) and (b) genuine FP32 triangular solves (`spbtrs` / single-precision bidiagonal substitution).
3. **Standard SPD `Sakurai` Direct ($n = 50, m = 3$) & Inverse ($n \in \{500, 1000\}, m = 3$)**
   - 5-diagonal standard SPD matrix $S$ ($B = I$, exact $\kappa_2(S) = 1.11 \times 10^6$ at $n = 50$) solved unpreconditioned to $\tau = 10^{-9}$, plus largest eigenvalues of $S^{-1}$ ($B = I$) via sparse/banded Cholesky solves with an 8-iteration budget—reporting convergence `Flag` and accuracy `Gate` separately.
4. **Non-$(A,B)$-Invariant Constrained Suite (18 cases)**
   - 2-D/3-D Laplacians, 2-D Q1 generalized FEM with non-diagonal consistent mass matrices, and generalized `MikotaPair` under polynomial non-invariant constraints $Y^* B x = 0$, gating on projected residual, normalized constraint violation, $B$-orthonormality, and eigenvalue error against exact projected dense `eig`.
5. **Deterministic Cross-Language Seeding**: Integer-exact quadratic congruential generator (`modulus = 67108859`, seeds `1732–1735`, `2101–2105`, `2201`, `2301–2302`) producing bit-identical initial vectors across MATLAB, Octave, Python, C/C++, Fortran, Julia, Rust, and Java.
