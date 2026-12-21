# Language-Agnostic Theory, Algorithms, and Code-Unavailable Literature (`agnostic/`)

Mathematical foundations, convergence theory, finite-precision perturbation analyses, language-agnostic pseudocode specifications, benchmark problem definitions, survey manuscripts, and published **LOBPCG** papers whose source code is either language-unspecified or not publicly released.

## Directory Structure

```text
agnostic/
├── README.md        # This comprehensive synthesis, paper catalog, and design trade-off matrix
├── algorithms/      # Language-agnostic pseudocode specifications (Baseline 2007, Stabilized Prod., uLOBPCG, Non-Invariant Y)
├── benchmarks/      # Language-agnostic benchmark problem specifications (3-D Laplacian, MikotaPair, Sakurai, Constrained FEM)
├── docs/            # Cross-paper comparative assessments, finite-precision proofs summary, open research problems
├── papers/          # Cross-language LaTeX manuscripts, verified BibTeX bibliography, and errata
└── pdfs/            # Open-access author manuscripts/preprints & git-ignored local_pdfs/ for publisher PDFs
```

## Foundational & Surveyed Literature Catalog

*(Verified GitHub aliases are listed alongside authors where confirmed via public GitHub profiles/commits; authors without a verified public personal GitHub account are explicitly noted.)*

### Foundational Theory & Algorithms
1. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2001)**, *Toward the Optimal Preconditioned Eigensolver: Locally Optimal Block Preconditioned Conjugate Gradient Method*, *SIAM J. Sci. Comput.* 23(2):517–541, DOI [`10.1137/S1064827500366124`](https://doi.org/10.1137/S1064827500366124) (Report UCD-CCM 149, 2000; [open-access PDF](pdfs/knyazev2000_ucdccm149_lobpcg.pdf)).
   - Introduced mathematical LOBPCG (Sect. 5, Alg. 5.1) and highlighted finite-precision near-rank-deficiency of $[X^{(i)}, W^{(i)}, P^{(i)}]$.
2. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) & K. Neymeyr** *(K. Neymeyr: no verified public personal GitHub handle)* **(2003, 2009)** — Sharp geometric convergence theory:
   - *A Geometric Theory for Preconditioned Inverse Iteration. III. A Short and Sharp Convergence Estimate for Generalized Eigenvalue Problems*, *Linear Algebra Appl.* 358:95–114 (2003), DOI [`10.1016/S0024-3795(02)00451-X`](https://doi.org/10.1016/S0024-3795(02)00451-X).
   - *Gradient Flow Approach to Geometric Convergence Analysis of Preconditioned Eigensolvers*, *SIAM J. Matrix Anal. Appl.* 31(2):621–628 (2009), DOI [`10.1137/08071853X`](https://doi.org/10.1137/08071853X).
3. **U. L. Hetmaniuk & R. B. Lehoucq** *(no verified public personal GitHub handles)* **(2006)**, *Basis Selection in LOBPCG*, *J. Comput. Phys.* 218(1):324–332, DOI [`10.1016/j.jcp.2006.02.007`](https://doi.org/10.1016/j.jcp.2006.02.007).
   - Identified four exact-arithmetic rank-deficiency mechanisms (Sect. 3.1–3.4), proved empirically the $O(u\,\kappa_2(G_B))$ orthogonality bound of Cholesky-reduced pencils (Sect. 2.2), and introduced full mutual $B$-orthonormalization $W \perp_B [X, P]$ paired with $O(m^3)$ implicit orthogonalization of $P$ against $X_{\mathrm{new}}$ (Alg. 2, steps 7 & 13).
4. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov ([`@evgueni-ovtchinnikov`](https://github.com/evgueni-ovtchinnikov))** *(Argentati & Lashuk: no verified public personal GitHub handles)* **(2007)**, *Block Locally Optimal Preconditioned Eigenvalue Xolvers (BLOPEX) in hypre and PETSc*, *SIAM J. Sci. Comput.* 29(5):2224–2239, DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) (`arXiv:0705.2626v1`; [open-access PDF](../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf)).
   - Established the 2007 BLOPEX baseline (Alg. 2.2) with soft locking, single-pass $B$-CholeskyQR, and implicit Gram matrices.

### Recent Research Papers (Code Publicly Unavailable or Language-Agnostic Formulations)
5. **J. A. Duersch, M. Shao ([`@myshao`](https://github.com/myshao)), C. Yang ([`@chaolbl`](https://github.com/chaolbl)), & M. Gu** *(Duersch & Gu: no verified public personal GitHub handles)* **(2018)**, *A Robust and Efficient Implementation of LOBPCG*, *SIAM J. Sci. Comput.* 40(5):C655–C676, DOI [`10.1137/17M1129830`](https://doi.org/10.1137/17M1129830) (`arXiv:1704.07458v3`). *(Standalone paper code not publicly archived; design later partially adopted in PyTorch and `LOBPCGEigensolver.jl`.)*
   - Large-block ($m \le 1200$) DFT regime: rank-revealing `orthoDrop`/`svqbDrop` (Algs. 5–6), Householder LQ basis selection for $P$ (Alg. 7), irreversible `Skip-Ortho`, in-order soft locking with guard vectors, backward-stable scale-invariant stopping criterion, and NUMA row-chunked GEMMs. Tested in FP64 at $\tau = 10^{-4}$ only; omits `explicitGramFlag`, FP32, and constraints $Y$.
6. **D. Kressner, Y. Ma, & M. Shao ([`@myshao`](https://github.com/myshao))** *(Kressner & Ma: no verified public personal GitHub handles)* **(2023)**, *A Mixed Precision LOBPCG Algorithm*, *Numerical Algorithms* 94(4):1653–1671, DOI [`10.1007/s11075-023-01550-9`](https://doi.org/10.1007/s11075-023-01550-9) (`arXiv:2302.12528v1`). *(Paper code not publicly released.)*
   - Two-stage FP32$\to$FP64 refinement targeting FP64 accuracy ($\tau = 10^{-12}$) for standard HPD problems ($B = I$) via complete FP32 Cholesky preconditioning (Alg. 3) and mixed-precision QR (Alg. 2). Omits $B \neq I$, soft locking, and constraints $Y$.
7. **T. Nottoli ([`@tnottoli`](https://github.com/tnottoli)), I. Giannì ([`@i-gianni`](https://github.com/i-gianni)), A. Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), & F. Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)) (2023)**, *A Robust, Open-Source Implementation of the Locally Optimal Block Preconditioned Conjugate Gradient for Large Eigenvalue Problems in Quantum Chemistry*, *Theor. Chem. Acc.* 142(8):69, DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y) (`arXiv:2305.06668v1`; [CC-BY 4.0 PDF](../fortran/diaglib/pdfs/nottoli2023_tca_oa_ccby4.pdf)). *(Open-source codes tracked in [`../fortran/diaglib/`](../fortran/diaglib/README.md) and [`../julia/lobpcgeigensolver_jl/`](../julia/lobpcgeigensolver_jl/README.md).)*
   - Parameter-lean HL shifted iterated CholeskyQR2 (Algs. 1–3) for tight-tolerance quantum chemistry.
8. **T. Ma, S. Sun, F. Zheng, & P. Chen** *(no verified public personal GitHub handles)* **(2025)**, *A Projection Strategy for Improving the Preconditioner in the LOBPCG*, *Int. J. Appl. Math. Comput. Sci.* 35(2):281–292, DOI [`10.61822/amcs-2025-0020`](https://doi.org/10.61822/amcs-2025-0020) ([open-access PDF](../c/slepc/pdfs/ma2025_amcs_projection_lobpcg_oa.pdf)). *(PETSc/SLEPc modification not publicly released.)*
   - Oblique minimum-2-norm-residual projection recycling $\tilde{w} = w_m + V_{\mathrm{prev}}(U_{\mathrm{prev}}^T U_{\mathrm{prev}})^\dagger U_{\mathrm{prev}}^T r_m$ (Alg. 2) for inner-outer truncated-PCG preconditioning at zero extra SpMVs. Produces an iteration-varying nonsymmetric preconditioner lacking convergence theory; tested in FP64 at $\tau = 10^{-3}$ only.
9. **J.-L. Fattebert ([`@jeanlucf22`](https://github.com/jeanlucf22)) & A. Prokopenko ([`@aprokop`](https://github.com/aprokop)) (2026, preprint)**, *On the Numerical Stability and Accuracy of the LOBPCG Algorithm with Reduced Precision Eigenvectors*, `arXiv:2612.13335v1` (December 8, 2026; not yet peer-reviewed; standalone code not publicly released; [CC-BY 4.0 PDF](../cpp/mgmol_kokkos/pdfs/fattebert2026_reduced_prec_lobpcg_arxiv_2612.13335.pdf)).
   - Memory-bound real-space DFT ($B = I$): FP32 multivectors throughout, FP64 matrix-free $A(\cdot)$ cast to FP32, explicit diagonal Gram matrices accumulated in FP64 via custom Kokkos `FP32xFP32->FP64` GEMMs, `bfloat16` geometric multigrid, and $\operatorname{cond}_2(M) \ge 10^8$ refreshes of $AX, AP_{\mathcal{I}}$ (Algs. 2–4).
10. **M. Zhou & K. Neymeyr** *(no verified public personal GitHub handles)* **(2026)**, *Toward Genuine Efficiency and Cluster Robustness of Preconditioned CG-like Eigensolvers*, *Numer. Linear Algebra Appl.* 33(2):e70078, DOI [`10.1002/nla.70078`](https://doi.org/10.1002/nla.70078) (`arXiv:2601.04429v1`; [CC-BY-NC-ND 4.0 PDF](../octaveMATLAB/zhou_neymeyr_2026/pdfs/zhou2026_cluster_lobpcg_arxiv_2601.04429.pdf)). *(Research scripts not publicly packaged as a library.)*
    - Single-vector ($m = 1$) generalized eigensolvers `LOPCGa` (Alg. 2.3) and peak-triggered minimum-residual augmented `TPCGa` (Alg. 4.2) mitigating cluster staircase delays under weak preconditioners.

### 2026 Companion Synthesis & Constraints Manuscripts
11. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Toward Efficient and Stable LOBPCG* (SIAM SISC style; [`../docs/paper/main.pdf`](../docs/paper/main.pdf)).
    - Documents seven post-2007 production stabilization mechanisms with novelty/priority verification, proves constructive implicit-Gram definiteness bounds (Proposition A.1) and exact 2-/3-block $A$- and $B$-Gram drift identities for `lobpcg.m` and SciPy (Proposition A.2), reviews all six recent papers and 16 directly audited open-source codebases, and reports reproducible benchmarks with matched-iterate residual histories.
12. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Non-Invariant Linear Constraints in LOBPCG* (SIAM SISC style, 15 pages).
    - Proves why conventional deflation breaks down under non-$(A,B)$-invariant linear constraints $Y^* B x = 0$, establishes exact properties of the unified primal–dual Schur-complement formulation, and reports 18-case 5-repeat benchmarks.

## Design Trade-Off Matrix (Summary)

| Problem Regime | Recommended Mechanisms | Trade-Offs & Limitations |
| :--- | :--- | :--- |
| Moderate block ($m \lesssim 50$), standard or generalized $B \succ 0$, FP64 or FP32 | Production SciPy / `lobpcg.m` (Alg. 2.3): $W \perp_B X$, sticky explicit Gram, Cholesky RR, drop-$P$ restart, final exact RR | 1 block call/iter + standard BLAS; 1-pass $B$-CholeskyQR can lose rank for very large $m$ or severe $\kappa_2(B)$. |
| Large block ($m \ge 100$) or $\kappa_2(B) \gg 10^4$ (FP64) | Duersch et al. (2018): `svqbDrop`, Householder LQ for $P$, in-order locking, scale-invariant stopping | Avoids dropping $P$ and missed eigenpairs; higher orthogonalization complexity; omits explicit-Gram switch & FP32. |
| Tight-$\tau$ quantum chemistry / DFT ($B = I$ or mild $B \succ 0$) | Nottoli et al. (2023): shifted CholeskyQR2 + GS / rank-revealing QR/SVD fallback | 1 block call/iter + standard dense RR + low memory vs. Davidson; needs generalized explicit-Gram & final exact RR safeguards. |
| Inner-outer truncated-PCG preconditioning | Ma et al. (2025): opt-in oblique-projection inner-Krylov recycling | Rescues truncated-PCG stalls at 0 extra SpMVs; nonsymmetric iteration-varying $T$, lacks convergence theory. |
| FP64 target accuracy with fast FP32 factorization | Mixed-precision preconditioner in SciPy/`lobpcg.m`, or Kressner et al. (2023) two-stage refinement + mixed QR | FP64 accuracy at FP32 preconditioner cost; complete FP32 Cholesky requires explicit $A$ with manageable fill-in. |
| Memory-capacity-bound large 3-D PDE / DFT ($B = I$) | Uniform FP32 in SciPy/`lobpcg.m` (standard BLAS) vs. FP32 vecs + FP64 Gram + BF16 MG (Fattebert & Prokopenko 2026) | Both halve vector memory; FP64 Gram requires non-standard `FP32xFP32->FP64` GEMM (matched ablation needed to isolate gain). |
| Single-vector ($m = 1$) with cluster size $c > m$ and weak $T$ | Zhou & Neymeyr (2026): temporal augmentation (`LOPCGa` / `TPCGa`) | Reduces staircase delays at minimal memory; currently $m = 1$ only, requires lower bound $\sigma < \lambda_1$. |
| General non-$(A,B)$-invariant linear constraints $Y^* B x = 0$ | `lobpcg.m` Rev. 4.19 unified primal–dual formulation (Knyazev 2026 companion manuscript) | Exact projected residuals, HPD Schur preconditioner $P_T T P_T^*$, zero-matvec drift control; not yet ported outside MATLAB/Octave. |
