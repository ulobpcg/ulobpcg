# MFDn (Many-Fermion Dynamics — Nuclear CI LOBPCG)

*(Part of [`fortran/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Collaboration codebase not publicly released; audited directly from M. Shao et al. (2018), `arXiv:1609.01689v3` (*Comput. Phys. Commun.* 222:1–13, Sect. 3–4, Alg. 1, eqs. (6)–(13), Footnote 5 p. 17) |
| **Authors / Maintainers** | Meiyue Shao ([`@myshao`](https://github.com/myshao)), H. Metin Aktulga, Chao Yang ([`@chaolbl`](https://github.com/chaolbl)), Esmond G. Ng, Pieter Maris, James P. Vary |
| **License** | Collaboration software; arXiv non-exclusive PDF in git-ignored `pdfs/local_pdfs/` |
| **Primary Publication(s)** | M. Shao et al. (2018), *Comput. Phys. Commun.* 222:1–13, DOI [`10.1016/j.cpc.2017.09.004`](https://doi.org/10.1016/j.cpc.2017.09.004) (`arXiv:1609.01689v3`) |

## LOBPCG Algorithmic Setup Implemented

*(Code unavailable publicly; setup cited directly to `arXiv:1609.01689v3` Algorithm 1, Sections 3–4, Equations (6)–(13), and Footnote 5.)*

- **Problem & Precision**: Smallest $k$ eigenpairs of **standard ($B = I$) real symmetric** sparse Hamiltonians ($H x = \lambda x$) using **mixed precision** (Footnote 5, p. 17): the sparse Hamiltonian $H$ is stored in **FP32**, so SpMM ($H W$) and preconditioning ($T R$) run in **FP32**, whereas block inner products, orthogonalization, Rayleigh--Ritz, and linear basis combinations run in **FP64**.
- **Trial Subspace & Operator Cost/Iter**: Three-block Hetmaniuk--Lehoucq mutually orthonormal basis $S = [X, W, P]$ with recursive updates of $H X, H P$ (Alg. 1, Sect. 3.1, eqs. (6)–(8)). Costs **1 block $H$-SpMM** (width $\le k_{\mathrm{act}}$) per iteration using symmetric Compressed Sparse Blocks (CSB).
- **Preconditioning, Residual, Stopping & Locking**:
  - Diagonal / block-diagonal shifted preconditioner $T_i = (M - \mu_i I)^{-1}$ governed by **four heuristic shift rules** (Sect. 4.3, p. 17): (1) no preconditioning during the first 3 iterations; (2) skip preconditioning while the relative residual of $(\lambda_1, x_1)$ exceeds $10^{-1}$; (3) set per-vector shift $\mu_i = \theta_i - 2\|r_i\|_2 / \|x_i\|_2$ (bounding $\mu_i$ below the true eigenvalue); (4) fall back to $\mu_i = \mu_{i-1}$ if the shifted diagonal block is indefinite.
  - Soft locking with guard vectors ($m > k$ extra columns, Sect. 3.2) and relative residual stopping.
- **Orthogonalization & Basis Selection**: Hetmaniuk--Lehoucq full mutual orthonormalization $W \perp [X, P]$ using SVQB (`svqb`, Sect. 3.3, eqs. (9)–(13)) and coefficient-space orthogonalization of $P \perp X_{\mathrm{new}}$ (precursor to Duersch et al. 2018).
- **Gram Assembly & Rayleigh--Ritz**: Explicit projected $S^T H S$ in FP64 solved via standard dense LAPACK `DSYEV` (Alg. 1 line 10).
- **Stabilization, Restarts & Failure Recovery**: SVQB regularization against near-linear dependence (Sect. 3.3); no explicit `condestG` monitor or steepest-descent drop-$P$ recovery documented.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** documented (no constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Add steepest-descent drop-$P$ fallback** and **final exact Rayleigh--Ritz** (with fresh FP64/FP32 $H X$) to quantify and eliminate recursive drift when $H W$ is evaluated in FP32 while $X$ is stored in FP64.
- **Upgrade SVQB to rank-revealing `svqbDrop` + Householder LQ for $P$** (Duersch et al. 2018) to guard against rank collapse at larger block widths.

### Missing Functionality
- Generalized pencils $B = B^* \succ 0$, complex Hermitian operators, and linear constraints $Y$.
- Public open-source release of the standalone LOBPCG module.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt MFDn's **residual-guarded per-eigenpair shift rule** ($\mu_i = \theta_i - 2\|r_i\|_2/\|x_i\|_2$, skipped during early large-residual iterations) as a clean recipe for building dynamic shifted-diagonal/block-diagonal preconditioners (`precondprep!`), and validate **FP32 operator storage with FP64 multivectors** (mixed-precision $A$-matvec) in benchmarks.
- **Do not adopt**: Omitting final exact Rayleigh--Ritz when mixing FP32 SpMM with FP64 multivectors (since FP32 $H W$ bounds attainable residual accuracy at $O(\varepsilon_s \|H\|)$ unless checked!).

## References & PDFs

- M. Shao et al. (2018), DOI [`10.1016/j.cpc.2017.09.004`](https://doi.org/10.1016/j.cpc.2017.09.004), `arXiv:1609.01689v3`.
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/shao2018_mfdn_lobpcg_arxiv_1609.01689.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
