# `MPLOBPCG` Two-Stage Mixed-Precision LOBPCG (Kressner, Ma, & Shao, 2023)

*(Part of [`cuda/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Paper code not publicly released; audited directly from *Numerical Algorithms* 94(4):1653–1671 (2023) / `arXiv:2302.12528v1` (Sect. 2–5, Algs. 1–3, eqs. (1)–(8), Lemmas 1 & 3, Theorem 2) |
| **Authors / Maintainers** | Daniel Kressner (EPFL), Yuxin Ma (Fudan / Charles Univ.), Meiyue Shao ([`@myshao`](https://github.com/myshao), Fudan Univ.) |
| **License** | arXiv non-exclusive PDF (git-ignored `pdfs/local_pdfs/`); code unavailable |
| **Primary Publication(s)** | D. Kressner, Y. Ma, & M. Shao (2023), *A Mixed Precision LOBPCG Algorithm*, *Numerical Algorithms* 94(4):1653–1671, DOI [`10.1007/s11075-023-01550-9`](https://doi.org/10.1007/s11075-023-01550-9) (`arXiv:2302.12528v1`) |

## LOBPCG Algorithmic Setup Implemented

*(Code unavailable publicly; setup cited directly to `arXiv:2302.12528v1` Algorithms 1–3 and Equations (1)–(8).)*

- **Problem & Precision**: Smallest $m$ eigenpairs of **standard ($B = I$) Hermitian positive definite (HPD)** matrices in real/complex **two-stage mixed precision** targeting full FP64 accuracy ($\tau = 10^{-12}$, Alg. 3, Sect. 3–5):
  - **Preconditioner**: Complete FP32 Cholesky factorization $A_{\mathrm{FP32}} \approx L_l L_l^*$ (Sect. 3.1, eq. (2)) applied in FP32 (`T(R) = L_l^{-*} L_l^{-1} R`).
  - **Stage 1**: Runs FP32 LOBPCG until relative residual reaches $\tau_1 = 5 \times 10^{-6}$ (Alg. 3 lines 2–3, Sect. 5).
  - **Stage 2**: Promotes $X$ to FP64, resets $P = [\,]$, and refines in FP64 LOBPCG (using the same FP32 Cholesky preconditioner + mixed-precision QR) to $\tau_2 = 10^{-12}$ (Alg. 3 lines 4–10).
- **Trial Subspace & Operator Cost/Iter**: Three-block Hetmaniuk--Lehoucq / Duersch mutually orthonormal $[X, W, P]$ with recursive $AX, AP$ updates (Alg. 1, eq. (1)). Costs **1 block $A$-call** ($m$ vectors/iter) + 1 FP32 triangular solve.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioner $T = (L_l L_l^*)^{-1}$ in FP32; **omits soft/hard locking** in Algorithm 3 (all $m$ vectors updated every step); relative residual stopping.
- **Orthogonalization & Basis Selection**:
  - Uses Duersch et al. (2018) Alg. 7 orthogonal $P$-extraction in coefficient space (`ortho` + Householder LQ, Alg. 1 steps 12–16).
  - Introduces **Algorithm 2 mixed-precision QR** (`MPQR`, Sect. 3.2, eqs. (5)–(7), Lemma 3): computes FP32 Householder QR $[Q_l, R_l] = \mathrm{qr}_{\mathrm{FP32}}(W)$, preconditions $W_1 = W R_l^{-1}$ in FP64, and finishes with 1-pass FP64 CholeskyQR on $W_1$ (cutting GPU QR runtime by $25.7\%\text{--}34.5\%$ vs. `cuSOLVER` `DGEQRF`).
- **Gram Assembly & Rayleigh--Ritz**: Standard dense Hermitian Rayleigh--Ritz on explicit $S^* A S$ in FP32 (Stage 1) and FP64 (Stage 2) (Alg. 1 line 10).
- **Stabilization, Restarts & Failure Recovery**: Resets $P = [\,]$ once at Stage 1 $\to$ Stage 2 promotion; no runtime `condestG`, no drop-$P$ recovery, and no operator-drift refresh.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Add soft/hard locking** in Stage 1 and Stage 2 (Alg. 3) to avoid redundant SpMMs and triangular solves on converged columns.
- **Add runtime drop-$P$ recovery, `condestG` monitoring, and final exact Rayleigh--Ritz** so Stage 1 FP32 iterations remain stable when complete Cholesky is replaced by weaker preconditioners.
- **Guard Algorithm 2 `MPQR`** with an automatic fallback to FP64 Householder QR / shifted CholeskyQR2 whenever $\kappa_2(R_l) \gtrsim \varepsilon_s^{-1/2}$ violates Lemma 3's precondition.

### Missing Functionality
- Generalized Hermitian pencils $B = B^* \succ 0$ and indefinite HPD-free matrices $A$ (complete FP32 Cholesky requires explicit HPD $A$ with manageable fill-in).
- Linear constraints $Y$ (invariant and non-invariant) and arbitrary user-supplied/matrix-free preconditioners $T$.
- Publicly released reference source code.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Add an optional **two-stage FP32 $\to$ FP64 warm-start wrapper** generalized to $B \succ 0$, non-invariant constraints $Y$, locking, and arbitrary user preconditioners (since both `lobpcg.m` Rev. 4.19 and SciPy already support uniform FP32 and mixed-precision preconditioners!).
- **Adopt in Python (GPU Array API) prototype**: Offer **Algorithm 2 mixed-precision QR** (guarded by a $\kappa_2(R_l)$ check) as an accelerated FP64 GPU orthogonalizer option for $B = I$.
- **Do not adopt**: Restricting mixed precision to complete FP32 Cholesky of explicit HPD $A$, or omitting locking and $B \neq I$.

## References & PDFs

- D. Kressner, Y. Ma, & M. Shao (2023), DOI [`10.1007/s11075-023-01550-9`](https://doi.org/10.1007/s11075-023-01550-9), `arXiv:2302.12528v1`.
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/kressner2023_mixed_lobpcg_arxiv_2302.12528.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
