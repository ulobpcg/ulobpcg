# Kokkos Reduced-Precision LOBPCG / MGmol Lineage (Fattebert & Prokopenko, 2026)

*(Part of [`cpp/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Standalone C++/Kokkos prototype code not publicly released (`llnl/mgmol` at `3ef3f9ff` verified not to contain this LOBPCG); audited directly from preprint `arXiv:2612.13335v1` (2026-12-08, not yet peer-reviewed, Sect. 2–4, Algs. 1–4, pp. 4–27) |
| **Authors / Maintainers** | Jean-Luc Fattebert ([`@jeanlucf22`](https://github.com/jeanlucf22)), Andrey Prokopenko ([`@aprokop`](https://github.com/aprokop)) |
| **License** | Preprint open access (CC-BY 4.0); code unavailable |
| **Primary Publication(s)** | J.-L. Fattebert & A. Prokopenko (2026), *On the Numerical Stability and Accuracy of the LOBPCG Algorithm with Reduced Precision Eigenvectors*, Preprint `arXiv:2612.13335v1` |

## LOBPCG Algorithmic Setup Implemented

*(Code unavailable publicly; setup cited directly to `arXiv:2612.13335v1` Algorithms 1–4 and Sections 2–4.)*

- **Problem & Precision**: Smallest $m$ eigenpairs of **standard ($B = I$) real symmetric** operators using four-level mixed precision (Sect. 2–3, Alg. 2–4, pp. 4–12, 25–27):
  - All multivectors ($X, W, P, AX, AW, AP$) stored in **FP32** (`float`).
  - Matrix-free operator $A(\cdot)$ evaluated in **FP64** and cast to **FP32** (Sect. 3.1).
  - Projected Gram matrices $K, M$ accumulated in **FP64** via custom Kokkos `FP32xFP32->FP64` dot-product/GEMM kernels; dense Rayleigh--Ritz solved in **FP64**.
  - Geometric multigrid preconditioner $T$ executed in **`bfloat16`** (or FP32/FP64; IEEE `float16` shown to underflow near convergence, Sect. 3.2–4).
- **Trial Subspace & Operator Cost/Iter**: Three-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ with recursive $AX, AP$ updates (Alg. 2–4, pp. 25–27). Costs **1 block $A$-call** ($\le m$ vectors/iter) plus 1–2 condition-triggered refreshes $AX \gets A(X), AP_{\mathcal{I}} \gets A(P_{\mathcal{I}})$ per solve.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioner $T$ applied to active residuals; BLOPEX-style out-of-order soft locking and Euclidean residual stopping ($\tau = 10^{-6}$ to $3 \times 10^{-5}$, Sect. 4).
- **Orthogonalization & Basis Selection**: Single-pass mixed-precision CholeskyQR (`FP32xFP32->FP64` Gram $V^T V$ followed by FP64 Cholesky and FP32 vector scaling, yielding $\|I - \widehat{Q}^T \widehat{Q}\|_2 = O(\varepsilon_s \kappa_2(V))$, Sect. 3.1); **omits** explicit $W_{\mathcal{I}} \perp X$ projection (Algs. 2–4, pp. 25–27).
- **Gram Assembly & Rayleigh--Ritz**: Always computes **explicit diagonal blocks** of both $K$ and $M$ in FP64 every iteration (Alg. 2, p. 25) and solves generalized FP64 dense Rayleigh--Ritz.
- **Stabilization, Restarts & Failure Recovery**: Refreshes $AX \gets A(X)$ and $AP_{\mathcal{I}} \gets A(P_{\mathcal{I}})$ whenever $\operatorname{cond}_2(M) \ge 10^8$ (Algs. 3–4, pp. 26–27), preserving conjugate directions $P_{\mathcal{I}}$ instead of dropping $P_{\mathcal{I}}$. **No** steepest-descent drop-$P$ restart on Cholesky/RR failure.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no linear constraints $Y$; no final exact Rayleigh--Ritz postprocessing).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Add explicit $W_{\mathcal{I}} \perp X$ projection** before single-pass CholeskyQR to prevent Gram ill-conditioning near convergence.
- **Add steepest-descent drop-$P$ recovery** (and graceful exit) when $M$ fails Cholesky factorization despite an $AX/AP$ refresh, plus **final exact Rayleigh--Ritz** verification and reporting of final orthogonality $\|I - X^T X\|_2$.
- **Run a matched ablation** against stabilized uniform FP32 LOBPCG (Alg. 2.3 with $W \perp X$, explicit Gram, and restarts) rather than comparing only against unstabilized 2007 Alg. 1, to quantify the isolated benefit of `FP32xFP32->FP64` Gram accumulation.

### Missing Functionality
- Generalized Hermitian pencils $B = B^* \succ 0$ and complex Hermitian operators.
- Linear constraints $Y$ (invariant and non-invariant).
- Publicly released open-source repository with reproducible wall-clock benchmarks.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt **condition-triggered operator refreshes ($AX, BX, AP, BP$) that preserve $P_{\mathcal{I}}$** (a cleaner alternative to SciPy's permanent `forcedRestart` or unconditionally dropping $P_{\mathcal{I}}$), and document **`bfloat16` over IEEE `float16`** for 16-bit preconditioners (avoiding `float16` underflow).
- **Adopt in Python prototype**: Support optional **FP64 Gram accumulation** on FP32 multivectors (straightforward via `float64` casts/accumulators in NumPy/PyTorch/CuPy) as an opt-in accuracy enhancement over uniform FP32.
- **Do not adopt**: Omitting $W_{\mathcal{I}} \perp_B X$, steepest-descent drop-$P$ fallback, $B \succ 0$, or final exact Rayleigh--Ritz.

## References & PDFs

- J.-L. Fattebert & A. Prokopenko (2026), Preprint `arXiv:2612.13335v1`.
- Local open-access PDF (CC-BY 4.0): [`pdfs/fattebert2026_reduced_prec_lobpcg_arxiv_2612.13335.pdf`](pdfs/fattebert2026_reduced_prec_lobpcg_arxiv_2612.13335.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
