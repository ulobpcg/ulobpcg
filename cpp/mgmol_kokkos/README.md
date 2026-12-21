# Kokkos Reduced-Precision LOBPCG / MGmol Lineage (Fattebert & Prokopenko, 2026)

> Performance-portable C++/Kokkos GPU prototype targeting memory-bound real-space Kohn--Sham DFT ($n \le 1.12 \times 10^7$), keeping all multivectors in `float32` while accumulating explicit-diagonal Gram matrices in `float64` (`FP32xFP32->FP64`) and preconditioning with `bfloat16` geometric multigrid.

*(Part of [`cpp/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Standalone Kokkos LOBPCG prototype not yet publicly released; related `MGmol` real-space DFT codebase at [`llnl/mgmol`](https://github.com/llnl/mgmol) (verified at commit `3ef3f9ff`, 2026-12-16, which uses `EigenDMStrategy`/ScaLAPACK rather than this standalone Kokkos LOBPCG) |
| **Audited Revision / Reference** | Audited from preprint `arXiv:2612.13335v1` (2026-12-08, not yet peer-reviewed, Sect. 2–4, Algs. 1–4, pp. 4–27) |
| **Key Authors / Maintainers** | Jean-Luc Fattebert ([`@jeanlucf22`](https://github.com/jeanlucf22)), Andrey Prokopenko ([`@aprokop`](https://github.com/aprokop)) |
| **License** | Preprint open access (CC-BY 4.0 on arXiv); standalone code not publicly released |
| **Primary Publication(s)** | J.-L. Fattebert & A. Prokopenko, *On the Numerical Stability and Accuracy of the LOBPCG Algorithm with Reduced Precision Eigenvectors*, Preprint `arXiv:2612.13335v1` (December 8, 2026) |

## Directory Structure

```text
mgmol_kokkos/
├── README.md        # This architectural audit, comparative assessment, and adoption guide
├── src/             # Source pointers, audited excerpts, patches, or adapters
├── tests/           # Parity, precision, and regression tests
├── benchmarks/      # Reproducible accuracy and timing harnesses
├── docs/            # Line-by-line audit notes and issue tracking
├── papers/          # TeX notes and BibTeX references
└── pdfs/            # Open-access PDFs and git-ignored local_pdfs/
```

## Architecture & Algorithmic Profile

| Dimension | Audited Behavior |
| :--- | :--- |
| **Pencil & Precision** | **Standard ($B = I$) real symmetric only**; 4-level mixed precision: FP32 multivectors ($X, W, P, AX, AW, AP$), FP64 matrix-free $A(\cdot)$ cast to FP32, FP64 Gram/RR via custom Kokkos `FP32xFP32->FP64` GEMMs, and `bfloat16` (or FP32/FP64) geometric multigrid preconditioner. |
| **Operator Cost / Iter** | **1 block $A$-call** ($\le m$ vector apps) plus occasional condition-triggered refreshes $AX \gets A(X), AP_{\mathcal{I}} \gets A(P_{\mathcal{I}})$ (1–2 times/solve). |
| **Basis & Orthogonalization** | Single-pass mixed-precision CholeskyQR ($\|I - \widehat{Q}^T \widehat{Q}\|_2 = O(\varepsilon_s \kappa_2(V))$); **omits** $W_{\mathcal{I}} \perp X$ projection. |
| **Gram Assembly & Rayleigh--Ritz** | Explicit diagonal blocks of $K$ and $M$ recomputed every iteration in FP64 (Alg. 2); FP64 dense Rayleigh--Ritz. |
| **Locking & Stopping** | Out-of-order soft locking (BLOPEX 2007 style); residual norm stopping ($\tau = 10^{-6}$ to $3 \times 10^{-5}$). |
| **Failure Recovery & Restarts** | Refreshes $AX, AP_{\mathcal{I}}$ whenever $\kappa_2(M) \ge 10^8$ (Algs. 3–4, preserving $P_{\mathcal{I}}$); **no** steepest-descent drop-$P$ restart on Cholesky/RR failure. |
| **Constraints $Y$ & Final Exact RR** | **None** (no linear constraints $Y$); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | C++/Kokkos GPU kernels benchmarked on NVIDIA H100 up to $\text{Li}_{40}$ ($n = 1.12 \times 10^7, m = 61$). |

## Verified Findings & Notable Limitations

- Demonstrates that IEEE `float16` multigrid suffers underflow ($x_{\min} \approx 6.1 \times 10^{-5}$) near convergence, whereas `bfloat16` matches FP64 iteration counts.
- Reports breakdown of uniform FP32 LOBPCG only for an unstabilized 2007 baseline (Alg. 1) omitting $W \perp X$, explicit diagonal Gram matrices, and restarts—whereas stabilized uniform FP32 `lobpcg.m` runs stably for 1,000 iterations at $\tau = 0$. Isolating the accuracy gain of `FP32xFP32->FP64` Gram accumulation over stabilized uniform FP32 requires a matched ablation.
- Does not report eigenvector orthogonality errors or wall-clock speedups, and omits $B \neq I$, complex Hermitian problems, drop-$P$ restarts, and constraints $Y$.

## Comparative Assessment

Independently converges on two key stabilization ideas of `lobpcg.m`/SciPy (explicit diagonal Gram blocks and $\kappa(M)$-triggered refreshes) while halving GPU multivector memory and validating `bfloat16` multigrid. However, it requires non-standard `FP32xFP32->FP64` GEMM kernels and omits $W \perp_B X$, $B \neq I$, restarts, constraints $Y$, and final exact RR.

## Adoption Recommendations for `uLOBPCG`

Adopt three mechanisms in `uLOBPCG`: (1) optional **FP64 Gram accumulation** on FP32 multivectors whenever vendor BLAS exposes mixed-accumulation GEMMs; (2) **condition-triggered operator refreshes that preserve $P_{\mathcal{I}}$** (improving on SciPy's permanent `forcedRestart`); and (3) **`bfloat16` over IEEE `float16`** for 16-bit preconditioners. Retain $W \perp_B X$, $B \succ 0$, steepest-descent restarts, and final exact RR.

## References & PDFs

- J.-L. Fattebert & A. Prokopenko (2026), Preprint `arXiv:2612.13335v1`.
- Local open-access PDF (CC-BY 4.0): [`pdfs/fattebert2026_reduced_prec_lobpcg_arxiv_2612.13335.pdf`](pdfs/fattebert2026_reduced_prec_lobpcg_arxiv_2612.13335.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
