# SciPy (`scipy.sparse.linalg.lobpcg`)

> Most widely deployed Python CPU production LOBPCG solver; introduced native `float32` support and sticky explicit Gram switching in SciPy 1.4.0 (2019), graceful exit in 1.8.0, and `restartControl`, best-iterate tracking, and final exact Rayleigh--Ritz in 1.10.0.

*(Part of [`python/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`scipy/scipy`](https://github.com/scipy/scipy/blob/main/scipy/sparse/linalg/_eigen/lobpcg/lobpcg.py) |
| **Audited Revision / Reference** | Audited at commit [`769c3277`](https://github.com/scipy/scipy/commit/769c3277) (2026-09-19, lines 1–1109); benchmarked with **SciPy 1.18.1** (2026-08-21) + NumPy 2.5.5 + CPython 3.15.3 (see also post-audit PR `scipy#27283`) |
| **Key Authors / Maintainers** | Robert Cimrman ([`@rc`](https://github.com/rc), original port), Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg), 2019–2023 stability & FP32 overhauls), Evgeni Burovski ([`@ev-br`](https://github.com/ev-br)), Jake Bowhay ([`@j-bowhay`](https://github.com/j-bowhay)), Warren Weckesser ([`@WarrenWeckesser`](https://github.com/WarrenWeckesser)) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | P. Virtanen et al., *SciPy 1.0: Fundamental Algorithms for Scientific Computing in Python*, *Nature Methods* 17(3):261–272 (2020), DOI [`10.1038/s41592-019-0686-2`](https://doi.org/10.1038/s41592-019-0686-2) |

## Directory Structure

```text
scipy/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); real and complex `float32`/`float64` (note: explicit-Gram `float32` trigger historically omitted `complex64`), mixed-precision preconditioners. |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector apps each) via recursive $\widehat{AX}, \widehat{BX}$ updates. |
| **Basis & Orthogonalization** | Explicit $W_{\mathcal{I}} \perp_B X$ projection + single-pass $B$-CholeskyQR (`_b_orthonormalize`); automatic dense `eigh` fallback for small $n - s < 5m$. |
| **Gram Assembly & Rayleigh--Ritz** | Sticky explicit-Gram switch once $\max_j \nu_j \le \varepsilon_{\mathrm{eff}}^{0.6}$ ($\varepsilon_{\mathrm{eff}} = 1$ for `float32`); off-diagonal $G_A$ blocks $X^*(AW_{\mathcal{I}}), X^*\widehat{AP}_{\mathcal{I}}, W_{\mathcal{I}}^*\widehat{AP}_{\mathcal{I}}$ (exact drift derived in Prop. A.2 of *Toward Efficient and Stable LOBPCG*); LAPACK `scipy.linalg.eigh`. |
| **Locking & Stopping** | Out-of-order soft locking; Euclidean residual norm $\le \text{tol}$ (default $\sqrt{\varepsilon}\,n$; `tol <= 0` silently replaced by default — `scipy#27270`). |
| **Failure Recovery & Restarts** | `LinAlgError` drop-$P$ fallback + `restartControl` residual-jump trigger setting permanent `forcedRestart` + `bestblockVectorX` tracking + graceful exit with warnings. |
| **Constraints $Y$ & Final Exact RR** | Invariant linear constraints $Y$ only (`scipy#27265` tracks non-invariant $Y$); **Yes** — final exact Rayleigh--Ritz postprocessing. |
| **Parallelism & API** | NumPy/SciPy `LinearOperator` and sparse CSR/CSC/array CPU API (OpenBLAS/MKL); returns `(lambda, X)` (no `failureFlag`; warns on non-convergence). |

## Verified Findings & Notable Limitations

- Known synchronization issues tracked against `lobpcg.m` Rev. 4.19: `scipy#27264` (caller `X` mutation — fixed in `scipy#27283`), `scipy#27265` (non-invariant $Y$), `scipy#27266` (permanent `forcedRestart` disabling $P$), `scipy#27268` (Gram-conditioning restart preventing spurious Ritz values in `float32`), `scipy#27269` (`maxiter + 1`), `scipy#27270` (`tol = 0`), `scipy#27271` (`_b_orthonormalize` exception — fixed in `scipy#27283`), `scipy#27272` (`check_finite=False`).
- Mixed off-diagonal Gram assembly ($X^*(AW_{\mathcal{I}})$ with $W_{\mathcal{I}}^*\widehat{AP}_{\mathcal{I}}$) has exact drift characterized in Proposition A.2 of *Toward Efficient and Stable LOBPCG*.

## Comparative Assessment

Co-leads production LOBPCG with `lobpcg.m` Rev. 4.19: both preserve 1 block call/iter with sticky explicit-Gram switching, drop-$P$ recovery, and final exact Rayleigh--Ritz. SciPy adds `bestblockVectorX` tracking, automatic small-matrix `eigh` fallback, and `largest=True/False`, while `lobpcg.m` Rev. 4.19 adds consistent off-diagonal Gram assembly, precision-scaled capped `condestG`, `complex64` explicit-Gram coverage, non-permanent refreshes, truthful `failureFlag`, and unified non-invariant constraints $Y$.

## Adoption Recommendations for `uLOBPCG`

Adopt SciPy's **`bestblockVectorX` tracking**, **automatic small-$n$ dense `eigh` fallback**, and **`largest` switch** in `uLOBPCG`, while porting `lobpcg.m` Rev. 4.19's consistent off-diagonal Gram assembly, precision-scaled `condestG` restart, non-permanent operator refreshes, `complex64` handling, and unified non-invariant constraints $Y$ back into SciPy and Python `uLOBPCG`.

## References & PDFs

- P. Virtanen et al. (2020), *Nature Methods* 17(3):261–272, DOI [`10.1038/s41592-019-0686-2`](https://doi.org/10.1038/s41592-019-0686-2).
- Local open-access PDF (CC-BY 4.0): [`pdfs/virtanen2020_scipy10_arxiv_1907.10121.pdf`](pdfs/virtanen2020_scipy10_arxiv_1907.10121.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
