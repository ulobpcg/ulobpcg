# CuPy (`cupyx.scipy.sparse.linalg.lobpcg`)

> GPU-resident Python LOBPCG port mirroring the SciPy 1.4.0 era with one-block-call operator reuse, sticky explicit-Gram switching, and minimal host–device synchronization.

*(Part of [`python/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`cupy/cupy`](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py) |
| **Audited Revision / Reference** | Audited at commit [`216394dc`](https://github.com/cupy/cupy/commit/216394dc) (2025-06-05, lines 136, 469–661) |
| **Key Authors / Maintainers** | [`@venkywonka`](https://github.com/venkywonka) (initial & primary port), Masayuki Takagi ([`@takagi`](https://github.com/takagi)), Kenichi Maehashi ([`@kmaehashi`](https://github.com/kmaehashi)) |
| **License** | MIT |
| **Primary Publication(s)** | R. Okuta, Y. Unno, D. Nishino, S. Hido, & C. Loomis, *CuPy: A NumPy-Compatible Library for NVIDIA GPU Calculations*, *NeurIPS Workshop on LearningSys* (2017) |

## Directory Structure

```text
cupy/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); `float32`/`float64` on CUDA/ROCm GPUs (complex path affected by missing conjugation bug at line 136). |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector apps each) via recursive $AX/BX$ reuse. |
| **Basis & Orthogonalization** | Explicit $W_{\mathcal{I}} \perp_B X$ projection + single-pass $B$-CholeskyQR. |
| **Gram Assembly & Rayleigh--Ritz** | Sticky explicit-Gram switching on `float32`/$10^{-8}$ (SciPy 1.4 era); manual Cholesky-reduced Rayleigh--Ritz computed via explicit matrix inversion `cupy.linalg.inv` instead of triangular solves (`trsm`). |
| **Locking & Stopping** | Out-of-order soft locking; Euclidean residual norm stopping. |
| **Failure Recovery & Restarts** | Single drop-$P$ retry before raising `ValueError`; lacks SciPy 1.8–1.10 graceful exit, `restartControl`, and `bestblockVectorX` tracking. |
| **Constraints $Y$ & Final Exact RR** | Invariant linear constraints $Y$ only; **No** final exact Rayleigh--Ritz (explicitly marked `# Future work` at lines 655–661). |
| **Parallelism & API** | Single-GPU CUDA/ROCm via CuPy sparse matrices and `LinearOperator`; SciPy-compatible signature. |

## Verified Findings & Notable Limitations

- Line 136 computes `linalg.inv(VBV.T)` using plain transpose `.T` without complex conjugation, breaking complex Hermitian generalized problems.
- Uses explicit `linalg.inv` on Cholesky factors rather than `trsm`, degrading stability and speed relative to triangular solves.
- Carries a 4–6 year stability gap behind SciPy 1.18 and `lobpcg.m` Rev. 4.19 (no graceful exit, no `restartControl`, no best-iterate tracking, no final exact RR, no non-invariant $Y$).

## Comparative Assessment

Demonstrates that the low-cost 1-block-call architecture and sticky explicit-Gram trigger of `lobpcg.m`/SciPy map cleanly onto GPUs with minimal host–device traffic, but falls far behind current SciPy/`lobpcg.m` on finite-precision safeguards and complex correctness.

## Adoption Recommendations for `uLOBPCG`

Adopt CuPy's **GPU-resident tall-skinny multivector layout** via a single Python Array API codebase (running identically on NumPy, CuPy, PyTorch, and JAX), replacing `linalg.inv` with triangular solves (`trsm`) and fixing complex conjugation so GPU users inherit all seven safeguards automatically.

## References & PDFs

- Upstream source: [`cupyx/scipy/sparse/linalg/_lobpcg.py`](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
