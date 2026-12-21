# PyTorch (`torch.lobpcg`)

> Device-agnostic CPU/GPU batched tensor LOBPCG implementation featuring Duersch et al. (2018) `method="ortho"` orthogonalization, in-order hard locking, iteration `tracker` callbacks, and custom reverse-mode automatic differentiation through eigenspace sensitivities.

*(Part of [`python/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`pytorch/pytorch`](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py) |
| **Audited Revision / Reference** | Audited at commit [`ff41e4ae`](https://github.com/pytorch/pytorch/commit/ff41e4ae) (2026-07-29, lines 14–120, 785–1169) |
| **Key Authors / Maintainers** | Pearu Peterson ([`@pearu`](https://github.com/pearu), initial `torch/_lobpcg.py` commit 2020-03-11) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | A. Paszke et al., *PyTorch: An Imperative Style, High-Performance Deep Learning Library*, *NeurIPS* 32 (2019), `arXiv:1912.01703` |

## Directory Structure

```text
pytorch/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); real `float32`/`float64` (batched 3-D tensors supported on CPU and CUDA/ROCm GPUs). |
| **Operator Cost / Iter** | **2 block $A$-calls** (`A @ S` width $\le 3m$ + `A @ X` width $m$, totaling **$\le 4m$ equivalent vector apps**) and analogously **2 block $B$-calls ($\le 4m$ vecs)** — no $AX/BX$ reuse. |
| **Basis & Orthogonalization** | Defaults to `method="ortho"` implementing Duersch et al. (2018) SVQB (`_svqb`) + Householder-based $P$ orthogonalization (`_get_ortho`); also supports `method="basic"`. |
| **Gram Assembly & Rayleigh--Ritz** | Full explicit $S^* A S$ and $S^* B S$ recomputed every step; dense `eigh` (or Cholesky-reduced `eigh` in `method="basic"`). |
| **Locking & Stopping** | In-order hard locking with Duersch et al.'s backward-stable scale-invariant stopping criterion (Eq. 3.1 of *Toward Efficient and Stable LOBPCG*). |
| **Failure Recovery & Restarts** | No steepest-descent drop-$P$ restart, no `condestG` monitor, no operator-drift refresh. |
| **Constraints $Y$ & Final Exact RR** | **None** (no linear constraints $Y$); **No** final exact Rayleigh--Ritz postprocessing. |
| **Parallelism & API** | Batched PyTorch tensors on CPU/GPU, custom `autograd.Function` reverse-mode sensitivities (lines 14–120), `tracker` iteration callbacks, `largest=True/False`. |

## Verified Findings & Notable Limitations

- Discarding recursive $AX/BX$ updates eliminates recursive drift but multiplies operator cost by $3\text{--}4\times$ per iteration on expensive sparse or matrix-free operators.
- Custom implicit/adjoint backward pass (`LOBPCGAutogradFunction`, lines 14–120) differentiates converged eigenpairs without backpropagating through every solver step.
- Lacks linear constraints $Y$, steepest-descent fallback restarts, and explicit-Gram FP32 recovery.

## Comparative Assessment

Surpasses `lobpcg.m` and SciPy in differentiability, batched GPU tensor ergonomics, in-order hard locking, and scale-invariant stopping, but incurs up to $4\times$ higher operator application cost per iteration and omits constraints $Y$ and drop-$P$ stability recovery.

## Adoption Recommendations for `uLOBPCG`

Adopt PyTorch's **batched device-agnostic tensor API**, **implicit/adjoint reverse-mode differentiation hooks**, and **lightweight `tracker` iteration callbacks** in `uLOBPCG`, while retaining 1-block-call recursive $AX/BX$ reuse and all seven post-2007 stabilization safeguards.

## References & PDFs

- Upstream source: [`torch/_lobpcg.py`](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py).
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/paszke2019_pytorch_arxiv_1912.01703.pdf` (`arXiv:1912.01703`).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
