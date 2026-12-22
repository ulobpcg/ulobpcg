# Python LOBPCG Implementations (`python/`)

Python CPU and GPU implementations, test suites, benchmarks, source-code audits, and ecosystem integrations for **LOBPCG**.

## Directory Structure

```text
python/
├── README.md                 # This overview, 6-implementation comparison matrix, and adoption roadmap
├── src/                      # Unified uLOBPCG Python (Array API) sources and upstream patch prototypes
├── tests/                    # Unified uLOBPCG unit, mixed-precision, constraint, and SciPy-parity tests
├── benchmarks/               # Cross-solver Python/SciPy/PyTorch/CuPy/JAX benchmark suites
├── docs/                     # Language-level audits, SciPy sync tracker (`scipy#27264`–`27272`), API specs
├── papers/                   # Python-anchored TeX notes and manuscripts
├── pdfs/                     # Language-level open-access PDFs & git-ignored local_pdfs/
├── scipy/                    # SciPy (`scipy.sparse.linalg.lobpcg`)
├── pytorch/                  # PyTorch (`torch.lobpcg`)
├── cupy/                     # CuPy (`cupyx.scipy.sparse.linalg.lobpcg`)
├── jax/                      # JAX (`jax.experimental.sparse.linalg.lobpcg_standard`)
├── ngsolve/                  # Netgen/NGSolve Python `LOBPCG` over C++ `MultiVector`
└── scikit_learn_pyamg/       # `scikit-learn` + `PyAMG` spectral embedding pipeline
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Audited Open-Source Implementations

| Implementation | Audited Commit & Date | Key Authors / Maintainers | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**SciPy**](scipy/README.md) | `scipy/scipy` [`769c3277`](https://github.com/scipy/scipy/commit/769c3277) (2026-09-19; bench SciPy 1.18.1; [PDF](scipy/pdfs/virtanen2020_scipy10_arxiv_1907.10121.pdf)) | `@rc`, `@lobpcg`, `@ev-br`, `@j-bowhay`, `@WarrenWeckesser` | 1 $A$, 1 $B$ ($\le m$ each) | $W \perp_B X$ + 1-pass $B$-CholeskyQR | Sticky explicit ($\varepsilon^{1/2}$, omits `complex64`); `eigh` + drop $P$ + perm. `forcedRestart`; FP32/FP64/mixed | Invariant $Y$ / **Yes** |
| [**PyTorch**](pytorch/README.md) | `pytorch/pytorch` [`ff41e4ae`](https://github.com/pytorch/pytorch/commit/ff41e4ae) (2026-07-29) | `@pearu` | 2 $A$, $\ge 2$ $B$ ($\le 4m$ each) | `ortho`: SVQB + Househ. $P$ (**ignores `iK` & skips step-0 `E`!**) | Full explicit $S^T A S$; `symeig`; batched GPU + autograd; real FP32/FP64 | None / No |
| [**CuPy**](cupy/README.md) | `cupy/cupy` [`216394dc`](https://github.com/cupy/cupy/commit/216394dc) (2025-06-05) | `@venkywonka`, `@takagi`, `@kmaehashi` | 1 $A$, 1 $B$ ($\le m$ each) | $W \perp_B X$ + 1-pass $B$-CholeskyQR (**`.max()` missing `abs()`, `.conj()` bug L136**) | Sticky explicit (SciPy 1.4); `linalg.inv` Chol. RR; `1e-15` tol; `maxiter+1`; GPU FP32/FP64 | Invariant $Y$ / No |
| [**JAX**](jax/README.md) | `jax-ml/jax` [`ee6cce56`](https://github.com/jax-ml/jax/commit/ee6cce56) (2026-05-07) | `@vlad17`, `@jakevdp`, `@hawkinsp` | 2 $A$ ($4m$ vecs; $B = I$) | 2$\times$CGS + 2$\times$SVQB + norm drop ($<0.99$) + QR $P$ + `_extend_basis` | Full explicit $S^T A S$; `eigh`; `reltol` missing `abs(theta)`; static-shape XLA | None (no $T$, largest only) / No |
| [**NGSolve**](ngsolve/README.md) | `NGSolve/ngsolve` [`b508c813`](https://github.com/NGSolve/ngsolve/commit/b508c813) (2026-12-18, `python/eigenvalues.py` L129–182) | `@JSchoeberl` | 2 $A$, 2 $M$ ($4m$ each) | $[X^{(i)}, X^{(i-1)}, W^{(i)}]$ + C++ `Orthogonalize(matm)` | Full explicit `scipy.linalg.eigh`; fixed `maxit` ($\lambda^{(0)}=1$, no tol/lock); real/complex FP64 | None / No |
| [**`scikit-learn` + `PyAMG`**](scikit_learn_pyamg/README.md) | `scikit-learn` [`3426b1c6`](https://github.com/scikit-learn/scikit-learn/commit/3426b1c6) (2026-12-20); `pyamg` [`d2afa8f2`](https://github.com/pyamg/pyamg/commit/d2afa8f2) | scikit-learn devs; `@lukeolson`, `@jbschroder` | Delegates to SciPy LOBPCG (1 $A$, $\le m$) + PyAMG V-cycle | Inherited from SciPy | Inherited from SciPy; $+10^{-5} I$ shift for AMG setup only; FP32/FP64 | Seeds `dd` in `X[:,0]` (no $Y$) / **Yes** (via SciPy) |

### Ecosystem Validation Notes
- **`antoine-levitt/LOBPCG`**: Direct source inspection at commit `a8d6a053` confirmed it is a **Julia** repository (`lobpcg.jl`), not Python; relocated to [`../julia/antoine_levitt_lobpcg/`](../julia/antoine_levitt_lobpcg/README.md).
- **`GPAW` & `PySCF`**: Direct repository inspection (`gpaw/gpaw` `d2df3fb1`, `pyscf/pyscf` `026563ec`) confirmed neither ships a native LOBPCG solver (GPAW uses RMM-DIIS/CG/Davidson; PySCF uses Davidson).

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Unify SciPy + `lobpcg.m` Rev. 4.19**: Port consistent off-diagonal Gram assembly, precision-scaled `condestG` drop-$P$ restarts, non-permanent operator refreshes, `complex64` explicit-Gram coverage, non-finite guards, and unified non-invariant constraints $Y$ into Python `uLOBPCG` / upstream SciPy.
2. **Single Python Array API core (replacing CuPy's legacy fork)**: Run one codebase transparently across NumPy, CuPy, PyTorch, and JAX arrays using `trsm` instead of `linalg.inv` and proper conjugate transposes so GPU users inherit all seven safeguards.
3. **Adopt PyTorch ergonomics & optional JAX static-shape mode**: Expose batched execution, `tracker` callbacks, implicit/adjoint reverse-mode differentiation hooks, and an optional padded/masked static-shape XLA/CUDA-graph mode—while preserving 1-block-call $AX$/$BX$ reuse.
