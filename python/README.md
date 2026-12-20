# Python LOBPCG Implementations (`python/`)

Python CPU and GPU implementations, test suites, benchmarks, source-code audits, and ecosystem integrations for **LOBPCG**.

## Directory Structure

```text
python/
├── README.md        # This overview, 4-codebase audit, ecosystem links, and adoption roadmap
├── src/             # Reference Python / uLOBPCG implementations and upstream patch prototypes
├── tests/           # Unit, mixed-precision, constraint, and SciPy-parity regression tests
├── benchmarks/      # Reproducible Python/SciPy/PyTorch/CuPy/JAX benchmark drivers & runners
├── docs/            # Direct source-code audits, SciPy issue tracker notes, API design
├── papers/          # TeX notes and manuscripts focused on Python LOBPCG ecosystems
└── pdfs/            # Open-access manuscripts & git-ignored local_pdfs/
```

## Audited Open-Source Implementations

### 1. SciPy (`scipy.sparse.linalg.lobpcg`)
- **Repository**: [`scipy/scipy`](https://github.com/scipy/scipy/blob/main/scipy/sparse/linalg/_eigen/lobpcg/lobpcg.py)
- **Key Authors / Maintainers**: Robert Cimrman ([`@rc`](https://github.com/rc), original SciPy port), Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg), 2019–2023 FP32 and stability overhauls), plus SciPy sparse/linalg maintainers Evgeni Burovski ([`@ev-br`](https://github.com/ev-br)), Jake Bowhay ([`@j-bowhay`](https://github.com/j-bowhay)), Warren Weckesser ([`@WarrenWeckesser`](https://github.com/WarrenWeckesser)).
- **Audited Revision**: Commit [`769c3277`](https://github.com/scipy/scipy/commit/769c3277) (2026-09-19, lines 1–1109); benchmarked with **SciPy 1.18.1** (released 2026-08-21) + **NumPy 2.5.5** on **CPython 3.15.3**.
- **Historical Milestones**:
  - SciPy 1.4.0 ([`5ded2b73`](https://github.com/scipy/scipy/commit/5ded2b73), [`9c026fb5`](https://github.com/scipy/scipy/commit/9c026fb5), [`0d6feff9`](https://github.com/scipy/scipy/commit/0d6feff9), [`c33dd0af`](https://github.com/scipy/scipy/commit/c33dd0af); Aug–Sep 2019, released 2019-12-16): native `float32` support and sticky explicit Gram switching.
  - SciPy 1.8.0 (PR #14790 [`bdf109c8`](https://github.com/scipy/scipy/commit/bdf109c8), 2021-10-16): graceful exit on `LinAlgError` and accuracy validation warnings (PR #14868).
  - SciPy 1.10.0 (PR #16320 [`fbc69ba4`](https://github.com/scipy/scipy/commit/fbc69ba4), 2022-12-05): `restartControl`, `bestblockVectorX` tracking, and final exact Rayleigh--Ritz postprocessing.
  - SciPy 1.11.0 (PR #17675 `6414dfdc`, 2023-05-27): removal of redundant normalization and default in-place block updates.
- **Architecture**: 1 block $A$-call, 1 block $B$-call ($\le m$ vecs each); $W_{\mathcal{I}} \perp_B X$ + 1-pass $B$-CholeskyQR; sticky explicit Gram once $\max_j \nu_j \le \varepsilon_{\mathrm{eff}}^{0.6}$ ($\varepsilon_{\mathrm{eff}} = 1$ for `float32`, omits `complex64`); off-diagonal $G_A$ blocks $X^*(AW_{\mathcal{I}})$, $X^*\widehat{AP}_{\mathcal{I}}$, $W_{\mathcal{I}}^*\widehat{AP}_{\mathcal{I}}$ (exact drift analyzed in Proposition A.2 of *Toward Efficient and Stable LOBPCG*); `scipy.linalg.eigh` with `LinAlgError` drop-$P$ fallback; invariant $Y$ only; final exact RR.
- **Known Open Sync Issues with `lobpcg.m`**: `scipy#27264` (mutating caller `X`), `scipy#27265` (non-invariant constraints $Y$), `scipy#27266` (permanent `forcedRestart` dropping $P$), `scipy#27268` (Gram-conditioning restart preventing spurious Ritz values & `float32` breakdowns), `scipy#27269` (`maxiter + 1` loop/docstring mismatch), `scipy#27270` (`tol = 0` silently overwritten), `scipy#27271` (`_b_orthonormalize` exception path), `scipy#27272` (`check_finite=False`).

### 2. PyTorch (`torch.lobpcg`)
- **Repository**: [`pytorch/pytorch`](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py) (audited at commit `ff41e4ae`, 2026-07-29, lines 14–1169).
- **Primary Author**: Pearu Peterson ([`@pearu`](https://github.com/pearu), initial `torch/_lobpcg.py` commit 2020-03-11).
- **Architecture**: Defaults to `method="ortho"` (Duersch et al. 2018 SVQB + Householder $P$) alongside `method="basic"`; supports batched GPU tensors, custom reverse-mode autograd through eigenspace sensitivities (lines 14–120), in-order hard locking, `tracker` callbacks, and Duersch's scale-invariant stopping criterion.
- **Operator Cost / Iter**: **2 block $A$-calls** (`A @ S` width $\le 3m$ and `A @ X` width $m$, totaling $\le 4m$ vector apps, and analogously for $B$) — no $AX$/$BX$ reuse; omits $Y$, drop-$P$ restarts, and final exact RR.

### 3. CuPy (`cupyx.scipy.sparse.linalg.lobpcg`)
- **Repository**: [`cupy/cupy`](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py) (audited at commit `216394dc`, 2025-06-05, lines 136, 469–661).
- **Primary Author / Maintainers**: [`@venkywonka`](https://github.com/venkywonka) (initial & primary port), Masayuki Takagi ([`@takagi`](https://github.com/takagi)), Kenichi Maehashi ([`@kmaehashi`](https://github.com/kmaehashi)).
- **Architecture**: GPU port mirroring SciPy 1.4 era: 1 block $A$-call, 1 block $B$-call ($\le m$ vecs each), $W \perp_B X$, sticky explicit Gram on `float32`/$10^{-8}$, manual Cholesky RR via `linalg.inv`, single drop-$P$ retry before `ValueError`.
- **Limitations**: Lacks SciPy 1.8–1.10 graceful exit, `restartControl`, best-iterate tracking, final exact RR (`# Future work`, lines 655–661), and uses `linalg.inv(VBV.T)` without complex conjugation at line 136.

### 4. JAX (`jax.experimental.sparse.linalg.lobpcg_standard`)
- **Repository**: [`jax-ml/jax`](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py) (audited at commit `ee6cce56`, 2026-05-07, lines 38–457).
- **Primary Author / Maintainers**: Vladimir Feinberg ([`@vlad17`](https://github.com/vlad17), initial PR #3112), Jake VanderPlas ([`@jakevdp`](https://github.com/jakevdp)), Peter Hawkins ([`@hawkinsp`](https://github.com/hawkinsp)).
- **Architecture**: Standard ($B = I$) largest-eigenvalue solver without preconditioning or constraints; static-shape XLA `lax.while_loop` with 2-pass CGS + 2-pass SVQB + column norm drop ($<0.99$) + QR for $P$; no locking.
- **Operator Cost / Iter**: **2 block $A$-calls** (`A(XPR)` width $\le 3m$ and `A(X)` width $m$, totaling $\le 4m$ equivalent vector apps).

### 5. Standalone Research & Ecosystem Packages
- **`antoine-levitt/LOBPCG`**: [`github.com/antoine-levitt/LOBPCG`](https://github.com/antoine-levitt/LOBPCG) — Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)); reference research code exploring Hetmaniuk–Lehoucq and Duersch-style stability improvements (precursor to `LOBPCGEigensolver.jl`).
- **`scikit-learn` + `PyAMG`**: `SpectralClustering` and `SpectralEmbedding` invoke `scipy.sparse.linalg.lobpcg` paired with algebraic multigrid preconditioners from [`pyamg/pyamg`](https://github.com/pyamg/pyamg) (maintainers Luke Olson [`@lukeolson`](https://github.com/lukeolson), Jacob Schroder [`@jbschroder`](https://github.com/jbschroder)).
- **Quantum Chemistry / DFT**: `GPAW` and `PySCF` use block-iterative subspace eigensolvers (LOBPCG / Davidson) for large Kohn--Sham Hamiltonians.

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

1. **Unify SciPy + `lobpcg.m` core**: Port `lobpcg.m` Rev. 4.19's unified non-invariant constraints $Y$, precision-scaled `condestG` drop-$P$ restart, `complex64` explicit-Gram coverage, non-finite checks, `tol = 0` support, and non-permanent operator refreshes into Python/SciPy (`uLOBPCG`).
2. **Adopt Python Array API / GPU-resident layout (from CuPy)**: Write one array-API-compliant implementation running identically on NumPy, CuPy, PyTorch, and JAX tensors—replacing `linalg.inv` with triangular solves (`trsm`) so GPU users automatically inherit all seven stabilization safeguards.
3. **Adopt PyTorch's engineering ergonomics**: Expose batched execution, `tracker` iteration callbacks, and implicit/adjoint reverse-mode differentiation hooks via eigenspace sensitivity formulas—while keeping 1-block-call recursive $AX$/$BX$ reuse.
4. **Adopt optional static-shape mode (from JAX)**: Provide a branch-light, padded/masked execution path for XLA/JIT/CUDA-graph compilation without abandoning preconditioning, locking, or $AX$ reuse.
