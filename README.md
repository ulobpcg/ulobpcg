# uLOBPCG — Ultimate LOBPCG Development Hub

[![Repository](https://img.shields.io/badge/repo-github.com%2Fulobpcg%2Fulobpcg-blue)](https://github.com/ulobpcg/ulobpcg)
[![License](https://img.shields.io/badge/license-Apache%202.0-green)](LICENSE)

**`ulobpcg`** is the cross-language research, reference-implementation, benchmarking, and documentation repository for the next-generation (**Ultimate**) Locally Optimal Block Preconditioned Conjugate Gradient (**LOBPCG**) eigensolver for large sparse or matrix-free generalized Hermitian eigenvalue problems:

$$
A x_j = \lambda_j B x_j, \qquad A = A^* \in \mathbb{F}^{n \times n}, \quad B = B^* \succ 0, \quad \mathbb{F} \in \{\mathbb{R}, \mathbb{C}\},
$$

with optional Hermitian positive definite (HPD) preconditioning $T \approx (A - \sigma B)^{-1}$ and general (invariant or non-invariant) linear subspace constraints $Y^* B x = 0$.

This repository organizes **31 validated LOBPCG implementations and research extensions** across **9 programming languages**—each housed in its own uniform subdirectory (`<lang>/<impl>/`) with strictly LOBPCG-only architectural setups pinned to exact code `#L...` lines (or paper algorithms/equations) and two-part recommendations—plus [`agnostic/algorithms/`](agnostic/algorithms/README.md) covering all foundational and code-unavailable paper algorithms.

---

## Repository Structure

Every language directory and every implementation subdirectory follows the same traditional GitHub layout (`src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`), while `agnostic/` organizes cross-language algorithms, benchmark specifications, manuscripts, and theory:

```text
ulobpcg/
├── README.md                     # This overview and validated cross-language implementation matrix
├── LICENSE                       # Apache License 2.0
├── CONTRIBUTING.md               # Contribution guidelines, uniform layout, benchmarking & PDF copyright policy
├── .gitignore                    # Multi-language build/cache ignores and git-ignored local_pdfs/
├── docs/                         # Cross-language documentation & umbrella SIAM SISC manuscript
│   ├── README.md                 # Documentation hub & uLOBPCG architectural standards
│   └── paper/                    # "Toward Efficient and Stable LOBPCG" (TeX, compiled PDF, experiments/)
├── agnostic/                     # Language-unspecified theory, algorithms, surveys, and code-unavailable papers
├── octaveMATLAB/                 # blopex_lobpcg_m/, blopex_matlab_mex/, zhou_neymeyr_2026/
├── python/                       # scipy/, pytorch/, cupy/, jax/, ngsolve/, scikit_learn_pyamg/
├── c/                            # blopex_c/, hypre/, slepc/, primme/
├── cpp/                          # trilinos_anasazi/, mfem/, mgmol_kokkos/, ace_molecule/
├── cuda/                         # magma_sparse/, nvidia_amgx/, nvgraph_cugraph/, mplobpcg/
├── fortran/                      # diaglib/, abinit/, phaml/, mfdn/, platypus_qm/
├── julia/                        # lobpcgeigensolver_jl/, iterativesolvers_jl/, antoine_levitt_lobpcg/
├── rust/                         # ndarray_linalg/
└── java/                         # sparse_eigensolvers_java/
```

---

## Validated Cross-Language LOBPCG Landscape

Synthesized from direct source-code audits of **20 competing open-source LOBPCG codebases** alongside production `lobpcg.m` Rev. 4.19 and `scipy.sparse.linalg.lobpcg` (detailed in [`docs/paper/`](docs/paper/README.md)), plus audited ecosystem wrappers and published literature. *(Direct repository verification removed non-LOBPCG CheFSI/Davidson/RMM-DIIS codes—`SPARC`, `DFT-FE`, `SIRIUS`, `GPAW`, `PySCF`, and current `Octopus`—and relocated `antoine-levitt/LOBPCG` from `python/` to `julia/`.)*

| Directory | Validated Implementation Subdirectories | Operator Cost / Iter (calls / vecs) | Basis Orthogonalization | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- |
| [`octaveMATLAB/`](octaveMATLAB/README.md) | [`blopex_lobpcg_m`](octaveMATLAB/blopex_lobpcg_m/README.md), [`blopex_matlab_mex`](octaveMATLAB/blopex_matlab_mex/README.md), [`zhou_neymeyr_2026`](octaveMATLAB/zhou_neymeyr_2026/README.md) | 1 $A$, 1 $B$ ($\le m$ each) | $W \perp_B X$ + 1-pass $B$-CholeskyQR + SVQB rank-reduction fallback (`lobpcg.m`); 2007 BLOPEX (MEX); norm-free $M$-ortho (`LOPCGa`/`TPCGa`) | Sticky scaling-invariant explicit Gram; explicit Cholesky RR (no QZ); skew-Hermiticity $P$-drift guard; FP32/FP64/mixed | **Non-invariant $Y$** (`lobpcg.m`) / **Yes** (`lobpcg.m`) |
| [`python/`](python/README.md) | [`scipy`](python/scipy/README.md), [`pytorch`](python/pytorch/README.md), [`cupy`](python/cupy/README.md), [`jax`](python/jax/README.md), [`ngsolve`](python/ngsolve/README.md), [`scikit_learn_pyamg`](python/scikit_learn_pyamg/README.md) | 1 $A$, 1 $B$ (SciPy/CuPy); 2 calls, $\le 4m$ vecs (PyTorch/JAX/NGSolve) | $W \perp_B X$ + CholeskyQR (SciPy/CuPy: `.max()`/`.conj()` bugs); SVQB + Househ. $P$ (PyTorch: `ortho` ignores `iK`!; JAX); $[X^{(i)}, X^{(i-1)}, W]$ + $M$-GS (NGSolve) | Sticky explicit ($\varepsilon^{1/2}$) + `eigh` (SciPy); `linalg.inv` (CuPy); full explicit $S^T A S$ (PyTorch/JAX/NGSolve); FP32/FP64/GPU | Invariant $Y$ (SciPy/CuPy), None (PyTorch/JAX/NGSolve) / **Yes** (SciPy) |
| [`c/`](c/README.md) | [`blopex_c`](c/blopex_c/README.md), [`hypre`](c/hypre/README.md), [`slepc`](c/slepc/README.md), [`primme`](c/primme/README.md) | 1 $A$, 1 $B$ (BLOPEX/`hypre`/PRIMME); 2 calls, $\le 4\ bs$ vecs (SLEPc) | 1-pass $B$-CholeskyQR (BLOPEX/`hypre`); separate `BVOrtho` (SLEPc); iterated CGS + Daniel test (PRIMME) | Implicit diag. `dsygv` + `sizeP=0` flaw (BLOPEX/`hypre`; `hypre` adds `HYPRE_MIXED_PRECISION`); `BVMatProject`/`DSGHEP` (SLEPc) | Invariant $Y$ (`AME` div-free) / No |
| [`cpp/`](cpp/README.md) | [`trilinos_anasazi`](cpp/trilinos_anasazi/README.md), [`mfem`](cpp/mfem/README.md), [`mgmol_kokkos`](cpp/mgmol_kokkos/README.md), [`ace_molecule`](cpp/ace_molecule/README.md) | 1 $A$, 1 $B$ ($\le m$ each) | HL full ortho SVQB/DGKS (Anasazi; ACE-Molecule adds `10*eps` SVQB drop + GPU); wraps `hypre` (MFEM); 1-pass mixed CholeskyQR (Kokkos) | Full explicit `KK,MM` (Anasazi/ACE); FP32 vecs + FP64 Gram + BF16 MG (Kokkos preprint) | Invariant $Y$ (Anasazi/ACE), `NULL` `con` + projector (MFEM) / No |
| [`cuda/`](cuda/README.md) | [`magma_sparse`](cuda/magma_sparse/README.md), [`nvidia_amgx`](cuda/nvidia_amgx/README.md), [`nvgraph_cugraph`](cuda/nvgraph_cugraph/README.md), [`mplobpcg`](cuda/mplobpcg/README.md) | 1 $A$ ($\le m$ vecs; $m = 1$ in AmgX) | `magma_zgegqr_gpu` (`PRECISION_s` SWAP bug!); unit-norm $m=1$ (AmgX); opt. $W\perp_B X$ + 1-pass (`nvGRAPH` `63c41109`); Alg. 2 mixed QR (`MPLOBPCG`) | Implicit diag. + host `zhegvd` + `condestG` (MAGMA); $3\times 3$ `sygv` (AmgX); explicit $G,H$ + **SVD RR** (PSD only, `nvGRAPH`); FP32→FP64 (`MPLOBPCG`) | None / **Yes** (MAGMA-Sparse) |
| [`fortran/`](fortran/README.md) | [`diaglib`](fortran/diaglib/README.md), [`abinit`](fortran/abinit/README.md), [`phaml`](fortran/phaml/README.md), [`mfdn`](fortran/mfdn/README.md), [`platypus_qm`](fortran/platypus_qm/README.md) | 1 $A$, 1 $B$ ($\le m$ each) | HL shifted CholeskyQR2 + MGS fallback (`diaglib`); block deflation + 1-pass `xg_Borthonormalize` + `XWP->XW` drop-$`P`$ (ABINIT); SLEPc `EPSBLOPEX` (PHAML v1.20); FP32 SpMM + FP64 RR (MFDn) | Explicit $V^T A V$ + `dsyev` (`diaglib`); `heevd`/ScaLAPACK + MPI/GPU (ABINIT); 2007 BLOPEX (PHAML) | Block inv. (ABINIT), Seq. inv. (PHAML), None (`diaglib`) / Global cached RR (ABINIT) |
| [`julia/`](julia/README.md) | [`lobpcgeigensolver_jl`](julia/lobpcgeigensolver_jl/README.md), [`iterativesolvers_jl`](julia/iterativesolvers_jl/README.md), [`antoine_levitt_lobpcg`](julia/antoine_levitt_lobpcg/README.md) | 1 $A$, 1 $B$ ($\le m$ each) | HL shifted CholeskyQR2 + Duersch $P$ + polar `U*V'` caveat (`LOBPCGEigensolver.jl`); 2007 1-pass + loop `rdiv!` (`IterativeSolvers.jl`); shifted CholeskyQR + `drop!` (`antoine-levitt`) | Explicit $Y^* A Y$ (`LOBPCGEigensolver.jl`/`antoine-levitt`); 2007 implicit diag. + mixed Gram (`IterativeSolvers.jl`); generic CPU/GPU | Invariant `Constraint` (`update!` bug, `IterativeSolvers.jl`), None (others) / No |
| [`rust/`](rust/README.md) | [`ndarray_linalg`](rust/ndarray_linalg/README.md) | 1 $A$ ($\le m$ vecs; $B = I$ only) | $W \perp X$ + 1-pass CholeskyQR (w/ `close_l2` assert L106) | Explicit Gram hardcoded `true` + LAPACK `eigh` + `.or_else` drop-$`P`$; **real `f32`/`f64` only** (`tol: f32`; `iter==0` returns `Ok`!) | Invariant $Y$ / No (returns `best_result`) |
| [`java/`](java/README.md) | [`sparse_eigensolvers_java`](java/sparse_eigensolvers_java/README.md) | 1 $A$, 1 $B$ ($\le m$ each) | $W \perp_B X$ + 1-pass `setOrthCholesky` (`Lobpcg.java`) | Implicit diag. + `null` `gramXBR` + mixed Gram + MTJ `DSYGV` (dead `restartFlag`, ignores `info`, `Math.pow` bug) | Invariant $Y$ / No |
| [`agnostic/`](agnostic/README.md) | Dedicated profiles in [`agnostic/algorithms/`](agnostic/algorithms/README.md): Knyazev (2001), Hetmaniuk & Lehoucq (2006), Duersch et al. (2018), Nottoli et al. (2023), Ma et al. (2025), Knyazev (2026 constraints) + cross-links to code-unavailable papers | — | Exact paper formulas, algorithms, and two-part split recommendations | Finite-precision perturbation bounds, Gram-drift identities, convergence theory | Unified primal–dual non-invariant $Y$ spec & benchmark protocols |

---

## Five Pillars of the Ultimate LOBPCG (`uLOBPCG`) Blueprint

Synthesizing all audited production implementations and recent literature (see [`docs/README.md`](docs/README.md) and [`agnostic/docs/README.md`](agnostic/docs/README.md) for the full specification), **`uLOBPCG`** targets five unifying capabilities while preserving **1 block $A$-call and 1 block $B$-call ($\le m$ vector applications) per iteration**:

1. **Seven Post-2007 Production Safeguards by Default**: $W_{\mathcal{I}} \perp_B X$ projection, sticky scaling-invariant explicit Gram switching, explicit Cholesky Rayleigh--Ritz (no silent QZ fallback), precision-scaled capped `condestG` monitoring with steepest-descent restart and graceful exit, native FP32/mixed-precision execution, condition-triggered operator refreshes that *preserve* $P_{\mathcal{I}}$, consistent off-diagonal Gram assembly ($\widehat{AX}^* W_{\mathcal{I}}$ paired with $\widehat{AX}^* P_{\mathcal{I}}$), and final exact Rayleigh--Ritz postprocessing with truthful convergence flagging.
2. **Unified Non-$`(A,B)`$-Invariant Linear Constraints**: Primal–dual projected residuals $P_C = I - Q_C Q_C^\ast$, symmetric Schur-complement projected preconditioning $P_T T P_T^\ast$, two-pass CholeskyQR2 constraint bases, and zero-matvec constraint-drift stabilization (ported from `lobpcg.m` Revision 4.19 to Python, C/C++, Julia, Fortran, and Rust).
3. **Selective Rank-Revealing Orthogonalization**: Fast single-pass $B$-CholeskyQR on well-conditioned steps paired with on-demand escalation to shifted CholeskyQR2, modified Gram--Schmidt, `svqbDrop`, or rank-revealing SVD/pivoted-QR truncation (avoiding blind polar $UV^\ast$ noise injection on rank-deficient blocks) plus pluggable `OrthoManager` interfaces.
4. **Scale-Invariant Stopping, In-Order Locking & Windowing**: Backward-stable stopping criteria (Duersch et al., 2018), soft locking that iterates a column again once its residual norm exceeds $\tau$ (which can happen for a multiple eigenvalue, whatever the locking margin), automatic block-windowed hard locking with guard vectors (SLEPc / PRIMME / ABINIT) for $\text{nev} \gg m$, and optional temporal augmentation (`TPCGa`-style) for small-block clustered spectra.
5. **Portable Mixed Precision, GPU & Ergonomic APIs**: Standardized FP32-to-FP64 two-stage warm starts, optional `FP32xFP32->FP64` Gram accumulation when supported by vendor BLAS, `bfloat16` (not IEEE `float16`) low-precision preconditioners, preallocated stateful iterators (`IterativeSolvers.jl`), typed `Result` enums (`ndarray-linalg`), static-shape JIT/XLA/contiguous-GPU execution options (JAX / `nvGRAPH`), and adjoint/implicit reverse-mode differentiation hooks (PyTorch).

---

## Core Companion Manuscripts

- **Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Toward Efficient and Stable LOBPCG* (SIAM SISC style) — housed in [`docs/paper/`](docs/paper/README.md) ([PDF](docs/paper/main.pdf), [LaTeX](docs/paper/main.tex), [experiments](docs/paper/experiments/run_paper_benchmarks.m)); provides the repository-wide implementation synthesis, priority accounting, finite-precision proofs, 6-paper review, direct source-code audit of **20 competing open-source codebases** (with split specific-code vs.\ Python/Octave-MATLAB `uLOBPCG` recommendations), and reproducible benchmarks (`CPython 3.15.3 / NumPy 2.5.5 / SciPy 1.18.1`, `MATLAB R2026b`, `GNU Octave 10.2.0`).
- **Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Non-Invariant Linear Constraints in LOBPCG* (SIAM SISC style, 15 pages) — mathematical analysis and 18-case benchmarks for general non-invariant linear constraints $Y^* B x = 0$ (kept locally in `docs/paper_constraints/`, git-ignored, until publication; the MATLAB development is in [`octaveMATLAB/blopex_lobpcg_m/`](octaveMATLAB/blopex_lobpcg_m/README.md)).

Verified GitHub aliases (`@handle`) for paper authors and audited/surveyed codebase maintainers are documented inside each language `README.md`, each implementation `<lang>/<impl>/README.md`, and [`agnostic/README.md`](agnostic/README.md).

See [`CONTRIBUTING.md`](CONTRIBUTING.md) before adding code, benchmarks, or PDFs.
