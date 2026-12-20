# uLOBPCG — Ultimate LOBPCG Development Hub

[![Repository](https://img.shields.io/badge/repo-github.com%2Fulobpcg%2Fulobpcg-blue)](https://github.com/ulobpcg/ulobpcg)
[![License](https://img.shields.io/badge/license-Apache%202.0-green)](LICENSE)

**`ulobpcg`** is the cross-language research, reference-implementation, benchmarking, and documentation repository for the next-generation (**Ultimate**) Locally Optimal Block Preconditioned Conjugate Gradient (**LOBPCG**) eigensolver for large sparse or matrix-free generalized Hermitian eigenvalue problems:

$$
A x_j = \lambda_j B x_j, \qquad A = A^* \in \mathbb{F}^{n \times n}, \quad B = B^* \succ 0, \quad \mathbb{F} \in \{\mathbb{R}, \mathbb{C}\},
$$

with optional Hermitian positive definite (HPD) preconditioning $T \approx (A - \sigma B)^{-1}$ and general (invariant or non-invariant) linear subspace constraints $Y^* B x = 0$.

This repository organizes every known open-source LOBPCG implementation, research extension, benchmark suite, and publication by **programming language**—plus a dedicated [`agnostic/`](agnostic/README.md) section for language-unspecified theory, algorithms, survey manuscripts, and papers whose source code is not publicly released.

---

## Repository Structure

Every language directory follows a uniform, traditional GitHub layout (`src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`), while `agnostic/` organizes cross-language algorithms, benchmark specifications, manuscripts, and theory:

```text
ulobpcg/
├── README.md                     # This overview and cross-language implementation matrix
├── LICENSE                       # Apache License 2.0
├── CONTRIBUTING.md               # Contribution guidelines, benchmarking protocol, and PDF copyright policy
├── .gitignore                    # Multi-language build/cache ignores and git-ignored copyrighted local_pdfs/
├── docs/                         # Cross-language documentation & umbrella SIAM SISC manuscript
│   ├── README.md                 # Documentation hub & uLOBPCG architectural standards
│   └── paper/                    # "Toward Efficient and Stable LOBPCG" (TeX, 41-page PDF, experiments/)
├── agnostic/                     # Language-unspecified theory, algorithms, surveys, and code-unavailable papers
├── octaveMATLAB/                 # MATLAB & GNU Octave (BLOPEX lobpcg.m Rev. 4.19, non-invariant Y, Zhou & Neymeyr 2026)
├── python/                       # Python (SciPy, PyTorch, CuPy, JAX, antoine-levitt/LOBPCG, scikit-learn/PyAMG)
├── c/                            # C (BLOPEX C / hypre / PETSc, SLEPc native, PRIMME, SPARC)
├── cpp/                          # C++ (Trilinos/Anasazi, MFEM, NGSolve, MGmol/Kokkos, DFT-FE, SIRIUS, ACE-Molecule)
├── cuda/                         # CUDA / HIP / OpenACC GPU kernels (MAGMA-Sparse, NVIDIA AmgX, nvGRAPH/cuGraph, MPLOBPCG)
├── fortran/                      # Fortran (diaglib/CFOUR, ABINIT, Octopus, PHAML, MFDn, Platypus-QM)
├── julia/                        # Julia (LOBPCGEigensolver.jl / DFTK.jl, IterativeSolvers.jl)
├── rust/                         # Rust (ndarray-linalg::lobpcg)
└── java/                         # Java (sparse-eigensolvers-java Lobpcg.java, JNI/FFM wrappers)
```

---

## Cross-Language LOBPCG Landscape

Synthesized from the direct source-code audits and literature review in *"Toward Efficient and Stable LOBPCG"* (Knyazev, 2026) and *"Non-Invariant Linear Constraints in LOBPCG"* (Knyazev, 2026), together with an expanded ecosystem survey:

| Directory | Primary Implementations / Projects | Operator Cost / Iter (calls / vecs) | Basis Orthogonalization | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- |
| [`octaveMATLAB/`](octaveMATLAB/README.md) | **BLOPEX `lobpcg.m` Rev. 4.19**, `blopex_matlab`, Zhou & Neymeyr (2026) | 1 $A$, 1 $B$ ($\le m$ each) | $W \perp_B X$ + 1-pass $B$-CholeskyQR | Sticky scale-aware explicit Gram; explicit Cholesky RR (no QZ); FP32/FP64/mixed | **Non-invariant $Y$** / **Yes** |
| [`python/`](python/README.md) | **SciPy**, **PyTorch**, **CuPy**, **JAX**, `antoine-levitt/LOBPCG`, `scikit-learn` + `PyAMG` | 1 $A$, 1 $B$ (SciPy/CuPy); 2 calls, $\le 4m$ vecs (PyTorch/JAX) | $W \perp_B X$ + CholeskyQR (SciPy/CuPy); SVQB + Householder $P$ (PyTorch/JAX) | Sticky explicit Gram + `eigh` (SciPy/CuPy); full explicit $S^*AS$ (PyTorch/JAX); FP32/FP64/GPU | Invariant $Y$ (SciPy/CuPy), None (PyTorch/JAX) / **Yes** (SciPy only) |
| [`c/`](c/README.md) | **BLOPEX C** (`hypre`, `PETSc`), **SLEPc native**, **PRIMME**, **SPARC** | 1 $A$, 1 $B$ (BLOPEX/PRIMME); 2 calls, $\le 4\,bs$ vecs (SLEPc) | 1-pass $B$-CholeskyQR (BLOPEX); separate `BVOrtho` (SLEPc); orthonormal GD+$k$ (PRIMME) | Implicit diag. `dsygv` (BLOPEX); `BVMatProject`/`DSGHEP` (SLEPc); FP64 | Invariant $Y$ / No |
| [`cpp/`](cpp/README.md) | **Trilinos/Anasazi**, **MFEM**, **NGSolve**, **MGmol/Kokkos**, **DFT-FE**, **SIRIUS**, **ACE-Molecule** | 1 $A$, 1 $B$ ($\le m$ each) | HL full ortho SVQB/DGKS (Anasazi); mixed CholeskyQR (Kokkos) | Full explicit `KK,MM` (Anasazi); FP32 vecs + FP64 Gram + BF16 MG (Kokkos preprint) | Invariant $Y$ (Anasazi/MFEM) / No |
| [`cuda/`](cuda/README.md) | **MAGMA-Sparse**, **NVIDIA AmgX**, **nvGRAPH / cuGraph**, CUDA **ABINIT** / **Octopus**, **MPLOBPCG** | 1 $A$, 1 $B$ ($\le m$ each) | Blocked SpMM + GPU CholeskyQR / mixed-precision QR | GPU dense RR (`cuSOLVER`/`MAGMA`); FP32/FP64/BF16 mixed | Generally none or invariant / No |
| [`fortran/`](fortran/README.md) | **`diaglib` (CFOUR)**, **ABINIT**, **Octopus**, **PHAML**, **MFDn**, **Platypus-QM** | 1 $A$, 1 $B$ ($\le m$ each) | HL shifted CholeskyQR2 + GS fallback (`diaglib`); block ortho (ABINIT/Octopus) | Explicit $V^*AV$ + `dsyev` (`diaglib`); FP64 | None / No |
| [`julia/`](julia/README.md) | **`LOBPCGEigensolver.jl` (`DFTK.jl`)**, **`IterativeSolvers.jl`** | 1 $A$, 1 $B$ ($\le m$ each) | HL shifted CholeskyQR2 + Duersch $P$ + polar SVD (`LOBPCGEigensolver.jl`); 2007 1-pass (`IterativeSolvers.jl`) | Explicit $V^*AV$ (`LOBPCGEigensolver.jl`); implicit diag. (`IterativeSolvers.jl`); generic CPU/GPU types | None (`LOBPCGEigensolver.jl`), Invariant $Y$ (`IterativeSolvers.jl`) / No |
| [`rust/`](rust/README.md) | **`ndarray-linalg::lobpcg`** (`TruncatedEig`, `TruncatedSvd`) | 1 $A$, 1 $B$ ($\le m$ each) | Cholesky / LAPACK-backed block orthogonalization | Explicit / LAPACK symmetric RR; `f32`/`f64`/`c32`/`c64` | Invariant constraints supported / No |
| [`java/`](java/README.md) | **`sparse-eigensolvers-java`** (`Lobpcg.java`), JNI/FFM wrappers | 1 $A$, 1 $B$ ($\le m$ each) | 2007 BLOPEX-style block orthogonalization | Generalized symmetric RR; FP64 | Invariant $Y$ / No |
| [`agnostic/`](agnostic/README.md) | Theory & code-unavailable papers: Knyazev (2001, 2007, 2026), Hetmaniuk & Lehoucq (2006), Duersch et al. (2018), Kressner et al. (2023), Ma et al. (2025), Fattebert & Prokopenko (2026), Zhou & Neymeyr (2026) | — | Theoretical analyses, pseudocode specs, and cross-language adoption blueprint | Finite-precision perturbation bounds, Gram-drift identities, convergence theory | Unified primal–dual non-invariant $Y$ spec & benchmark protocols |

---

## Five Pillars of the Ultimate LOBPCG (`uLOBPCG`) Blueprint

Synthesizing all audited production implementations and recent literature (see [`docs/README.md`](docs/README.md) and [`agnostic/docs/README.md`](agnostic/docs/README.md) for the full specification), **`uLOBPCG`** targets five unifying capabilities while preserving **1 block $A$-call and 1 block $B$-call ($\le m$ vector applications) per iteration**:

1. **Seven Post-2007 Production Safeguards by Default**: $W_{\mathcal{I}} \perp_B X$ projection, sticky eigenvalue-scale-aware explicit Gram switching, explicit Cholesky Rayleigh--Ritz (no silent QZ fallback), precision-scaled capped `condestG` monitoring with steepest-descent restart and graceful exit, native FP32/mixed-precision execution, condition-triggered operator refreshes that *preserve* $P_{\mathcal{I}}$, consistent off-diagonal Gram assembly ($\widehat{AX}^* W_{\mathcal{I}}$ paired with $\widehat{AX}^* P_{\mathcal{I}}$), and final exact Rayleigh--Ritz postprocessing with truthful convergence flagging.
2. **Unified Non-$(A,B)$-Invariant Linear Constraints**: Primal–dual projected residuals $P_C = I - Q_C Q_C^*$, symmetric Schur-complement projected preconditioning $P_T T P_T^*$, two-pass CholeskyQR2 constraint bases, and zero-matvec constraint-drift stabilization (ported from `lobpcg.m` Revision 4.19 to Python, C/C++, Julia, Fortran, and Rust).
3. **Selective Rank-Revealing Orthogonalization**: Fast single-pass $B$-CholeskyQR on well-conditioned steps paired with on-demand escalation to shifted CholeskyQR2, modified Gram--Schmidt, `svqbDrop`, or rank-revealing SVD/pivoted-QR truncation (avoiding blind polar $UV^*$ noise injection on rank-deficient blocks) plus pluggable `OrthoManager` interfaces.
4. **Scale-Invariant Stopping, In-Order Locking & Windowing**: Backward-stable stopping criteria (Duersch et al., 2018), stricter locking margins ($0.1\tau$ as in Anasazi), automatic block-windowed hard locking with guard vectors (SLEPc / PRIMME) for $\text{nev} \gg m$, and optional temporal augmentation (`TPCGa`-style) for small-block clustered spectra.
5. **Portable Mixed Precision, GPU & Ergonomic APIs**: Standardized FP32-to-FP64 two-stage warm starts, optional `FP32xFP32->FP64` Gram accumulation when supported by vendor BLAS, `bfloat16` (not IEEE `float16`) low-precision preconditioners, preallocated stateful iterators (`IterativeSolvers.jl`), static-shape JIT/XLA execution options (JAX), and adjoint/implicit reverse-mode differentiation hooks (PyTorch).

---

## Core Companion Manuscripts

- **Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Toward Efficient and Stable LOBPCG* (SIAM SISC style, 41 pages) — housed in [`docs/paper/`](docs/paper/README.md) ([PDF](docs/paper/main.pdf), [LaTeX](docs/paper/main.tex), [experiments](docs/paper/experiments/run_paper_benchmarks.m)); provides the repository-wide implementation synthesis, priority accounting, finite-precision proofs, 6-paper review, 9-codebase audit, and reproducible benchmarks (`CPython 3.15.3 / NumPy 2.5.5 / SciPy 1.18.1`, `MATLAB R2026b`, `GNU Octave 10.2.0`).
- **Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Non-Invariant Linear Constraints in LOBPCG* (SIAM SISC style, 15 pages) — mathematical analysis and 18-case benchmarks for general non-invariant linear constraints $Y^* B x = 0$ (currently maintained alongside active MATLAB development in [`lobpcg/blopex`](https://github.com/lobpcg/blopex)).

Verified GitHub aliases (`@handle`) for paper authors and audited/surveyed codebase maintainers are documented inside each language directory's `README.md` and in [`agnostic/README.md`](agnostic/README.md).

See [`CONTRIBUTING.md`](CONTRIBUTING.md) before adding code, benchmarks, or PDFs.
