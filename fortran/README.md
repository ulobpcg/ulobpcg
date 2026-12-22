# Fortran LOBPCG Implementations (`fortran/`)

Modern Fortran (90/95/2003/2008) implementations, quantum-chemistry, nuclear-structure, and electronic-structure drivers, direct source audits, benchmarks, and manuscripts for **LOBPCG**.

## Directory Structure

```text
fortran/
├── README.md     # This overview, 5-implementation Fortran comparison matrix, and adoption roadmap
├── src/          # Unified uLOBPCG Fortran 2008 reference modules and BLAS/LAPACK interfaces
├── tests/        # Unified uLOBPCG unit, generalized-pencil, and tight-tolerance regression tests
├── benchmarks/   # Quantum chemistry, DFT, and sparse PDE Fortran benchmark drivers
├── docs/         # Language-level source audits (diaglib, ABINIT) & Fortran API specifications
├── papers/       # Fortran-anchored TeX notes and BibTeX entries
├── pdfs/         # Language-level open-access PDFs & git-ignored local_pdfs/
├── diaglib/      # Molecolab-Pisa/diaglib (Fortran 95, interfaced with CFOUR, directly audited)
├── abinit/       # ABINIT (m_lobpcg2.F90 / m_xg_ortho_RR.F90, MPI+OpenMP+GPU, directly audited)
├── phaml/        # PHAML (NIST adaptive hp-FEM wrapping BLOPEX C, NISTIR 7374 PDF)
├── mfdn/         # MFDn (Many-Fermion Dynamics nuclear CI LOBPCG, Shao et al. 2018)
└── platypus_qm/  # Platypus-QM (massively parallel QM/MM CASCI LOBPCG, Takano et al. 2016)
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Audited & Surveyed Fortran Implementations

| Implementation | Audited Commit / Reference | Key Authors / Maintainers | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**`diaglib` (CFOUR)**](diaglib/README.md) | `Molecolab-Pisa/diaglib` [`81bf1c29`](https://github.com/Molecolab-Pisa/diaglib/commit/81bf1c29) (2026-09-18; [PDF](diaglib/pdfs/nottoli2023_tca_oa_ccby4.pdf)) | `@tnottoli`, `@i-gianni`, `@antoine-levitt`, `@filippolipparini`, `@FelixBroecker` | 1 $A$, 1 $B$ ($\le m$ each) | HL shifted CholeskyQR2 + growth-monitored MGS fallback (1-pass gen. `b_ortho`) | Explicit $V^* A V$ + `dsyev` + `dgl_check_finite` + `precnd_shift`; real FP64 | None / No |
| [**ABINIT (`m_lobpcg2`)**](abinit/README.md) | `abinit/abinit` [`edbeb660`](https://github.com/abinit/abinit/commit/edbeb660) (2026-08-07; [PDF](abinit/pdfs/bottin2008_abinit_lobpcg_arxiv_0707.3405.pdf)) | J. Bieder, `@lbaguet`, `@mtorrent`, `@marcsrt`, `@lobpcg`, F. Bottin, S. Leroux, G. Zérah, X. Gonze | 1 $(A,B)$ (`blockdim` vecs) | Sequential block deflation + 1-pass $B$-CholeskyQR (`xg_Borthonormalize`) | Explicit RR (`EIGENVD`/ScaLAPACK) + `XWP -> XW` drop $P$ (`minResidu < 1e-27` / Cholesky fail); real/complex FP64, 3-level MPI+GPU | Block-to-block invariant / Global subspace RR (cached) |
| [**PHAML (NIST)**](phaml/README.md) | NIST archive [`phaml-1.20.0.tar.gz`](https://math.nist.gov/phaml/phaml-1.20.0.tar.gz) (`slepc_interf_real.F90` L199–567; [NISTIR 7374 PDF](phaml/pdfs/mitchell2006_nistir7374_phaml.pdf)) | W. F. Mitchell (NIST) | 1 $A$, 1 $M$ ($\le m$, via SLEPc `EPSBLOPEX`) | Calls SLEPc `EPSBLOPEX` (2007 BLOPEX C) | 2007 BLOPEX implicit diag. + AMR `EPSSetInitialSpace` warm starts; real/complex FP64 | Seq. inv. $Y$ (`EPSBLOPEX`) / No |
| [**MFDn**](mfdn/README.md) | Shao et al., *CPC* 222:1–13 (2018), `arXiv:1609.01689v3` (Alg. 1, Sect. 4.3, Footnote 5) | `@myshao`, H. M. Aktulga, `@chaolbl`, E. G. Ng, P. Maris, J. P. Vary | 1 $A$ ($\le m$, symmetric CSB SpMM; $B = I$) | HL SVQB block ortho + 4 shifted-diagonal rules | **FP32 SpMM & $T$ + FP64 inner products/RR** (`DSYEV`), guard vectors | None / No |
| [**Platypus-QM**](platypus_qm/README.md) | Takano et al., *JCC* 37(12):1125–1132 (2016), PMC4825406 (code unavailable; no pseudocode published) | Y. Takano, K. Nakata, Y. Yonezawa, H. Nakamura | Fixed $3m$-vec LOBPCG ($B = I$; details unpublished) | Undocumented in paper | Real FP64 CASCI / MD warm starts (paired w/ `eigen_sx`); details unverified | Undocumented / Undocumented |

### Ecosystem Validation Note
- **Octopus (`octopus-code/octopus`)**: Direct audit of `src/electrons/eigensolver.F90` at commit [`a206d8f8`](https://gitlab.com/octopus-code/octopus/-/commit/a206d8f8) (2026-12-19, lines 124–183; maintainers `@xavierandrade`, `@nicolastd`) confirmed current Octopus exposes only `cg`, `evolution`, `rmmdiis`, and `chebyshev_filter` (default) — historical LOBPCG experiments were superseded by Chebyshev filtering and removed.

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Adopt `diaglib`'s shifted CholeskyQR2 + growth-monitored MGS fallback, `precnd_shift`, and `dgl_check_finite`** as the core BLAS-3 orthogonalization upgrade over single-pass CholeskyQR (scaling `max_growth_cd` for `real32`).
2. **Adopt ABINIT `m_lobpcg2`'s 3-level MPI transposition (`xgTransposer`), ScaLAPACK distributed Rayleigh--Ritz, and automatic `XWP -> XW` drop-$P$ recovery**, plus MFDn's symmetric CSB block SpMM and optional FP32 sparse-matrix storage.
3. **Unify generalized, complex, and `real32` support** in Fortran `uLOBPCG` with sticky scale-aware explicit-Gram switching, unified non-invariant constraints $Y$, and fresh-operator final exact Rayleigh--Ritz.
