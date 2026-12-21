# PHAML (NIST Parallel Hierarchical Adaptive MultiLevel)

> Fortran 90/MPI adaptive $hp$-FEM software package from NIST integrating BLOPEX C LOBPCG and ARPACK with hierarchical multigrid preconditioning for 2-D elliptic PDE eigenvalue problems.

*(Part of [`fortran/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Archived NIST software portal: [`math.nist.gov/phaml/`](https://math.nist.gov/phaml/) (maintenance concluded 2018) |
| **Audited Revision / Reference** | Documented from NISTIR 7374 *PHAML User's Guide* (W. F. Mitchell, October 2006, 92 pp., US Government Public Domain) |
| **Key Authors / Maintainers** | William F. Mitchell (NIST; retired 2018, deceased October 2019) |
| **License** | US Federal Government Public Domain |
| **Primary Publication(s)** | W. F. Mitchell, *PHAML User's Guide*, NISTIR 7374 (October 2006) |

## Directory Structure

```text
phaml/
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
| **Pencil & Precision** | Generalized symmetric elliptic PDE pencils ($A u = \lambda M u$); real `double precision` (FP64). |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $M$-call** ($\le m$ vecs) via BLOPEX C `lobpcg_solve_double` + hierarchical multigrid V-cycle preconditioning. |
| **Basis & Orthogonalization** | Delegates to 2007 BLOPEX C (`blopex_abstract/krylov/lobpcg.c`: single-pass $B$-CholeskyQR, no $W \perp_B X$). |
| **Gram Assembly & Rayleigh--Ritz** | Delegates to 2007 BLOPEX C (implicit diagonal blocks + LAPACK `dsygv`). |
| **Locking & Stopping** | Delegates to 2007 BLOPEX C (out-of-order soft locking), coupled with adaptive mesh refinement (AMR) error indicators. |
| **Failure Recovery & Restarts** | Inherits 2007 BLOPEX C limitations (no `explicitGramFlag`, no `condestG`, `sizeP = 0` flaw). |
| **Constraints $Y$ & Final Exact RR** | Invariant deflation via BLOPEX C; no final exact RR. |
| **Parallelism & API** | Fortran 90 + MPI domain decomposition with Fortran–C interface wrapping BLOPEX abstract multivectors. |

## Verified Findings & Notable Limitations

- Pioneered coupling LOBPCG + multigrid preconditioning inside adaptive $hp$-FEM loops, prolongating coarse-mesh eigenvectors as warm-start initial guesses on refined meshes.
- Historical/archived software; inherits all 2007 BLOPEX C limitations.

## Comparative Assessment

Historically important demonstration of LOBPCG with multilevel AMR warm starts and Fortran–C BLOPEX interoperability, but unmaintained and locked to the unstabilized 2007 BLOPEX C core.

## Adoption Recommendations for `uLOBPCG`

Adopt PHAML's **mesh-prolongated warm-start workflow** for adaptive FEM eigenvalue benchmarks in `uLOBPCG`, backed by modernized Fortran/C `uLOBPCG` solvers.

## References & PDFs

- W. F. Mitchell, *PHAML User's Guide*, NISTIR 7374 (2006).
- Local public-domain PDF (NIST): [`pdfs/mitchell2006_nistir7374_phaml.pdf`](pdfs/mitchell2006_nistir7374_phaml.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
