# `diaglib` (Fortran 95, interfaced with CFOUR)

> Parameter-lean Fortran 95 Hetmaniuk--Lehoucq LOBPCG library designed for tight-tolerance quantum chemistry (Full-CI and CASSCF), featuring shifted iterated CholeskyQR2 with growth-monitored modified Gram--Schmidt fallback, explicit finiteness validation, and eigenvalue-shift preconditioner injection.

*(Part of [`fortran/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`Molecolab-Pisa/diaglib`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90) (`lobpcg_driver.f90`, `dgl_orthogonalizations.f90`) |
| **Audited Revision / Reference** | Audited at commit [`81bf1c29`](https://github.com/Molecolab-Pisa/diaglib/commit/81bf1c29) (2026-09-18, lines 10–19, 279–280, 311–464) |
| **Key Authors / Maintainers** | Tommaso Nottoli ([`@tnottoli`](https://github.com/tnottoli)), Ivan Giannì ([`@i-gianni`](https://github.com/i-gianni), primary committer), Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), Filippo Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)), Felix Broecker ([`@FelixBroecker`](https://github.com/FelixBroecker)) |
| **License** | LGPL-3.0 |
| **Primary Publication(s)** | T. Nottoli, I. Giannì, A. Levitt, & F. Lipparini, *A Robust, Open-Source Implementation of the Locally Optimal Block Preconditioned Conjugate Gradient for Large Eigenvalue Problems in Quantum Chemistry*, *Theor. Chem. Acc.* 142(8):69 (2023), DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y) (`arXiv:2305.06668v1`) |

## Directory Structure

```text
diaglib/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); **real `float64` (`double precision`) only**. |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector apps each) via orthogonal basis rotations. |
| **Basis & Orthogonalization** | Hetmaniuk--Lehoucq mutually orthogonal $V = [X, W, P]$ with single tolerance $\tau_{\mathrm{ortho}} = 2\varepsilon_{\mathrm{mach}}$; shifted iterated CholeskyQR2 ($\alpha = 100\varepsilon_{\mathrm{mach}} \times 10$ per retry, $\le 4$ passes) with **automatic modified Gram--Schmidt fallback** whenever Cholesky growth exceeds `max_growth_cd = 1e10` or 3 passes (`dgl_orthogonalizations.f90`, lines 10–19). Generalized path uses single-pass $B$-CholeskyQR (`b_ortho`, line 318). |
| **Gram Assembly & Rayleigh--Ritz** | Explicit $V^* A V$ solved via standard dense LAPACK `dsyev` (line 337); guarded by explicit finiteness checks (`dgl_check_finite`, line 334). |
| **Locking & Stopping** | Dual RMS and max-entry residual convergence checks (`lobpcg_driver.f90`, lines 279–280) with in-order soft locking (lines 369–384). |
| **Failure Recovery & Restarts** | Gram--Schmidt fallback on Cholesky growth; **no** steepest-descent drop-$P$ recovery or operator-drift refresh. |
| **Constraints $Y$ & Final Exact RR** | **None** (no linear constraints $Y$); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Clean Fortran 95 matrix-free callback API (interfaced with CFOUR), OpenMP/BLAS-3, supporting eigenvalue-shift injection (`precnd_shift`, line 450) for Davidson-style diagonal preconditioners. |

## Verified Findings & Notable Limitations

- Cut Full-CI water memory from 356 GB (Davidson) to 55 GB ($n = 1.84 \times 10^7, m = 50$) and beat Davidson iteration counts on non-diagonally-dominant CASSCF Hessians.
- Cleanest audited Fortran LOBPCG orthogonalizer, but limited to real FP64, single-pass generalized `b_ortho`, no constraints $Y$, no drop-$P$ restarts, and no final exact RR.

## Comparative Assessment

Achieves tighter basis orthogonality than single-pass CholeskyQR on tight-tolerance standard quantum-chemistry problems at 1 block call/iter, while trailing `lobpcg.m` Rev. 4.19 in complex/FP32 support, generalized-pencil robustness, linear constraints $Y$, and final exact Rayleigh--Ritz.

## Adoption Recommendations for `uLOBPCG`

Adopt `diaglib`'s **growth-monitored shifted CholeskyQR2 → modified Gram--Schmidt fallback** (scaling `max_growth_cd` for FP32), **eigenvalue-shift injection (`precnd_shift`)**, and **pre-LAPACK finiteness checks (`dgl_check_finite`)** inside `uLOBPCG`.

## References & PDFs

- Upstream source: [`lobpcg_driver.f90`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90) and [`dgl_orthogonalizations.f90`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/dgl_orthogonalizations.f90).
- Local open-access PDF (Springer CC-BY 4.0): [`pdfs/nottoli2023_tca_oa_ccby4.pdf`](pdfs/nottoli2023_tca_oa_ccby4.pdf) (arXiv preprint archived in `pdfs/local_pdfs/nottoli2023_diaglib_lobpcg_arxiv_2305.06668.pdf`).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
