# Trilinos / Anasazi (`AnasaziLOBPCG.hpp` & `AnasaziLOBPCGSolMgr.hpp`)

> Direct templated C++ realization of Hetmaniuk & Lehoucq (2006) featuring default full mutual $B$-orthogonalization via pluggable SVQB/DGKS `OrthoManager`, always-explicit Gram matrices, and external hard locking with tighter locking tolerances (`0.1 * tol`).

*(Part of [`cpp/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`trilinos/Trilinos`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp) |
| **Audited Revision / Reference** | Audited at commit [`7af7f4c8`](https://github.com/trilinos/Trilinos/commit/7af7f4c8) (2024-06-24, lines 131–137, 627, 1387–1718) |
| **Key Authors / Maintainers** | Ulrich L. Hetmaniuk & Richard B. Lehoucq (algorithm/original design), Heidi K. Thornquist ([`@hkthorn`](https://github.com/hkthorn)), Christopher G. Baker ([`@cgbaker`](https://github.com/cgbaker)) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | U. L. Hetmaniuk & R. B. Lehoucq, *Basis Selection in LOBPCG*, *J. Comput. Phys.* 218(1):324–332 (2006), DOI [`10.1016/j.jcp.2006.02.007`](https://doi.org/10.1016/j.jcp.2006.02.007); C. G. Baker, U. L. Hetmaniuk, R. B. Lehoucq, & H. K. Thornquist, *ACM TOMS* 36(3):13 (2009), DOI [`10.1145/1527286.1527287`](https://doi.org/10.1145/1527286.1527287) |

## Directory Structure

```text
trilinos_anasazi/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); templated scalar type (`float`/`double`, real/complex) over Epetra/Tpetra/Kokkos multivectors. |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector apps each) via recursive $KX, MX$ updates. |
| **Basis & Orthogonalization** | Defaults to `Full Ortho = true`: mutual $B$-orthogonalization $H \perp_M [X, P]$ via pluggable SVQB or DGKS `OrthoManager` plus Cholesky `POTRF`/`TRSM` on $C^H M C$ to construct $C_P \perp C_X$ (Hetmaniuk & Lehoucq Alg. 2). |
| **Gram Assembly & Rayleigh--Ritz** | Always assembles full explicit `KK, MM` Gram matrices; solves generalized dense RR. |
| **Locking & Stopping** | External hard locking in `LOBPCGSolMgr` with configurable tighter **`Locking Tolerance = 0.1 * tol`**, `Locking Quorum`, and `Max Locked` (lines 131–137). |
| **Failure Recovery & Restarts** | `LOBPCGRitzFailure` recovery is active **only when `Full Ortho = false`**; no drift refreshes or `condestG` restarts when `Full Ortho = true`. |
| **Constraints $Y$ & Final Exact RR** | Invariant auxiliary deflation vectors (`auxVecs_`) only; **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | MPI + OpenMP + Kokkos GPUs through Trilinos `Tpetra`/`Thyra` traits and `StatusTest`/`OrthoManager` abstractions. |

## Verified Findings & Notable Limitations

- Tighter locking margin (`0.1 * tol`) directly mitigates post-locking residual drift on degenerate spectra.
- Disabling `LOBPCGRitzFailure` recovery whenever `Full Ortho = true` leaves the default mode unprotected against unexpected finite-precision Gram breakdown or FP32 loss of definiteness.
- Lacks FP32/mixed-precision safeguards, operator drift refreshes, non-invariant constraints $Y$, and final exact Rayleigh--Ritz.

## Comparative Assessment

Preserves 1-matvec efficiency while delivering higher basis conditioning than single-pass CholeskyQR through default HL full orthogonalization and clean software abstractions (`OrthoManager`, `0.1*tol` locking), at the expense of elevated inner-product cost on easy problems and missing recovery/postprocessing/FP32 safeguards.

## Adoption Recommendations for `uLOBPCG`

Adopt Anasazi's **pluggable `OrthoManager` policy interface** (switching seamlessly across 1-pass CholeskyQR, shifted CholeskyQR2, DGKS, and `svqbDrop`) and **tighter locking margin (`0.1 * tol` + locking quorum)**, while keeping exception/rank-deficiency recovery active even under full orthogonalization.

## References & PDFs

- Upstream source: [`AnasaziLOBPCG.hpp`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp) and [`AnasaziLOBPCGSolMgr.hpp`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCGSolMgr.hpp).
- Local reference PDF (git-ignored publisher): `pdfs/local_pdfs/hetmaniuk_lehoucq_2006_jcp.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
