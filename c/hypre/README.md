# `hypre` (`HYPRE_lobpcg` and `HYPRE_AME`)

> LLNL's production MPI+GPU parallel solver library integrating BLOPEX C LOBPCG across Struct, SStruct, and ParCSR/IJ interfaces, powering the Auxiliary-space Maxwell Eigensolver (`HYPRE_AME`) and recently extended with `HYPRE_MIXED_PRECISION` dispatch.

*(Part of [`c/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`hypre-space/hypre`](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c) (`src/krylov/lobpcg.c`, `HYPRE_lobpcg.c`, `mup_lobpcg_functions.c`, `src/parcsr_ls/ame.c`) |
| **Audited Revision / Reference** | Audited at commit [`3688ed64`](https://github.com/hypre-space/hypre/commit/3688ed64) (2026-12-03, `src/krylov/lobpcg.c` lines 1–1503; `mup_lobpcg_functions.c` lines 1–172) |
| **Key Authors / Maintainers** | BLOPEX authors (`@lobpcg`, Argentati, Lashuk, `@evgueni-ovtchinnikov`); `hypre` maintainers Rob Falgout ([`@rfalgout`](https://github.com/rfalgout)), Daniel Osei-Kuffuor ([`@oseikuffuor1`](https://github.com/oseikuffuor1)) |
| **License** | Apache-2.0 OR MIT |
| **Primary Publication(s)** | R. D. Falgout & U. M. Yang, *hypre: A Library of High Performance Preconditioners*, *ICCS 2002*, LNCS 2331:632–641 (2002); A. V. Knyazev et al. (2007), DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) |

## Directory Structure

```text
hypre/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); real `HYPRE_Real` (`double`, `float`, or `long double`, plus `HYPRE_MIXED_PRECISION` runtime dispatch via `mup_lobpcg_functions.c` lines 6–172). |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ vector apps each) with BoomerAMG, AMS, or inner-PCG preconditioning (`precondUsageMode`). |
| **Basis & Orthogonalization** | Identical to 2007 BLOPEX C: single-pass $B$-CholeskyQR (`lobpcg_MultiVectorImplicitQR`), **no** $W_{\mathcal{I}} \perp_B X$ projection. |
| **Gram Assembly & Rayleigh--Ritz** | Always implicit diagonal blocks (`Lambda`, `I`) solved on host via `hypre_dsygv` (`lobpcg_solveGEVP`, line 860). |
| **Locking & Stopping** | Out-of-order soft locking (`activeMask`); absolute and relative residual tolerances. |
| **Failure Recovery & Restarts** | **Still contains the 2007 `sizeP = 0` indexing bug** (`sizeP = 0` at line 783, followed by `if (*iterationNumber > 1)` at lines 834 and 875 reading stale `gramPAX`/`coordPX` blocks); no `explicitGramFlag`, no `condestG`, no operator refresh. |
| **Constraints $Y$ & Final Exact RR** | Invariant linear constraints $Y$ (`con` argument to `HYPRE_LOBPCGSolve`, lines 723–733); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Exascale MPI + CUDA/HIP/SYCL GPU execution via `ParCSR` multivectors (`Struct`, `SStruct`, `IJ`), plus `HYPRE_AME` curl-curl eigensolver. |

## Verified Findings & Notable Limitations

- Direct audit at commit `3688ed64` (2026-12-03) confirms `hypre/src/krylov/lobpcg.c` **still carries the exact 2007 BLOPEX `sizeP = 0` indexing flaw** at lines 783, 834, and 875.
- Although `hypre` added `HYPRE_MIXED_PRECISION` dispatch (`mup_lobpcg_functions.c`, `AUTOTEST/runtests-lobpcg-mixed`), the underlying `lobpcg_solve` loop still omits $W_{\mathcal{I}} \perp_B X$ and sticky explicit-Gram switching—making single-precision `hypre` LOBPCG susceptible to implicit-Gram indefiniteness (Proposition A.1).
- Supports both direct preconditioner application (`-pcgitr 0`) and inner-PCG preconditioning seamlessly across BoomerAMG/AMS.

## Comparative Assessment

Provides unmatched MPI+GPU algebraic multigrid (BoomerAMG) and Maxwell (AMS/AME) preconditioning infrastructure around LOBPCG, but its numerical LOBPCG core remains frozen at 2007 BLOPEX—creating a major stability risk especially under `hypre`'s newer single/mixed-precision build modes.

## Adoption Recommendations for `uLOBPCG`

Adopt `hypre`'s **BoomerAMG / AMS / AME preconditioner integration** and **multi-precision dispatch layer**, and prioritize upstreaming the `sizeP > 0` fix plus all seven post-2007 safeguards ($W \perp_B X$, sticky scale-aware explicit Gram, capped `condestG` drop-$P$ restart, final exact RR) into `hypre/src/krylov/lobpcg.c`.

## References & PDFs

- Upstream source: [`src/krylov/lobpcg.c`](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/lobpcg.c) and [`mup_lobpcg_functions.c`](https://github.com/hypre-space/hypre/blob/3688ed64/src/krylov/mup_lobpcg_functions.c).
- User manual source: [`src/docs/usr-manual/solvers-lobpcg.rst`](https://github.com/hypre-space/hypre/blob/3688ed64/src/docs/usr-manual/solvers-lobpcg.rst).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
