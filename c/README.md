# C LOBPCG Implementations (`c/`)

Reference C implementations, parallel MPI/GPU HPC libraries, test suites, benchmarks, and direct source-code audits for **LOBPCG**.

## Directory Structure

```text
c/
├── README.md        # This overview, 4-codebase C comparison matrix, and adoption roadmap
├── src/             # Unified uLOBPCG C99/C11 reference sources and multivector headers
├── tests/           # Unified uLOBPCG C unit, MPI, and numerical-stability tests
├── benchmarks/      # Sparse/matrix-free C & MPI benchmark drivers
├── docs/            # Language-level source audits & C API specifications
├── papers/          # C / BLOPEX / hypre / PETSc / SLEPc / PRIMME TeX notes
├── pdfs/            # Language-level open-access PDFs & git-ignored local_pdfs/
├── blopex_c/        # BLOPEX Reference C (2007 baseline, PETSc EPSBLOPEX)
├── hypre/           # hypre HYPRE_lobpcg & HYPRE_AME (MPI/GPU + HYPRE_MIXED_PRECISION)
├── slepc/           # SLEPc native LOBPCG (+ Ma et al. 2025 inner-outer PCG recycling)
└── primme/          # PRIMME (PRIMME_LOBPCG_OrthoBasis & _Window presets)
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Audited Open-Source Implementations

| Implementation | Audited Commit & Date | Key Authors / Maintainers | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**BLOPEX Reference C**](blopex_c/README.md) | `lobpcg/blopex` `lobpcg.c` (2007 baseline; [PDF](blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf)) | `@lobpcg`, M. E. Argentati, I. Lashuk, `@evgueni-ovtchinnikov` | 1 $A$, 1 $B$ ($\le m$ each) | 1-pass $B$-CholeskyQR; no $W \perp_B X$ | Implicit diag.; `dsygv`/`zhegv`; `sizeP = 0` flaw; real/complex FP64 | Invariant $Y$ / No |
| [**`hypre` `HYPRE_lobpcg` / `AME`**](hypre/README.md) | `hypre-space/hypre` [`3688ed64`](https://github.com/hypre-space/hypre/commit/3688ed64) (2026-12-03, `lobpcg.c` & `ame.c`) | BLOPEX authors; `@rfalgout`, `@oseikuffuor1` | 1 $A$, 1 $B$ ($\le m$ each) | 2007 BLOPEX 1-pass $B$-CholeskyQR; no $W \perp_B X$ | Implicit diag.; `hypre_dsygv`; **still has `sizeP = 0` flaw (L785/834/882)**; `HYPRE_MIXED_PRECISION` | Invariant $Y$ (`AME` PCG-AMG div-free) / No |
| [**SLEPc `EPSLOBPCG` / `EPSBLOPEX`**](slepc/README.md) | `slepc/slepc` [`1afcbd45`](https://gitlab.com/slepc/slepc/-/commit/1afcbd45) (2026-09-21, `lobpcg.c` & `blopex.c`; [PDF](slepc/pdfs/ma2025_amcs_projection_lobpcg_oa.pdf)) | `@joseeroman`, A. Lamas Daviña, `@eromero-vlc` | 2 $A$, 2 $B$ ($\le 4\,bs$ each) | Separate `BVOrthogonalize` on $R,P$; no $W \perp_B X$ | Full explicit `BVMatProject` + `DSGHEP`; opt. `-eps_lobpcg_checkprecond` abort (off by default) | Invariant $Y$ (`EPSBLOPEX` seq. loop) / No |
| [**PRIMME Presets**](primme/README.md) | `primme/primme` [`e5d75807`](https://github.com/primme/primme/commit/e5d75807) (2021-01-18, `primme_interface.c`, `ortho.c`, `restart.c`) | `@stathopoulos`, `@eromero-vlc` | 1 $A$ ($\le m$ vecs; $B = I$) | Iterated CGS (Daniel test) + randomization (`GD(b,3b)+b`) | Explicit $V^*AV$ (`syev`/`heev`); thick+prev-Ritz restart, windowing, `PRIMME_DYNAMIC` | Invariant $Y$ / No |

### Ecosystem Validation Note
- **`SPARC-X/SPARC`**: Direct source audit at commit [`8218d3e7`](https://github.com/SPARC-X/SPARC/commit/8218d3e7) (`src/eigenSolver.c`) confirmed SPARC uses **Chebyshev Filtered Subspace Iteration (`eigSolve_CheFSI`)**, not LOBPCG; removed from active C LOBPCG claims.

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Modernize the C BLOPEX & `hypre` core**: Fix the `sizeP = 0` indexing flaw (`if (sizeP > 0)` instead of `if (*iterationNumber > 1)` in both `blopex_abstract/krylov/lobpcg.c` and `hypre/src/krylov/lobpcg.c`), add all seven post-2007 safeguards (critical for `hypre`'s `HYPRE_MIXED_PRECISION` FP32 builds), and port `lobpcg.m`'s unified non-invariant constraints $Y$.
2. **Adopt SLEPc's block-windowed hard locking with guard vectors**: Enables $\text{nev} \gg bs$ in bounded $3\,bs$ memory; keep $r_j^* w_j < 0$ strictly as an opt-in diagnostic warning and avoid $4\,bs$ per-step `BVMatProject` recomputation.
3. **Adopt PRIMME's windowed block-size decoupling & optional `GD+k` width**: Decouple `maxBlockSize < numEvals` and expose an optional $k \ge 3$ subspace-width setting for difficult spectra.
