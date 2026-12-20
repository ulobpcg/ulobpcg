# C Sources (`c/src/`)

Reference C99/C11 `uLOBPCG` solver sources, abstract multivector interfaces, and upstream patches for BLOPEX C, `hypre`, `PETSc`/`SLEPc`, and `PRIMME`.

## Audited Upstream C Implementations

- **BLOPEX C**: [`lobpcg/blopex/blopex_abstract/krylov/lobpcg.c`](https://github.com/lobpcg/blopex/blob/master/blopex_abstract/krylov/lobpcg.c) (2007 baseline; `hypre` `HYPRE_lobpcg` & `PETSc` `EPSBLOPEX`).
- **SLEPc native**: [`slepc/slepc/src/eps/impls/cg/lobpcg/lobpcg.c`](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c) (commit `1afcbd45`, 2026-09-21).
- **PRIMME**: [`primme/primme/src/eigs/primme_interface.c`](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c) (`PRIMME_LOBPCG_OrthoBasis` & `_Window`, commit `e5d75807`, 2021-01-18).
- **SPARC**: [`SPARC-X/SPARC`](https://github.com/SPARC-X/SPARC) (C real-space DFT).

## Priority C `uLOBPCG` Engineering Targets

1. Patch the `sizeP = 0` indexing flaw in `lobpcg.c` (`if (sizeP > 0)` instead of `if (*iterationNumber > 1)` at lines 1125, 1191–1201).
2. Add single/double real/complex (`s/d/c/z`) support, $W_{\mathcal{I}} \perp_B X$, sticky scale-aware explicit Gram assembly, precision-scaled `condestG` + drop-$P$ recovery, final exact Rayleigh--Ritz, and unified non-invariant constraints $Y$.
3. Integrate SLEPc/PRIMME-style block-windowed hard locking with guard vectors for $\text{nev} \gg m$.
