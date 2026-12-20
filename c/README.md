# C LOBPCG Implementations (`c/`)

Reference C implementations, parallel MPI/HPC libraries, test suites, benchmarks, and source-code audits for **LOBPCG**.

## Directory Structure

```text
c/
├── README.md        # This overview, 4-codebase C audit, and adoption roadmap
├── src/             # C reference / uLOBPCG sources, headers, and patches
├── tests/           # C unit, MPI, and numerical-stability tests
├── benchmarks/      # Sparse/matrix-free C & MPI benchmark drivers
├── docs/            # Source audits (BLOPEX C sizeP=0 flaw, SLEPc, PRIMME) & API specs
├── papers/          # Papers anchored in C / hypre / PETSc / SLEPc implementations
└── pdfs/            # Open-access manuscripts & git-ignored local_pdfs/
```

## Audited Open-Source Implementations

### 1. BLOPEX Reference C (`blopex_abstract/krylov/lobpcg.c`) — `hypre` & `PETSc`
- **Repository**: [`lobpcg/blopex`](https://github.com/lobpcg/blopex/blob/master/blopex_abstract/krylov/lobpcg.c) (2007 baseline, lines 898–1201; integrated in [`hypre-space/hypre`](https://github.com/hypre-space/hypre) as `HYPRE_lobpcg` / `HYPRE_AME` and wrapped in `PETSc`/`SLEPc` via `EPSBLOPEX`).
- **Key Authors / Maintainers**: Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), Merico E. Argentati, Ilya Lashuk, Evgueni E. Ovtchinnikov ([`@evgueni-ovtchinnikov`](https://github.com/evgueni-ovtchinnikov)); `hypre` maintainers Rob Falgout ([`@rfalgout`](https://github.com/rfalgout)), Daniel Osei-Kuffuor ([`@oseikuffuor1`](https://github.com/oseikuffuor1)).
- **Publication**: A. V. Knyazev, M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov, *Block Locally Optimal Preconditioned Eigenvalue Xolvers (BLOPEX) in hypre and PETSc*, *SIAM J. Sci. Comput.* 29(5):2224–2239 (2007), DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624).
- **Architecture**: 1 block $A$-call, 1 block $B$-call ($\le m$ vecs each); abstract multivector interface; out-of-order soft locking; single-pass $B$-CholeskyQR; implicit diagonal Gram matrices (`Lambda`, `I`); LAPACK `dsygv`; IEEE `double` only; invariant $Y$-deflation $W_{\mathcal{I}} \gets W_{\mathcal{I}} - Y(Y^* B Y)^{-1}(BY)^* W_{\mathcal{I}}$ (lines 717–754, 997–1010).
- **Documented Vulnerabilities** (Section 2.1 of *Toward Efficient and Stable LOBPCG*):
  1. Omits $W_{\mathcal{I}} \perp_B X$ projection and uses implicit diagonals (susceptible to indefinite $\widehat{G}_B^{\mathrm{imp}}$, Proposition A.1).
  2. `double` only; incompatible with `float32` / mixed precision.
  3. **Undocumented `sizeP = 0` indexing flaw**: When Cholesky of $P_{\mathcal{I}}^* \widehat{BP}_{\mathcal{I}}$ fails, `lobpcg.c` sets `sizeP = 0` (lines 1062, 1080), falls back to $[X, W_{\mathcal{I}}]$, and `solveGEVP` overwrites `exitFlag = 0` (line 1170), causing subsequent `if (*iterationNumber > 1)` checks (lines 1125, 1191–1201) to read stale `gramPAX` entries and silently corrupt $P$ and $X$.
  4. No operator refresh or final exact Rayleigh--Ritz.

### 2. SLEPc Native LOBPCG (`src/eps/impls/cg/lobpcg/lobpcg.c`)
- **Repository**: [`slepc/slepc`](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c) (audited at commit `1afcbd45`, 2026-09-21, lines 72–80, 180–379).
- **Key Authors / Maintainers**: Jose E. Roman ([`@joseeroman`](https://github.com/joseeroman)), Alejandro Lamas Daviña (GitLab author of SLEPc native `lobpcg.c`; no verified personal GitHub handle), Eloy Romero ([`@eromero-vlc`](https://github.com/eromero-vlc)).
- **Architecture**: Orthonormalizes $R$ and $P$ separately via `BVOrthogonalize` (DGKS/CGS, no $W \perp_B X$); solves `DSGHEP` without drop-$P$ recovery; aborts if $r_j^* w_j < 0$ when preconditioner checking is enabled (lines 300–313); combines in-order soft locking with automatic block-windowed hard locking and guard vectors (`restart = 0.9`, lines 72–76, 220–282); invariant $Y$ only; no final exact RR.
- **Operator Cost / Iter**: **2 block $A$-calls** (`BVMatProject(Z, A, Z)` over $nv \le 3\,bs$ plus `BVMatMult(X, A, AX)` of width $bs$, totaling $\le 4\,bs$ single-vector apps; analogously 2 block $B$-calls of $\le 4\,bs$ apps when generalized). Eliminates recursive drift at up to $4\times$ operator cost.
- **Research Extension**: Ma, Sun, Zheng, & Chen (2025, *AMCS*, DOI `10.61822/amcs-2025-0020`) built inner-outer truncated-PCG oblique-projection recycling on top of PETSc/SLEPc 3.20.1 (code not publicly released; see [`../agnostic/`](../agnostic/README.md)).

### 3. PRIMME (`PRIMME_LOBPCG_OrthoBasis` & `_Window`)
- **Repository**: [`primme/primme`](https://github.com/primme/primme/blob/e5d75807/src/eigs/primme_interface.c) (audited at commit `e5d75807`, 2021-01-18, lines 275–276, 462–494).
- **Key Authors / Maintainers**: Andreas Stathopoulos ([`@stathopoulos`](https://github.com/stathopoulos)), Eloy Romero ([`@eromero-vlc`](https://github.com/eromero-vlc)).
- **Architecture**: Configures its MPI/GPU orthonormal generalized-Davidson (`GD+k`) engine as `GD(block, 3*block)+block` (`maxPrevRetain = block`, `RightX = 1`), preserving **1 block $A$-call ($\le m$ vecs)** per step with full orthonormalization, locking, windowing (`maxBlockSize < numEvals`), single-vector interior safeguards (lines 477–483), and `PRIMME_DYNAMIC` method switching (line 495). Supports invariant $Y$; omits sticky FP32 explicit-Gram controls and final exact RR.

### 4. Domain-Specific C Implementations
- **SPARC** ([`SPARC-X/SPARC`](https://github.com/SPARC-X/SPARC)): High-performance C real-space finite-difference Kohn--Sham DFT code (lead developers Phanish Suryanarayana [`@phanish-suryanarayana`](https://github.com/phanish-suryanarayana), Qimen Xu [`@xuqimen`](https://github.com/xuqimen)) utilizing block-iterative eigensolvers on MPI CPUs and GPUs.

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

1. **Modernize the C BLOPEX core**: Fix the `sizeP = 0` indexing bug (`if (sizeP > 0)` instead of `if (*iterationNumber > 1)`), add all seven post-2007 safeguards ($W \perp_B X$, sticky scale-aware explicit Gram, precision-scaled `condestG` + drop-$P$ restart, `float`/`double` real & complex types, final exact RR), and port `lobpcg.m`'s unified non-invariant constraint $Y$ formulation into a clean C99/C11 core library.
2. **Adopt SLEPc's block-windowed hard locking with guard vectors**: Enable $\text{nev} \gg bs$ eigenpairs in bounded $3\,bs$ memory; turn SLEPc's $r_j^* w_j < 0$ abort into an opt-in diagnostic warning; do *not* adopt per-step full `BVMatProject` recomputation.
3. **Adopt PRIMME's windowed block-size decoupling and optional `GD+k` subspace width**: Support `maxBlockSize < numEvals` and an optional $k \ge 3$ block-width parameter for slowly converging spectra when extra memory is available.
