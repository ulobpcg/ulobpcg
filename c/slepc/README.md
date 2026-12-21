# SLEPc Native LOBPCG (`src/eps/impls/cg/lobpcg/lobpcg.c`)

> PETSc/SLEPc's native MPI+GPU LOBPCG eigensolver featuring automatic block-windowed hard locking with guard vectors and drift-free full `BVMatProject` Gram assembly (at up to $4\times$ operator cost), plus the platform used for Ma et al. (2025) inner-outer PCG projection recycling.

*(Part of [`c/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`slepc/slepc`](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c) |
| **Audited Revision / Reference** | Audited at commit [`1afcbd45`](https://gitlab.com/slepc/slepc/-/commit/1afcbd45) (2026-09-21, lines 72–80, 180–379); PETSc/SLEPc also separately wraps 2007 BLOPEX via `EPSBLOPEX` |
| **Key Authors / Maintainers** | Jose E. Roman ([`@joseeroman`](https://github.com/joseeroman)), Alejandro Lamas Daviña (`alamas@unizar.es`, GitLab author of native `lobpcg.c`), Eloy Romero ([`@eromero-vlc`](https://github.com/eromero-vlc)) |
| **License** | BSD-2-Clause |
| **Primary Publication(s)** | V. Hernández, J. E. Román, & V. Vidal, *SLEPc: A Scalable and Flexible Toolkit for the Solution of Eigenvalue Problems*, *ACM TOMS* 31(3):351–362 (2005), DOI [`10.1145/1089014.1089019`](https://doi.org/10.1145/1089014.1089019); extension: T. Ma, S. Sun, F. Zheng, & P. Chen, *AMCS* 35(2):281–292 (2025), DOI [`10.61822/amcs-2025-0020`](https://doi.org/10.61822/amcs-2025-0020) |

## Directory Structure

```text
slepc/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); real and complex, compile-time PETSc scalar precision (`float32`/`float64`/`float128`). |
| **Operator Cost / Iter** | **2 block $A$-calls** (`BVMatProject(Z, A, Z)` over $nv \le 3\,bs$ + `BVMatMult(X, A, AX)` of width $bs$, totaling **$\le 4\,bs$ single-vector apps**) and analogously **2 block $B$-calls ($\le 4\,bs$ apps)** when generalized. |
| **Basis & Orthogonalization** | Orthonormalizes $R$ and $P$ **separately** via `BVOrthogonalize` (DGKS/CGS, lines 331–334) without explicit $W \perp_B X$. |
| **Gram Assembly & Rayleigh--Ritz** | Full explicit projected matrices via `BVMatProject` solved by `DSGHEP` every iteration — eliminates recursive $AX/BX$ drift at up to $4\times$ operator cost. |
| **Locking & Stopping** | Combines in-order soft locking with **automatic block-windowed hard locking and guard vectors** (`restart = 0.9`, lines 72–76, 220–282), handling $\text{nev} \gg bs$ cleanly. |
| **Failure Recovery & Restarts** | No drop-$P$ recovery on `DSGHEP` failure; aborts if $r_j^* w_j < 0$ when preconditioner checking is enabled (lines 300–313). |
| **Constraints $Y$ & Final Exact RR** | Invariant deflation subspace $Y$ (`EPSSetDeflationSpace`) only; **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | MPI + CUDA/HIP/Kokkos via PETSc `Mat`/`Vec` and SLEPc `BV`/`DS`/`ST` abstractions; also extended privately by Ma et al. (2025) with oblique-projection inner-PCG recycling. |

## Verified Findings & Notable Limitations

- Full per-step `BVMatProject` recomputation avoids recursive drift but costs up to $4\times$ the vector operator applications of one-block-call LOBPCG.
- Aborting on $r_j^* w_j < 0$ (lines 300–313) rejects indefinite or non-SPD preconditioners.
- Ma et al. (2025, open-access PDF in `pdfs/`) built oblique inner-PCG Krylov recycling on PETSc/SLEPc 3.20.1, rescuing truncated-PCG stalls at zero extra SpMVs (code not publicly released).

## Comparative Assessment

Excels on large distributed-memory runs needing $\text{nev} \gg bs$ via automatic block-windowed hard locking with guard vectors and full PETSc preconditioner interoperability, but pays up to $4\times$ operator cost per iteration and lacks $W \perp_B X$, drop-$P$ recovery, and final exact Rayleigh--Ritz.

## Adoption Recommendations for `uLOBPCG`

Adopt SLEPc's **automatic block-windowed hard locking with configurable guard vectors** (`restart` fraction & `guard` count) and turn $r_j^* w_j < 0$ into an **opt-in diagnostic warning** (never a hard abort). Do **not** adopt per-step full `BVMatProject` recomputation; retain 1 block call/iter with on-demand operator refreshes.

## References & PDFs

- Upstream source: [`src/eps/impls/cg/lobpcg/lobpcg.c`](https://gitlab.com/slepc/slepc/-/blob/1afcbd45/src/eps/impls/cg/lobpcg/lobpcg.c).
- Local open-access PDF (AMCS CC-BY-NC-ND 4.0): [`pdfs/ma2025_amcs_projection_lobpcg_oa.pdf`](pdfs/ma2025_amcs_projection_lobpcg_oa.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
