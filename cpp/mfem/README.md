# MFEM (`mfem::HypreLOBPCG` & `mfem::HypreAME`)

> Scalable high-order C++ finite-element wrappers exposing `hypre`'s MPI+GPU BLOPEX LOBPCG (`HypreLOBPCG`) and Auxiliary-space Maxwell Eigensolver (`HypreAME`) for matrix-free `mfem::Operator` and high-order elasticity/electromagnetic eigenproblems.

*(Part of [`cpp/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`mfem/mfem`](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp) (`linalg/hypre.hpp` lines 2163–2366; `linalg/hypre.cpp` lines 6453–6990; Examples `11p`, `12p`, `13p`, `35p`) |
| **Audited Revision / Reference** | Audited at commit [`d7092697`](https://github.com/mfem/mfem/commit/d7092697) (2026-12-18, `linalg/hypre.hpp` lines 2163–2366; `linalg/hypre.cpp` lines 6453–6990) |
| **Key Authors / Maintainers** | Tzanio Kolev ([`@tzanio`](https://github.com/tzanio)), Veselin Dobrev ([`@v-dobrev`](https://github.com/v-dobrev)), Mark Stowell ([`@mlstowell`](https://github.com/mlstowell)) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | R. Anderson et al., *MFEM: A Modular Finite Element Methods Library*, *Comput. Math. Appl.* 81:42–74 (2021), `arXiv:1911.09220`; J. Andrej et al., *High-Performance Finite Elements with MFEM*, *IJHPCA* (2024), `arXiv:2402.15940` |

## Directory Structure

```text
mfem/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($A x = \lambda M x$, $M \succ 0$); real `HYPRE_Real` (`double` or `float` matching `hypre` build) on MPI CPUs and CUDA/HIP GPUs (`HypreUsingGPU()`). |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $M$-call** ($\le m$ vector apps each) routed through `HypreLOBPCG::OperatorMatvec` to arbitrary `mfem::Operator::Mult` (supports partial-assembly matrix-free operators). |
| **Basis & Orthogonalization** | Delegates to `hypre`'s `HYPRE_LOBPCGSolve` (2007 BLOPEX single-pass $B$-CholeskyQR; no $W \perp_M X$). |
| **Gram Assembly & Rayleigh--Ritz** | Delegates to `hypre` (2007 BLOPEX implicit diagonals + host `dsygv`). |
| **Locking & Stopping** | Delegates to `hypre` (`SetTol`, `SetRelTol`, `SetMaxIter`; out-of-order soft locking). |
| **Failure Recovery & Restarts** | Inherits `hypre`'s 2007 BLOPEX core including the unpatched `sizeP = 0` flaw and lack of `explicitGramFlag`/`condestG`. |
| **Constraints $Y$ & Final Exact RR** | **Passes `NULL` for `hypre`'s constraints `con` argument** (`HYPRE_LOBPCGSolve(lobpcg_solver, NULL, ...)`, line 6755); offers `SetSubSpaceProjector` applied to initial vectors (lines 6695–6743), while `HypreAME` eliminates curl-curl gradient nullspaces automatically via `HypreAMS`. **No** final exact RR. |
| **Parallelism & API** | MPI + GPU device-memory sync (`HypreReadWrite()`, lines 6749, 6789, 6816) with seamless `HypreBoomerAMG`/`HypreAMS`/LOR preconditioners. |

## Verified Findings & Notable Limitations

- `HypreLOBPCG::Solve()` hardcodes `NULL` for hypre's constraint multivector argument (line 6755), so explicit deflation constraints $Y$ are not exposed in MFEM's `HypreLOBPCG` API (users must use `SetSubSpaceProjector` + subspace-preserving preconditioners or `HypreAME`).
- Notice a subtle cyclic-shift detail in `SetSubSpaceProjector` (lines 6699–6709): it projects `vec[i]` into `vec[i-1]` and `vec[0]` into `vec[nev-1]` to avoid aliasing while projecting all initial vectors.
- Inherits every finite-precision vulnerability of `hypre`'s 2007 BLOPEX C core; upgrading `hypre` immediately benefits all MFEM `HypreLOBPCG`/`HypreAME` users.

## Comparative Assessment

Provides an exemplary high-order FEM C++ wrapper uniting matrix-free partial-assembly operators, GPU memory coherence, and BoomerAMG/AMS preconditioning, but is numerically limited by `hypre`'s unmodernized 2007 BLOPEX core and omits explicit `Y` constraint passing.

## Adoption Recommendations for `uLOBPCG`

Adopt MFEM's **matrix-free `Operator` + GPU-memory-space-aware wrapper pattern** and **discrete-gradient nullspace / `AME` workflow**, expose explicit (invariant and non-invariant) constraint blocks $Y$, and pair MFEM with a modernized `uLOBPCG` C/C++ core.

## References & PDFs

- Upstream source: [`linalg/hypre.hpp`](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.hpp#L2163-L2366) and [`linalg/hypre.cpp`](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6453-L6990).
- Local reference PDFs (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/anderson2020_mfem_arxiv_1911.09220.pdf`, `pdfs/local_pdfs/andrej2024_mfem_hpc_arxiv_2402.15940.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
