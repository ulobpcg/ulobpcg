# C++ LOBPCG Implementations (`cpp/`)

Modern C++, Trilinos/Anasazi, finite-element, Kokkos performance-portable, and quantum-chemistry implementations of **LOBPCG**.

## Directory Structure

```text
cpp/
├── README.md          # This overview, 4-implementation C++ comparison matrix, and adoption roadmap
├── src/               # Unified uLOBPCG C++20 / Kokkos template sources and headers
├── tests/             # Unified uLOBPCG C++ unit, mixed-precision, and MPI/Kokkos tests
├── benchmarks/        # C++ / Kokkos / FEM / DFT performance and accuracy benchmarks
├── docs/              # Language-level source audits & C++ policy/concept specs
├── papers/            # C++ / Trilinos / MFEM / Kokkos TeX notes
├── pdfs/              # Language-level open-access PDFs & git-ignored local_pdfs/
├── trilinos_anasazi/  # Trilinos/Anasazi (`AnasaziLOBPCG.hpp` & `AnasaziLOBPCGSolMgr.hpp`)
├── mfem/              # MFEM (`mfem::HypreLOBPCG` & `mfem::HypreAME`)
├── mgmol_kokkos/      # Kokkos Reduced-Precision LOBPCG / MGmol lineage (Fattebert & Prokopenko 2026)
└── ace_molecule/      # ACE-Molecule real-space DFT (Trilinos/Anasazi + custom GPU LOBPCG)
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Audited & Surveyed Implementations

| Implementation | Audited Commit / Reference | Key Authors / Maintainers | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**Trilinos / Anasazi**](trilinos_anasazi/README.md) | `trilinos/Trilinos` [`7af7f4c8`](https://github.com/trilinos/Trilinos/commit/7af7f4c8) (2024-06-24, `AnasaziLOBPCG.hpp`) | U. Hetmaniuk, R. Lehoucq, `@hkthorn`, `@cgbaker` | 1 $A$, 1 $B$ ($\le m$ each) | Default HL `Full Ortho` ($H \perp_M [X,P]$ via pluggable SVQB/DGKS) | Full explicit `KK,MM`; `Locking Tolerance = 0.1*tol`; templated scalar | Invariant `auxVecs_` / No |
| [**MFEM (`HypreLOBPCG`/`AME`)**](mfem/README.md) | `mfem/mfem` [`d7092697`](https://github.com/mfem/mfem/commit/d7092697) (2026-12-18, `linalg/hypre.cpp`) | `@tzanio`, `@v-dobrev`, `@mlstowell` | 1 $A$, 1 $M$ ($\le m$ each, matrix-free `Operator`) | Wraps `hypre` 2007 BLOPEX core | Wraps `hypre` implicit diag. + `dsygv`; MPI + GPU (`HypreUsingGPU`) | Passes `NULL` for `con` (uses `SetSubSpaceProjector` / `AME`) / No |
| [**Kokkos / MGmol Lineage**](mgmol_kokkos/README.md) | Preprint `arXiv:2612.13335v1` (2026-12-08; [PDF](mgmol_kokkos/pdfs/fattebert2026_reduced_prec_lobpcg_arxiv_2612.13335.pdf); `llnl/mgmol` `3ef3f9ff`) | `@jeanlucf22`, `@aprokop` | 1 $A$ ($\le m$ vecs; $B = I$) + $\kappa \ge 10^8$ refreshes | 1-pass mixed CholeskyQR; no $W \perp X$ | Explicit diag. in FP64 (`FP32xFP32->FP64` Kokkos GEMM); FP32 vecs + BF16 MG | None / No |
| [**ACE-Molecule**](ace_molecule/README.md) | `aceteam.kaist/ACE-Molecule` [`ab80aeea`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/commit/ab80aeea) (2020-07-31, `AnasazimodifiedLOBPCG.hpp` & `modifiedSVQBOrthoManager.hpp`) | S. Kang, W. Y. Kim et al. (KAIST) | 1 $A$ ($\le m$; $B = I$) | Forked Trilinos 12 HL + **`10*eps*maxLambda` SVQB drop/randomize** + OpenMP/CUDA | Explicit `KK,MM` + conditional `Op*X` refresh in SVQB; real FP64 | Invariant `auxVecs_` / No |

### Ecosystem Validation Notes
- **`DFT-FE`** (`dftfeDevelopers/dftfe`, commit `91391807`) and **`SIRIUS`** (`electronic-structure/SIRIUS`, commit `54bd03ea`): Direct source inspection verified that `DFT-FE` uses Chebyshev Filtered Subspace Iteration (`chebyshevOrthogonalizedSubspaceIterationSolver.cc`) and `SIRIUS` uses Davidson (`ev_solver_t`), rather than LOBPCG; removed from active C++ LOBPCG claims.
- **Netgen / NGSolve**: Direct inspection (`NGSolve/ngsolve`, commit `b508c813`) verified its native `LOBPCG()` lives in `python/eigenvalues.py` driving C++ `MultiVector`s; cataloged under [`../python/ngsolve/`](../python/ngsolve/README.md).
- **MAGMA-Sparse & NVIDIA AmgX**: C++/CUDA GPU libraries audited under [`../cuda/`](../cuda/README.md).

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Adopt Anasazi's pluggable `OrthoManager`**: Abstract orthogonalization behind C++ concepts/policies (`SinglePassCholeskyQR`, `ShiftedCholeskyQR2`, `DGKS`, `SVQBDrop`) while keeping rank-deficiency recovery enabled even when full orthogonalization is active. Its $0.1\tau$ locking margin is for hard locking only (see [`trilinos_anasazi/`](trilinos_anasazi/README.md)).
2. **Adopt Kokkos mixed-precision & refresh controls (generalized)**: Support optional `FP32xFP32->FP64` Gram accumulation, $P$-preserving condition-triggered operator refreshes, and `bfloat16` preconditioners—extended to $B \succ 0$, complex Hermitian pencils, $W \perp_B X$, steepest-descent restarts, non-invariant $Y$, and final exact RR.
3. **Adopt MFEM's matrix-free GPU-memory-aware wrapper design** and Duersch et al. (2018) NUMA row-chunked tall-skinny GEMMs.
