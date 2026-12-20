# C++ LOBPCG Implementations (`cpp/`)

Modern C++, Trilinos/Anasazi, finite-element, Kokkos performance-portable, and electronic-structure implementations of **LOBPCG**.

## Directory Structure

```text
cpp/
├── README.md        # This overview, C++ codebase audits, and adoption roadmap
├── src/             # Modern C++ / Kokkos / template uLOBPCG sources and headers
├── tests/           # C++ unit, mixed-precision, and MPI/Kokkos regression tests
├── benchmarks/      # C++ / Kokkos / FEM / DFT performance and accuracy benchmarks
├── docs/            # Direct source-code audits (Anasazi, MFEM, Kokkos) & C++ API specs
├── papers/          # Papers anchored in C++ / Trilinos / Kokkos implementations
└── pdfs/            # Open-access manuscripts & git-ignored local_pdfs/
```

## Audited & Surveyed Open-Source Implementations

### 1. Trilinos / Anasazi (`AnasaziLOBPCG.hpp`, `AnasaziLOBPCGSolMgr.hpp`)
- **Repository**: [`trilinos/Trilinos`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp) (audited at commit `7af7f4c8`, 2024-06-24, lines 131–137, 627, 1387–1718).
- **Key Authors / Maintainers**: Ulrich L. Hetmaniuk & Richard B. Lehoucq (original algorithm/design; no verified public personal GitHub handles), Heidi K. Thornquist ([`@hkthorn`](https://github.com/hkthorn)), Christopher G. Baker ([`@cgbaker`](https://github.com/cgbaker)).
- **Publication Heritage**: Direct C++ template realization of Hetmaniuk & Lehoucq (2006), *Basis Selection in LOBPCG*, *J. Comput. Phys.* 218(1):324–332, DOI [`10.1016/j.jcp.2006.02.007`](https://doi.org/10.1016/j.jcp.2006.02.007).
- **Architecture**: **1 block $A$-call, 1 block $B$-call ($\le m$ vecs each)**; defaults to `Full Ortho = true` ($H \perp_M [X, P]$ via pluggable SVQB/DGKS `OrthoManager`, plus Cholesky `POTRF`/`TRSM` on $C^H M C$ to form $C_P \perp C_X$); always assembles full explicit `KK, MM`; external hard locking via `LOBPCGSolMgr` with tighter `Locking Tolerance = 0.1*tol`, `Locking Quorum`, and `Max Locked`; invariant `auxVecs_` only.
- **Limitations**: `LOBPCGRitzFailure` recovery is only enabled when `Full Ortho = false`; no FP32/mixed-precision safeguards, no drift refreshes, no non-invariant $Y$, no final exact RR.

### 2. MFEM (`mfem::HypreLOBPCG` & `mfem::HypreAME`)
- **Repository**: [`mfem/mfem`](https://github.com/mfem/mfem)
- **Key Maintainers**: Tzanio Kolev ([`@tzanio`](https://github.com/tzanio)), Veselin Dobrev ([`@v-dobrev`](https://github.com/v-dobrev)), Mark Stowell ([`@mlstowell`](https://github.com/mlstowell)).
- **Overview**: Scalable C++ finite-element library exposing hypre's BLOPEX LOBPCG (`HypreLOBPCG`) and Auxiliary-space Maxwell Eigensolver (`HypreAME`, built on LOBPCG) with BoomerAMG/AMS preconditioning for high-order elasticity and electromagnetic cavity eigenproblems (e.g., parallel Examples `11p`, `12p`, `35p`).

### 3. Kokkos Reduced-Precision LOBPCG / MGmol (Fattebert & Prokopenko, 2026)
- **Preprint**: J.-L. Fattebert ([`@jeanlucf22`](https://github.com/jeanlucf22)) & A. Prokopenko ([`@aprokop`](https://github.com/aprokop)), *On the Numerical Stability and Accuracy of the LOBPCG Algorithm with Reduced Precision Eigenvectors*, `arXiv:2612.13335v1` (December 8, 2026; not yet peer-reviewed; related `MGmol` repo [`llnl/mgmol`](https://github.com/llnl/mgmol)).
- **Overview**: C++/Kokkos GPU implementation (Nvidia H100) targeting memory-bound real-space Kohn--Sham DFT (`MGmol` lineage, up to $n = 1.12 \times 10^7, m = 61$). Keeps multivectors in `float32`, evaluates matrix-free $A(\cdot)$ in `float64` (cast to `float32`), accumulates explicit-diagonal Gram matrices in `float64` via custom Kokkos `FP32xFP32->FP64` GEMM kernels, uses `bfloat16` geometric multigrid preconditioning (avoiding IEEE `float16` underflow), and refreshes $AX, AP_{\mathcal{I}}$ when $\operatorname{cond}_2(M) \ge 10^8$.
- **Limitations**: Real symmetric $B = I$ only, omits $W \perp X$, drop-$P$ restarts, constraints $Y$, and public standalone code release (archived alongside [`../agnostic/`](../agnostic/README.md)).

### 4. Additional C++ Scientific Packages Using LOBPCG
- **Netgen / NGSolve** ([`NGSolve/ngsolve`](https://github.com/NGSolve/ngsolve), lead Joachim Schöberl [`@JSchoeberl`](https://github.com/JSchoeberl)): C++ multiphysics finite-element framework integrating LOBPCG/preconditioned eigensolvers for Maxwell and structural problems.
- **DFT-FE** ([`dftfeDevelopers/dftfe`](https://github.com/dftfeDevelopers/dftfe), Phani Motamarri [`@phanimotamarri`](https://github.com/phanimotamarri), Sambit Das [`@dsambit`](https://github.com/dsambit)), **SIRIUS** ([`electronic-structure/SIRIUS`](https://github.com/electronic-structure/SIRIUS), Anton Kozhevnikov [`@toxa81`](https://github.com/toxa81), Simon Pintarelli [`@simonpintarelli`](https://github.com/simonpintarelli)), **ACE-Molecule**: Large-scale C++ electronic-structure / DFT codes utilizing block-iterative subspace eigensolvers on CPUs and GPUs.
- **MAGMA-Sparse** & **NVIDIA AmgX**: C++/CUDA GPU libraries covered in detail under [`../cuda/`](../cuda/README.md).

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

1. **Adopt Anasazi's pluggable `OrthoManager` and stricter locking margin**: Abstract orthogonalization behind a clean C++ policy/concept (`SinglePassCholeskyQR`, `ShiftedCholeskyQR2`, `DGKS`, `SVQBDrop`) and default to a locking safety margin (e.g., `0.1 * tol` with configurable quorum) while keeping exception/rank-deficiency recovery active even under full orthogonalization.
2. **Adopt Kokkos-style mixed-precision controls (with generalizations)**: Support `FP32` multivectors with optional `FP64` Gram accumulation (where vendor BLAS exposes mixed-accumulation GEMM), condition-triggered refreshes that *preserve* $P_{\mathcal{I}}$, and `bfloat16` preconditioners—extended to generalized $B \succ 0$, complex Hermitian pencils, $W \perp_B X$, steepest-descent restarts, non-invariant $Y$, and final exact RR.
3. **Adopt Duersch et al. (2018) NUMA row-chunked tall-skinny GEMMs** in multi-socket CPU/Kokkos backends.
