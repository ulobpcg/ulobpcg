# C++ Sources (`cpp/src/`)

Header-only / modern C++17+ and Kokkos performance-portable `uLOBPCG` templates, pluggable `OrthoManager` policies, and Trilinos/MFEM integration adapters.

## Audited & Tracked Upstream C++ Codebases

- **Trilinos/Anasazi**: [`AnasaziLOBPCG.hpp`](https://github.com/trilinos/Trilinos/blob/7af7f4c8/packages/anasazi/src/AnasaziLOBPCG.hpp) & `AnasaziLOBPCGSolMgr.hpp` (commit `7af7f4c8`, 2024-06-24).
- **MFEM**: [`mfem/mfem`](https://github.com/mfem/mfem) (`HypreLOBPCG`, `HypreAME`, parallel Examples `11p`, `12p`, `35p`).
- **DFT / Multiphysics C++ codes**: `MGmol`/Kokkos (Fattebert & Prokopenko 2026), `DFT-FE`, `SIRIUS`, `Netgen/NGSolve`, `ACE-Molecule`.

## Planned `uLOBPCG` C++ Architecture

- Templated over scalar types (`float`, `double`, `std::complex<float>`, `std::complex<double>`), separate Gram accumulation type (supporting `FP32xFP32->FP64`), and pluggable `OrthoManager` policies (`SinglePassCholeskyQR`, `ShiftedCholeskyQR2`, `DGKS`, `SVQBDrop`, `RankRevealingQR`).
- Row-chunked NUMA-aware tall-skinny GEMM updates (Duersch et al., 2018) and Kokkos `View` execution spaces.
