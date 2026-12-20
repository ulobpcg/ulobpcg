# C++ Benchmarks (`cpp/benchmarks/`)

C++ / Kokkos / Trilinos / MFEM scaling, NUMA row-chunking, and mixed-precision ablation benchmarks.

## Priority Benchmarks

- **Matched FP32 vs. FP32+FP64-Gram ablation**: Directly quantifying the accuracy/speed trade-off of `FP32xFP32->FP64` Gram accumulation (Fattebert & Prokopenko 2026) vs. uniform FP32 with all seven production safeguards on identical 3-D Laplacians and initial vectors.
- **Large-block DFT scaling ($m = 100\text{--}1200$)**: Comparing `SinglePassCholeskyQR` + fallback vs. Anasazi `Full Ortho` vs. Duersch `svqbDrop` + Householder LQ on multi-socket NUMA CPUs and GPUs.
