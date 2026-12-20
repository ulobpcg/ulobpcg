# CUDA / GPU-Native Benchmarks (`cuda/benchmarks/`)

GPU throughput, memory-footprint, host–device synchronization, and mixed-precision scaling benchmarks.

## Benchmark Focus Areas

- Blocked GPU SpMM (`Anzt et al., 2015`) scaling vs. column-by-column SpMV across block widths $m \in \{4, 16, 32, 64, 128\}$.
- Two-stage FP32$\to$FP64 refinement and mixed-precision QR speedups on consumer and data-center GPUs (contrasting low-FP64-ratio GPUs vs. high-FP64 Tensor Core GPUs such as H100/A30).
- Memory-footprint profiling for uniform FP32 vs. FP32-vectors/FP64-Gram vs. full FP64 on large 3-D Laplacians ($n \ge 10^6$).
