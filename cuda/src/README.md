# CUDA / GPU-Native Sources (`cuda/src/`)

GPU-native CUDA, HIP/ROCm, and OpenACC kernels for **LOBPCG**: blocked SpMM, mixed-precision QR, GPU-resident Cholesky Rayleigh--Ritz (`potrf`/`trsm`/`syevd`), and `FP32xFP32->FP64` tall-skinny inner products.

## Tracked Upstream GPU Implementations

- **MAGMA-Sparse**: [`icl-utk-edu/magma`](https://github.com/icl-utk-edu/magma) (`slobpcg`, `dlobpcg`, `clobpcg`, `zlobpcg` with blocked GPU SpMM).
- **NVIDIA AmgX**: [`NVIDIA/AMGX`](https://github.com/NVIDIA/AMGX) (multi-GPU AMG-preconditioned iterative solvers).
- **RAPIDS `cuGraph` / legacy `nvGRAPH`**: [`rapidsai/cugraph`](https://github.com/rapidsai/cugraph) (GPU spectral graph LOBPCG).
- **GPU DFT / Physics kernels**: CUDA/HIP backends in `ABINIT`, `Octopus`, and Kokkos `MGmol`.
