# Python Sources (`python/src/`)

Reference Python `uLOBPCG` implementation prototypes, Array-API adapters, and upstream patch drafts for SciPy, CuPy, PyTorch, and JAX.

## Tracked Upstream Sources

- **SciPy**: [`scipy/sparse/linalg/_eigen/lobpcg/lobpcg.py`](https://github.com/scipy/scipy/blob/main/scipy/sparse/linalg/_eigen/lobpcg/lobpcg.py) (audited at `769c3277`, 2026-09-19; benchmarked with SciPy 1.18.1).
- **PyTorch**: [`torch/_lobpcg.py`](https://github.com/pytorch/pytorch/blob/ff41e4ae/torch/_lobpcg.py) (audited at `ff41e4ae`, 2026-07-29).
- **CuPy**: [`cupyx/scipy/sparse/linalg/_lobpcg.py`](https://github.com/cupy/cupy/blob/216394dc/cupyx/scipy/sparse/linalg/_lobpcg.py) (audited at `216394dc`, 2025-06-05).
- **JAX**: [`jax/experimental/sparse/linalg.py`](https://github.com/jax-ml/jax/blob/ee6cce56/jax/experimental/sparse/linalg.py) (`lobpcg_standard`, audited at `ee6cce56`, 2026-05-07).
- **Research prototype**: [`antoine-levitt/LOBPCG`](https://github.com/antoine-levitt/LOBPCG).

## Planned `uLOBPCG` Python Deliverables

- Pure Array-API `ulobpcg` solver (NumPy / CuPy / PyTorch / JAX backends) with one-block-call reuse, all seven stabilization safeguards, `complex64` support, unified non-invariant linear constraints $Y$, optional static-shape JIT mode, and implicit reverse-mode differentiation hooks.
- Upstream SciPy PR prototypes addressing `scipy#27264`–`scipy#27272`.
