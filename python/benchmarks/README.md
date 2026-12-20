# Python Benchmarks (`python/benchmarks/`)

Reproducible Python benchmark drivers covering SciPy, PyTorch, CuPy, JAX, and `scikit-learn` + `PyAMG` workflows.

## Benchmark Suites & Protocol

- **Cross-solver runner (`scipy_lobpcg_runner.py` lineage)**: Runs `MikotaPair` ($n = 128\text{--}2048, m = 10$, both `dpbtrs` and genuine `spbtrs`), direct standard `Sakurai` ($n = 50, \kappa_2(S) = 1.11 \times 10^6$), and Cholesky-inverse `Sakurai` ($n = 500, 1000$) with deterministic initial vectors and explicit `OPENBLAS_NUM_THREADS` / BLAS build provenance.
- **3-D Dirichlet Laplacian & Graph Laplacian suites**: Comparing SciPy + `PyAMG` AMG preconditioning against PyTorch/CuPy/JAX on CPU and GPU, reporting 1-warmup + 5-repeat `median [min, max]` wall times, operator call counts, equivalent vector applications, convergence flags, and accuracy gates.
