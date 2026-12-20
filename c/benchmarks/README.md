# C Benchmarks (`c/benchmarks/`)

Serial and MPI parallel C benchmark harnesses for `BLOPEX`, `hypre`, `SLEPc`, `PRIMME`, and `uLOBPCG`.

## Planned Benchmark Suites

- 3-D Dirichlet Laplacian ($n = 125{,}000$ to $10^7$+) with AMG (`hypre` BoomerAMG) and MIC(0) preconditioning, reporting both block operator calls and equivalent single-vector applications (highlighting 1-block-call `uLOBPCG`/`PRIMME` vs. 2-call/$\le 4\,bs$-vector `SLEPc`).
- Generalized Maxwell (`HYPRE_AME`) and structural elasticity pencils.
- Attainable accuracy at $\tau = 0$ in IEEE `float` and `double` precision.
