# MATLAB & GNU Octave Benchmarks (`octaveMATLAB/benchmarks/`)

Reproducible accuracy, speedup, constrained-solver, and cross-runtime benchmark drivers with runtime-tagged JSON baselines and diffs (`*_reference_matlab.json`, `*_reference_octave.json`).

## Reference Benchmark Suites ([`../blopex_lobpcg_m/benchmarks/`](../blopex_lobpcg_m/benchmarks/README.md))

- **`benchmark_lobpcg_attainable_accuracy.m`**: 16-case $\tau = 0$ attainable-accuracy sweep (`49x50x51` & `50x50x50`, $m \in \lbrace 4, 19 \rbrace$, `double` & `single`, unpreconditioned & MIC(0)), plus the instrumented matched-iterate recursive vs. true residual driver ([`run_paper_benchmarks.m`](../../docs/paper/experiments/run_paper_benchmarks.m)).
- **`benchmark_lobpcg_3d.m`**: Accuracy-gated 3-D Dirichlet Laplacian performance benchmark ($\tau = 10^{-8}$, 3 in-session repeats; illustrates truthful `failureFlag = 1` postprocessing on degenerate $50^3$ modes).
- **`benchmark_lobpcg_constraints.m`**: 18-case non-invariant linear constraints benchmark across 2-D/3-D Laplacians, 2-D Q1 generalized FEM with non-diagonal consistent mass matrices, and generalized `MikotaPair`.
- **`benchmark_lobpcg_solvers.m`** + **`scipy_lobpcg_runner.py`**: Head-to-head comparison of `lobpcg.m` (sparse & matrix-free), `scipy.sparse.linalg.lobpcg` (v1.18.1), `eigs`, and dense `eig` on `MikotaPair` (including FP32-factor/FP64-solve vs. genuine FP32 triangular solves), direct standard `Sakurai` ($n = 50, \kappa_2(S) = 1.11 \times 10^6$), and Cholesky-inverse `Sakurai` ($n = 500, 1000$).
