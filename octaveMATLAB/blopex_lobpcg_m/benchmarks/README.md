# Benchmarks — BLOPEX `lobpcg.m` (MATLAB & GNU Octave) (`octaveMATLAB/blopex_lobpcg_m/benchmarks/`)

Performance, accuracy, and cross-solver benchmarks for [`../src/lobpcg.m`](../src/lobpcg.m), verified in **MATLAB R2026b** and **GNU Octave 10.2.0**.

Each benchmark automatically puts [`../src/`](../src/README.md) (and this folder, for [`laplacian_nd.m`](laplacian_nd.m), where needed) first on the path and restores caller path, warning, and RNG state via `onCleanup`.

## Benchmark Suites

- [`benchmark_lobpcg_3d.m`](benchmark_lobpcg_3d.m):
  - Compares unpreconditioned vs. modified incomplete-Cholesky (`ichol(..., struct('michol', 'on'))`) preconditioned LOBPCG on 3-D Dirichlet Laplacians (`[49 50 51]` and `[50 50 50]`, block sizes `4` and `19`, tolerance `1e-8`) generated once per grid via [`laplacian_nd.m`](laplacian_nd.m), copied from `blopex_tools/matlab/laplacian` in [`lobpcg/blopex`](https://github.com/lobpcg/blopex), where it is tested against SciPy's `LaplacianNd`.
  - When Python with SciPy is available (`BLOPEX_PYTHON` or `python`), also runs `scipy.sparse.linalg.lobpcg` (`scipyUnpreconditioned` and `scipyModifiedIncompleteCholesky`) via [`scipy_lobpcg_runner.py`](scipy_lobpcg_runner.py) on the exact same `operatorA`, `initialVectors`, and sparse MIC(0) factor `L` (wrapped with zero-fill-in `splu` for compiled triangular solves). Set `BLOPEX_SCIPY_LOBPCG` to point to a local branch or PR `lobpcg.py` (such as [scipy#27345](https://github.com/scipy/scipy/pull/27345)).
  - Reports timing, iteration counts (Rayleigh-Ritz steps of the loop), eigenvalue/subspace/residual/orthogonality accuracy, and accuracy-gated speedups (`accuracyPassed`, `speedupValid`, `iterationReductionFactor`, `solverSpeedup`, `totalSpeedup`).
- [`benchmark_lobpcg_attainable_accuracy.m`](benchmark_lobpcg_attainable_accuracy.m):
  - Runs 16 cases across `[49 50 51]` and `[50 50 50]`, block sizes `4` and `19`, `double` and `single` precision, and unpreconditioned vs. `ichol`-preconditioned modes with `tolerance = 0`.
  - Records final eigenvalue, subspace, residual, and orthogonality errors alongside pre-stagnation best-trajectory residual norms (`minMaxResidualNorm`, `bestResidualIteration`), matched-iterate recursive vs. true double-precision residual diagnostics (`minLoopRecResidualNorm`, `bestLoopRecResidualIteration`, `trueResidualAtBestLoopRecIteration`, `minTrueResidualNorm`, `bestTrueResidualIteration`, `finalLoopRecResidualNorm`, `trueResidualAtFinalLoopIteration` via a bit-identical temporary `lobpcg_traced.m` copy), and $\log_{10}$ (`dex`) deltas against the saved baseline.
  - When Python with SciPy is available (`BLOPEX_PYTHON` or `python`), also runs paired `scipy.sparse.linalg.lobpcg` cases (`results(i).scipy`, with `tol = 1e-300` in double and `1e-35` in single) via [`scipy_lobpcg_runner.py`](scipy_lobpcg_runner.py) with matched-iterate double-precision true-residual tracking (`trackTrueResiduals = true`, `precision = 'double'/'single'`). Set `BLOPEX_SCIPY_LOBPCG` to test an alternate `lobpcg.py` (such as [scipy#27345](https://github.com/scipy/scipy/pull/27345)).
- [`benchmark_lobpcg_constraints.m`](benchmark_lobpcg_constraints.m):
  - Benchmarks `lobpcg` under non-invariant linear constraints $Y^* B x = 0$ across four problem families (18 MATLAB/Octave cases plus 14 head-to-head SciPy `lobpcg` cases via [`scipy_lobpcg_runner.py`](scipy_lobpcg_runner.py) when Python/SciPy is available):
    1. `laplacian_2d_constrained` (grid `[30 32]`, $n = 960$, $m \in \lbrace 4, 10 \rbrace$, $s = 4$): 2-D Dirichlet Laplacian with polynomial constraints `[1, x, y, x*y]`, unpreconditioned vs. MIC(0) preconditioned against exact dense `eig(Q'*A*Q)`.
    2. `generalized_fem_constrained` (grid `[30 32]`, $n = 960$, $m \in \lbrace 4, 10 \rbrace$, $s = 4$): 2-D Q1 FEM stiffness $A$ and non-diagonal consistent mass matrix $B$, unpreconditioned vs. MIC(0)(A) preconditioned against exact dense `eig(Q'*A*Q, Q'*B*Q)`.
    3. `laplacian_3d_constrained` (grid `[24 25 26]`, $n = 15{,}600$, $m \in \lbrace 4, 10 \rbrace$, $s = 4$): 3-D Dirichlet Laplacian with polynomial constraints `[1, x, y, z]`, unpreconditioned vs. MIC(0) preconditioned with cross-solver eigenvalue agreement verification.
    4. `mikota_constrained` ($n \in \lbrace 256, 512 \rbrace$, $m = 6$, $s = 3$): generalized `MikotaPair` with polynomial constraints `[1, t, t^2]` and a `single`-precision tridiagonal Cholesky preconditioner, comparing sparse, matrix-free, and SciPy `lobpcg` against exact projected dense `eig`.
  - Gates every run on convergence (`failureFlag == 0`), projected residual norm, normalized constraint violation $\lVert \hat{Y}^* B X \rVert_F$, $B$-orthonormality $\lVert X^* B X - I \rVert_F$, and eigenvalue accuracy before reporting speedups.
- [`benchmark_lobpcg_solvers.m`](benchmark_lobpcg_solvers.m):
  - Head-to-head accuracy-gated comparison of `lobpcg` (both sparse matrix and matrix-free function-handle forms) against SciPy's `lobpcg`, built-in `eigs`, and dense `eig` on three ill-conditioned benchmark families adapted from SciPy's `sparse_linalg_lobpcg.py`:
    1. `MikotaPair` ($n \in \lbrace 128, 256, 512, 1024, 2048 \rbrace$, $m = 10$): generalized pair with exact eigenvalues $1^2, \dots, m^2$ and an FP32-computed tridiagonal Cholesky factor applied via FP64 triangular solves (`double` sparse solves in MATLAB/Octave; `dpbtrs` via `cho_solve_banded` in SciPy) for `lobpcg`.
    2. `Sakurai` direct ($n = 50$, $m = 3$): 5-diagonal SPD operator with $O(n^4)$ condition number.
    3. `Sakurai` inverse ($n \in \lbrace 500, 1000 \rbrace$, $m = 3$): exact sparse Cholesky inverse iteration comparing `lobpcg` on $-S^{-1}$, `eigs` (`'la'`) on $S^{-1}$, and dense `eig` on $S$.
  - The `scipy_lobpcg` rows run `scipy.sparse.linalg.lobpcg` through [`scipy_lobpcg_runner.py`](scipy_lobpcg_runner.py) in a Python subprocess, with each problem set up as in SciPy's own benchmark. This needs no Python interface, so it works in MATLAB and GNU Octave alike. The Python executable is `BLOPEX_PYTHON` if that environment variable is set, otherwise `python` on the system path; if it cannot run SciPy, these rows are skipped. Set `BLOPEX_SCIPY_LOBPCG` (or pass `--scipy-lobpcg` to `scipy_lobpcg_runner.py`) to load a specific `lobpcg.py` file (e.g., from a local SciPy PR branch) instead of the installed module. The runner defaults `OPENBLAS_NUM_THREADS=1` before importing NumPy (unless already set in the environment). The threaded OpenBLAS 0.3.27 in NumPy 2.0.0 and SciPy 1.13.1 returned wrong products of a tall block and a small matrix when the CPUs were busy. The default problems are too small for OpenBLAS to thread anyway, so this changes none of their results. The references were made with SciPy 1.18.1 and NumPy 2.5.5 on Python 3.15. SciPy 1.13.1 and 1.17.1 gave identical results; 1.18.1 changes some SciPy iteration counts and errors by BLAS and LAPACK rounding, though no accuracy check outcome. Set `BLOPEX_PYTHON` to compare with another SciPy.
  - SciPy runs `maxiter + 1` Rayleigh-Ritz steps, so it gets `maxiter = maxIterations - 1`, and its iteration count, the Rayleigh-Ritz steps of its loop, is read from its history the same way as for `lobpcg`, up to its best iterate, with which that history ends. Its `failureFlag` is 1 if its final residual norms exceed the tolerance (or are `NaN`), as for `lobpcg`, and its times are measured in Python, without the start-up and the data transfer.

- [`benchmark_lobpcg_memory.py`](benchmark_lobpcg_memory.py), with [`benchmark_lobpcg_memory.m`](benchmark_lobpcg_memory.m):
  - Measures the peak memory of `lobpcg` in MATLAB and GNU Octave, and optionally of SciPy's `lobpcg`. Each run is a fresh process, as a process records its peak over everything it ran. The driver reads, from outside, the committed memory of the process just before the call (on Windows, the private bytes) and its peak after it (the peak pagefile usage that Windows keeps for each process), and reports their difference in blocks of $n \times k$ doubles: what `lobpcg` holds at its peak, temporaries included, beyond the problem and the initial vectors. On Linux it uses the resident set size and its peak, which count only memory written to; other systems are not supported. The transient peak of the setup is reported too; the peak of a run is valid only if higher.
  - Six scenarios, the same in all three programs and from the same initial vectors: the 1-D Laplacian of size $n = 2 \cdot 10^6$ with block size $k = 8$, with and without the mass matrix $B$; the same from initial vectors in an invariant subspace of dimension $2 k - 1$, so that the residuals and the directions $P$ lose a column in most steps and are reduced, with $B$, with $B$ and two constraints, and without $B$; and the Laplacian with $B$ at $n = 6000$, $k = 1000$, where the Rayleigh-Ritz step dominates. At a much smaller $n$, the fixed allocations of the runtimes and of BLAS add several blocks.
  - Each program gets `benchmark_lobpcg_memory_reference_<program>.json`, written if absent and never overwritten, and its `_diff.json`, as the other benchmarks do; a SciPy run with `--scipy-lobpcg` writes neither (see below). The peaks depend on the machine and on the number of threads.
  - Why MATLAB and GNU Octave peak differently, measured with this benchmark and with single operations, in MATLAB R2026b (MKL) and GNU Octave 10.2.0 (OpenBLAS) on Windows:
    - Column indexing: MATLAB copies `V(:,mask)` even when every column is active; Octave then returns `V` itself. Keeping only the active columns of $R$ and $P$, as SciPy does, removed MATLAB's copies, a block in normal runs, and changed nothing there in Octave.
    - In-place arithmetic: MATLAB computes `V = V - X*C` for a local `V` in the memory of `V`, with one temporary, `X*C`; Octave makes the result too.
    - In-place calls: MATLAB lets a function called as `[V, BV] = f(V, BV)`, whose inputs and outputs have the same names, work on the caller's arrays, so the reductions of $R$ and $P$ release each block once reduced, as in SciPy; Octave passes copies. Handing the blocks over in this form lowered MATLAB's peak in the reductions with $B$ by 3 blocks, and Octave's not at all.
    - `eig`: MATLAB's `eig` of a dense Hermitian matrix of size $m = 3 k$ uses MKL's multithreaded solver, with about $12.8 m^2$ of workspace on 8 threads ( $3.2 m^2$ on one), and Octave's about $3 m^2$; MATLAB peaks much higher at a large $k$.
    - Right division by a triangular factor, `V/U`, takes about 2.3 blocks of temporaries in MATLAB and 2.0 in Octave, whereas multiplying by a column-scaled inverse of `U` (`invert_cholesky`, `V*invU`) takes 1.0 in both.
    - Ritz update of $P$ (and likewise of $A P$ and $B P$), with the coefficients `cR` and `cP`: `R = R*cR; R = R + P*cP` takes 1.0 block of temporaries in MATLAB, which adds in the memory of the product, and 2.0 in Octave, which holds the old `P`, the product and the sum. `R = R*cR; P = P*cP; P = P + R`, as in `lobpcg.m`, takes 1.0 in both, which lowered Octave's peak in normal runs by a block.
    - Order: $P$ is $B$-orthonormalized before $A R$ is computed, so that $A R$ is not kept together with the temporaries of that. This lowered the peak where $P$ is reduced by 0.6–0.9 blocks in Octave, and by 0.6 in SciPy. MATLAB's peak stayed about the same, as its Ritz update, or its reduction of $R$, peaks as high.
    - `V*invU`, this Ritz update and this order together lowered the peaks from those in the JSON baselines by 1.0 block in MATLAB and 2.0 in Octave in normal runs, and by 0.5–0.8 and 0.9–1.5 blocks in the reductions.
    - Octave computes `A'*A` of one array by a symmetric product (`syrk`) and `A'*B` of two arrays by `gemm`, which round differently. This is no memory difference, but it is why keeping only the active columns changed Octave's results without $B$ at rounding level, once some columns have converged, and left MATLAB's bitwise the same.
  - The peaks of `lobpcg.m` (December 2026), and of SciPy's `lobpcg` in 1.18.1 and in [scipy#27345](https://github.com/scipy/scipy/pull/27345) (`--scipy-lobpcg`), in blocks of $n \times k$, on an 8-core machine with the default threads:

    | Scenario | MATLAB | GNU Octave | SciPy 1.18.1 | SciPy scipy#27345 |
    | --- | --- | --- | --- | --- |
    | `normalB` | 10.61 | 10.13 | 19.56 | 10.55 |
    | `normal` | 7.46 | 7.12 | 14.55 | 7.54 |
    | `reductionB` | 10.10 | 11.63 | 16.56 | 10.42 |
    | `reductionYB` | 10.62 | 13.01 | 16.81 | 10.92 |
    | `reduction` | 6.98 | 7.87 | 5.54 | 7.54 |
    | `largeB` | 35.89 | 19.64 | 26.31 | 16.45 |

    SciPy 1.18.1 stops in `reduction` at the first residuals that are not of full rank ([scipy#27325](https://github.com/scipy/scipy/issues/27325)), before its peak.

## Reproducibility and JSON Artifacts

- **Bit-identical cross-runtime seeding:** All benchmarks generate initial vectors with a deterministic IEEE-754 integer-exact congruential generator (`make_initial_vectors`) seeded per problem/grid/block so MATLAB and GNU Octave start from identical vectors.
- **Runtime-specific JSON outputs:** Default runs read/create runtime-tagged baselines beside each script (`*_reference_matlab.json` in MATLAB, `*_reference_octave.json` in Octave) and overwrite the corresponding `*_diff.json` file. Existing baselines are never overwritten automatically; identical reference and diff paths are rejected; reference entries are matched only when full configuration metadata agree.
- **Octave sub-epsilon JSON preservation:** Small non-zero values below `eps('double')` are preserved accurately when serialized by GNU Octave's `jsonencode`.
- Legacy untagged baselines (`benchmark_lobpcg_3d_reference.json`, `benchmark_lobpcg_attainable_accuracy_reference.json`, and their `*_diff.json` files) are retained here for historical comparison.

## Running the Benchmarks

From the root of the repository, in PowerShell (optionally set `$env:BLOPEX_SCIPY_LOBPCG = 'path\to\lobpcg.py'` to benchmark a local SciPy PR branch alongside `lobpcg.m` in `benchmark_lobpcg_3d`, `benchmark_lobpcg_attainable_accuracy`, `benchmark_lobpcg_constraints`, and `benchmark_lobpcg_solvers`):

### MATLAB
```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'octaveMATLAB\blopex_lobpcg_m\benchmarks' `
  -batch 'benchmark_lobpcg_constraints'
```

```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'octaveMATLAB\blopex_lobpcg_m\benchmarks' `
  -batch 'benchmark_lobpcg_solvers'
```

```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'octaveMATLAB\blopex_lobpcg_m\benchmarks' `
  -batch 'benchmark_lobpcg_3d'
```

```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'octaveMATLAB\blopex_lobpcg_m\benchmarks' `
  -batch 'benchmark_lobpcg_attainable_accuracy'
```

### GNU Octave
```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'octaveMATLAB/blopex_lobpcg_m/benchmarks' `
  --eval 'benchmark_lobpcg_constraints'
```

```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'octaveMATLAB/blopex_lobpcg_m/benchmarks' `
  --eval 'benchmark_lobpcg_solvers'
```

```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'octaveMATLAB/blopex_lobpcg_m/benchmarks' `
  --eval 'benchmark_lobpcg_3d'
```

```powershell
& 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
  --quiet `
  --path 'octaveMATLAB/blopex_lobpcg_m/benchmarks' `
  --eval 'benchmark_lobpcg_attainable_accuracy'
```

### Peak memory (MATLAB, GNU Octave and SciPy)
The driver starts the programs itself, from the paths in `BLOPEX_MATLAB`, `BLOPEX_OCTAVE` and `BLOPEX_PYTHON`, or `matlab`, `octave-cli` and the Python running it; it needs `psutil`. Add `--scipy-lobpcg path\to\lobpcg.py` to measure another `lobpcg.py`, e.g. that of a pull request. Such a run only prints its results, compared with the baseline of the installed SciPy if there is one: it writes no JSON file, so that the baseline and diff of the installed SciPy stay as they are.
```powershell
$env:BLOPEX_MATLAB = 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe'
$env:BLOPEX_OCTAVE = 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe'
python octaveMATLAB\blopex_lobpcg_m\benchmarks\benchmark_lobpcg_memory.py --programs matlab,octave,scipy
```
