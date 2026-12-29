"""Run scipy.sparse.linalg.lobpcg for the MATLAB/Octave benchmarks.

Usage:
    python scipy_lobpcg_runner.py [--scipy-lobpcg PATH] INPUT.mat OUTPUT.mat
    python scipy_lobpcg_runner.py [--scipy-lobpcg PATH] --version

An alternate lobpcg.py (e.g. from a pull request) can be selected via
--scipy-lobpcg PATH or the BLOPEX_SCIPY_LOBPCG environment variable.

INPUT.mat holds the problem written by benchmark_lobpcg_solvers.m,
benchmark_lobpcg_3d.m, benchmark_lobpcg_constraints.m, or
benchmark_lobpcg_attainable_accuracy.m: problem ('mikota', 'sakurai',
'sakurai_inverse', 'standard', or 'mikota_constrained'), sparse matrices A
and optional B, optional constraints Y, optional lower-triangular MIC(0)
factor L, initial vectors X, tol, maxiter, optional precision ('double' or
'single'), optional returnVectors flag, and optional trackTrueResiduals flag.

OUTPUT.mat receives the sorted eigenvalues of the original problem,
optionally the matching eigenvectors (when returnVectors is true), both
histories (one row per Rayleigh-Ritz step, as returned by lobpcg), the
setup and solver times measured here, the SciPy version string, and (when
trackTrueResiduals is true) matched-iterate double-precision true-residual
summary metrics over all executed loop iterations.
"""
import importlib.util
import inspect
import os
import sys
import time
import types
import warnings

# One OpenBLAS thread by default, set before NumPy and SciPy load their
# OpenBLAS copies. On a 16-CPU Windows machine, the threaded OpenBLAS 0.3.27
# bundled with NumPy 2.0.0, and the copy bundled with SciPy 1.13.1, returned
# wrong products of a tall block and a small square matrix, such as X @ inv(R)
# in lobpcg, with relative errors near 1, when other processes kept the CPUs
# busy, and lobpcg then broke down at random. With one thread, no product was
# ever wrong, nor with the threaded OpenBLAS of NumPy 2.1.3, 2.2.6 or 2.4.6
# or of SciPy 1.17.1.
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')

import numpy as np
import scipy
from scipy.io import loadmat, savemat
from scipy.linalg import cho_solve_banded, cholesky_banded
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu


def load_lobpcg(lobpcg_path):
    """Return (lobpcg_fn, version_label) from installed SciPy or lobpcg_path."""
    if lobpcg_path:
        spec = importlib.util.spec_from_file_location('lobpcg_variant',
                                                      lobpcg_path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        label = f'{scipy.__version__} ({os.path.abspath(lobpcg_path)})'
        return module.lobpcg, label
    from scipy.sparse.linalg import lobpcg
    return lobpcg, scipy.__version__


def load_traced_lobpcg(lobpcg_path, trace_callback):
    """Load an in-memory instrumented copy of lobpcg.py with a read-only hook.

    Hooks immediately after residualNormsHistory is updated in the main loop
    (both initial and retry passes when present) and after the post-loop
    residual evaluation, without modifying any file on disk or perturbing any
    iterate.
    """
    if lobpcg_path:
        source_path = os.path.abspath(lobpcg_path)
        label = f'{scipy.__version__} ({source_path})'
    else:
        from scipy.sparse.linalg import lobpcg as installed_lobpcg
        source_path = inspect.getfile(installed_lobpcg)
        label = scipy.__version__

    with open(source_path, 'r', encoding='utf-8') as handle:
        source = handle.read()

    patched_lines = []
    loop_hooks = 0
    post_hooks = 0
    for line in source.splitlines(keepends=True):
        patched_lines.append(line)
        stripped = line.strip()
        indent = line[:len(line) - len(line.lstrip())]
        if stripped == 'residualNormsHistory[iterationNumber, :] = residualNorms':
            patched_lines.append(
                f'{indent}_blopex_trace_hook('
                f'iterationNumber, residualNorms, blockVectorX, _lambda, False)\n'
            )
            loop_hooks += 1
        elif stripped == 'residualNormsHistory[iterationNumber + 1, :] = residualNorms':
            patched_lines.append(
                f'{indent}_blopex_trace_hook('
                f'iterationNumber + 1, residualNorms, blockVectorX, _lambda, True)\n'
            )
            post_hooks += 1

    if loop_hooks < 1 or post_hooks != 1:
        raise RuntimeError(
            f'Failed to instrument {source_path}: '
            f'found {loop_hooks} loop hook(s) and {post_hooks} post-loop hook(s).'
        )

    module = types.ModuleType('lobpcg_traced')
    module.__file__ = source_path
    module.__package__ = 'scipy.sparse.linalg._eigen.lobpcg'
    module._blopex_trace_hook = trace_callback
    exec(compile(''.join(patched_lines), source_path, 'exec'), module.__dict__)
    return module.lobpcg, label


def upper_banded(matrix, bandwidth):
    """Upper banded storage of a symmetric matrix, as cholesky_banded expects."""
    banded = np.zeros((bandwidth + 1, matrix.shape[0]))
    for offset in range(bandwidth + 1):
        banded[bandwidth - offset, offset:] = matrix.diagonal(offset)
    return banded


def make_mic0_preconditioner(factor_l, dtype=np.float64):
    """Wrap a sparse lower-triangular MIC(0) factor L as (L L^T)^{-1} via SuperLU."""
    lu_l = splu(csc_matrix(factor_l, dtype=dtype), permc_spec='NATURAL',
                diag_pivot_thresh=0.0)
    return lambda x: lu_l.solve(
        lu_l.solve(np.asarray(x, dtype=dtype), trans='N'), trans='T')


def run(input_path, output_path, lobpcg_path=None):
    data = loadmat(input_path)
    problem = str(data['problem'][0])
    precision = (str(data['precision'][0]).strip().lower()
                 if ('precision' in data and data['precision'].size)
                 else 'double')
    if precision == 'double':
        dtype = np.float64
    elif precision == 'single':
        dtype = np.float32
    else:
        raise ValueError(f'unknown precision {precision!r}')

    matrix_a_double = csc_matrix(data['A'], dtype=np.float64)
    matrix_b_double = (csc_matrix(data['B'], dtype=np.float64)
                       if ('B' in data and data['B'].size) else None)
    matrix_a = matrix_a_double.astype(dtype) if dtype != np.float64 else matrix_a_double
    matrix_b = (matrix_b_double.astype(dtype)
                if (matrix_b_double is not None and dtype != np.float64)
                else matrix_b_double)
    constraints = (np.asarray(data['Y'], dtype=dtype)
                   if ('Y' in data and data['Y'].size) else None)
    factor_l = csc_matrix(data['L']) if ('L' in data and data['L'].size) else None
    initial = np.asarray(data['X'], dtype=dtype)
    tol = float(data['tol'].item())
    maxiter = int(data['maxiter'].item())
    return_vectors = bool('returnVectors' in data and data['returnVectors'].item())
    track_true = bool('trackTrueResiduals' in data and data['trackTrueResiduals'].item())

    trace_rec = {}
    trace_true = {}
    trace_state = {'last_x_ref': None}

    if track_true:
        def trace_callback(iter_idx, residual_norms, x_block, lam, is_post_loop):
            if is_post_loop and trace_state['last_x_ref'] is x_block:
                return
            idx = int(iter_idx)
            rec_max = float(np.max(np.abs(np.asarray(residual_norms, dtype=np.float64))))
            x64 = np.asarray(x_block, dtype=np.float64)
            l64 = np.real(np.asarray(lam, dtype=np.float64)).reshape(-1)
            ax64 = matrix_a_double @ x64
            if matrix_b_double is not None:
                bx64 = matrix_b_double @ x64
                res64 = ax64 - bx64 * l64[np.newaxis, :]
            else:
                res64 = ax64 - x64 * l64[np.newaxis, :]
            true_max = float(np.max(np.linalg.norm(res64, axis=0)))
            trace_rec[idx] = rec_max
            trace_true[idx] = true_max
            trace_state['last_x_ref'] = x_block

        lobpcg_fn, version_label = load_traced_lobpcg(lobpcg_path, trace_callback)
    else:
        lobpcg_fn, version_label = load_lobpcg(lobpcg_path)

    setup_start = time.perf_counter()
    if problem in ('mikota', 'mikota_constrained'):
        factor = cholesky_banded(upper_banded(matrix_a, 1).astype(np.float32))
        operator = matrix_a
        options = dict(B=matrix_b, Y=constraints, largest=False,
                       M=lambda x: cho_solve_banded((factor, False), x))
    elif problem == 'sakurai':
        operator = matrix_a
        options = dict(largest=False)
    elif problem == 'sakurai_inverse':
        factor = cholesky_banded(upper_banded(matrix_a, 2))
        operator = lambda x: cho_solve_banded((factor, False), x)
        options = dict(largest=True)
    elif problem == 'standard':
        operator = matrix_a
        precond = (make_mic0_preconditioner(factor_l, dtype=dtype)
                   if factor_l is not None else None)
        options = dict(B=matrix_b, M=precond, Y=constraints, largest=False)
    else:
        raise ValueError(f'unknown problem {problem!r}')
    setup_seconds = time.perf_counter() - setup_start

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        solve_start = time.perf_counter()
        values, vectors, lambda_history, residual_history = lobpcg_fn(
            operator, initial, tol=tol, maxiter=maxiter,
            retLambdaHistory=True, retResidualNormsHistory=True, **options)
        solver_seconds = time.perf_counter() - solve_start
    trace_state['last_x_ref'] = None
    if problem == 'sakurai_inverse':
        values = 1.0 / values

    order = np.argsort(np.real(values))
    values = np.real(values[order])
    vectors = vectors[:, order]

    payload = {
        'eigenvalues': values.reshape(-1, 1),
        # steps-by-m also for m = 1, where SciPy's entries are scalars
        'lambdaHistory': np.asarray(lambda_history).reshape(
            len(lambda_history), -1),
        'residualNormsHistory': np.asarray(residual_history).reshape(
            len(residual_history), -1),
        'setupSeconds': setup_seconds,
        'solverSeconds': solver_seconds,
        'scipyVersion': version_label,
    }
    if return_vectors:
        payload['eigenvectors'] = vectors
    if track_true:
        if not trace_rec:
            raise RuntimeError('Matched-iterate residual trace captured no iterations.')
        iters = sorted(trace_rec.keys())
        rec_vals = np.array([trace_rec[i] for i in iters], dtype=np.float64)
        true_vals = np.array([trace_true[i] for i in iters], dtype=np.float64)
        best_rec_pos = int(np.argmin(rec_vals))
        best_true_pos = int(np.argmin(true_vals))
        returned_iter = len(residual_history) - 2
        payload.update({
            'actualIterationCount': int(iters[-1]),
            'returnedIteration': int(returned_iter),
            'minLoopRecResidualNorm': float(rec_vals[best_rec_pos]),
            'bestLoopRecResidualIteration': int(iters[best_rec_pos]),
            'trueResidualAtBestLoopRecIteration': float(true_vals[best_rec_pos]),
            'minTrueResidualNorm': float(true_vals[best_true_pos]),
            'bestTrueResidualIteration': int(iters[best_true_pos]),
            'finalLoopRecResidualNorm': float(rec_vals[-1]),
            'trueResidualAtFinalLoopIteration': float(true_vals[-1]),
            'trueResidualAtReturnedIteration': float(
                trace_true.get(returned_iter, np.nan)),
        })
    savemat(output_path, payload)


def parse_args(argv):
    lobpcg_path = os.environ.get('BLOPEX_SCIPY_LOBPCG') or None
    rest = []
    idx = 0
    while idx < len(argv):
        if argv[idx] == '--scipy-lobpcg' and idx + 1 < len(argv):
            lobpcg_path = argv[idx + 1]
            idx += 2
        else:
            rest.append(argv[idx])
            idx += 1
    return lobpcg_path, rest


if __name__ == '__main__':
    lobpcg_path, rest = parse_args(sys.argv[1:])
    if rest == ['--version']:
        _, version_label = load_lobpcg(lobpcg_path)
        print(version_label)
    elif len(rest) == 2:
        run(rest[0], rest[1], lobpcg_path=lobpcg_path)
    else:
        sys.exit(__doc__)
