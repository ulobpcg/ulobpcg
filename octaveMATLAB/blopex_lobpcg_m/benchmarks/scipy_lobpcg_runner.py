"""Run scipy.sparse.linalg.lobpcg for the MATLAB/Octave benchmarks.

Usage:
    python scipy_lobpcg_runner.py [--scipy-lobpcg PATH] INPUT.mat OUTPUT.mat
    python scipy_lobpcg_runner.py [--scipy-lobpcg PATH] --version

An alternate lobpcg.py (e.g. from a pull request) can be selected via
--scipy-lobpcg PATH or the BLOPEX_SCIPY_LOBPCG environment variable.

INPUT.mat holds the problem written by benchmark_lobpcg_solvers.m,
benchmark_lobpcg_3d.m, or benchmark_lobpcg_constraints.m: problem
('mikota', 'sakurai', 'sakurai_inverse', 'standard', or
'mikota_constrained'), sparse matrices A and optional B, optional
constraints Y, optional lower-triangular MIC(0) factor L, initial vectors X,
tol, maxiter, and optional returnVectors flag.

OUTPUT.mat receives the sorted eigenvalues of the original problem,
optionally the matching eigenvectors (when returnVectors is true), both
histories (one row per Rayleigh-Ritz step, as returned by lobpcg), the
setup and solver times measured here, and the SciPy version string.
"""
import importlib.util
import os
import sys
import time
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


def upper_banded(matrix, bandwidth):
    """Upper banded storage of a symmetric matrix, as cholesky_banded expects."""
    banded = np.zeros((bandwidth + 1, matrix.shape[0]))
    for offset in range(bandwidth + 1):
        banded[bandwidth - offset, offset:] = matrix.diagonal(offset)
    return banded


def make_mic0_preconditioner(factor_l):
    """Wrap a sparse lower-triangular MIC(0) factor L as (L L^T)^{-1} via SuperLU."""
    lu_l = splu(csc_matrix(factor_l), permc_spec='NATURAL',
                diag_pivot_thresh=0.0)
    return lambda x: lu_l.solve(lu_l.solve(x, trans='N'), trans='T')


def run(input_path, output_path, lobpcg_path=None):
    lobpcg_fn, version_label = load_lobpcg(lobpcg_path)
    data = loadmat(input_path)
    problem = str(data['problem'][0])
    matrix_a = csc_matrix(data['A'])
    matrix_b = csc_matrix(data['B']) if ('B' in data and data['B'].size) else None
    constraints = (np.asarray(data['Y'], dtype=np.float64)
                   if ('Y' in data and data['Y'].size) else None)
    factor_l = csc_matrix(data['L']) if ('L' in data and data['L'].size) else None
    initial = np.asarray(data['X'], dtype=np.float64)
    tol = float(data['tol'].item())
    maxiter = int(data['maxiter'].item())
    return_vectors = bool('returnVectors' in data and data['returnVectors'].item())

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
        precond = make_mic0_preconditioner(factor_l) if factor_l is not None else None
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
