function benchmark_lobpcg_memory(scenario, n, blockSize, maxIterations)
%BENCHMARK_LOBPCG_MEMORY One run of lobpcg for the peak memory benchmark.
%
%   BENCHMARK_LOBPCG_MEMORY(SCENARIO, N, BLOCKSIZE, MAXITERATIONS) builds a
%   problem, prints a line MARK1, runs lobpcg with residualTolerance 1e-300,
%   so that it does all MAXITERATIONS steps, and prints a line MARK2 with
%   the version of MATLAB or GNU Octave and its number of threads. The
%   driver benchmark_lobpcg_memory.py starts a fresh process for each run
%   and reads, from outside, the committed memory of the process at MARK1
%   and its peak at MARK2: the peak of a process records everything it ran,
%   so each run needs its own. BENCHMARK_LOBPCG_MEMORY without arguments
%   prints how to run the benchmark.
%
%   SCENARIO is one of
%     'normalB', 'normal'  The 1-D Laplacian of size N, with and without the
%                          mass matrix B, from generated initial vectors.
%     'reductionB', 'reductionYB', 'reduction'
%                          The same, with B, with B and two constraints Y,
%                          and without B, from initial vectors in an
%                          invariant subspace of dimension 2*BLOCKSIZE - 1
%                          (the first rows): the residuals and the
%                          directions P lose a column in most steps and
%                          are reduced, gh-27325. Y is the last two
%                          coordinate vectors, outside the subspace.
%     'largeB'             The 1-D Laplacian with B, to be run at a large
%                          block size, e.g. N = 6000, BLOCKSIZE = 1000,
%                          where the Rayleigh-Ritz step and eig dominate.
%   The initial vectors are generated as in the other benchmarks, the same
%   in MATLAB and GNU Octave, and in SciPy by benchmark_lobpcg_memory.py.
%
%   WHY MATLAB AND GNU OCTAVE PEAK DIFFERENTLY
%   The same lobpcg.m peaks differently in MATLAB R2026b (MKL) and GNU
%   Octave 10.2.0 (OpenBLAS), as measured on Windows with this benchmark
%   and with small tests of single operations, in blocks of N*BLOCKSIZE:
%   - Column indexing: MATLAB copies V(:,mask) even when every column is
%     active; Octave then returns V itself. Keeping only the active columns
%     of R and P, as SciPy does, removed the copies of MATLAB and lowered
%     its peak in normal runs by a block, but changed nothing there in
%     Octave, gh-27362.
%   - In-place arithmetic: MATLAB computes V = V - X*C for a local V in the
%     memory of V, with one temporary, X*C; Octave makes the result too.
%   - In-place calls: MATLAB lets a function called as [V, BV] = f(V, BV),
%     whose inputs and outputs have the same names, work on the caller's
%     arrays, so the reductions of R and P release each block once reduced,
%     as in SciPy; Octave passes copies, and its reductions peak higher.
%   - eig: MATLAB's eig of a dense Hermitian matrix of size m = 3*BLOCKSIZE
%     uses MKL's multithreaded solver, with about 12.8*m^2 of workspace on 8
%     threads (3.2*m^2 on one); Octave's needs about 3*m^2. MATLAB peaks
%     much higher at a large block size.
%   - Right division by a triangular factor, V/U, takes about 2.3 blocks of
%     temporaries in MATLAB and 2.0 in Octave, whereas multiplying by a
%     column-scaled inverse of U (invert_cholesky, V*invU) takes 1.0 in
%     both.
%   - Ritz update of P: R = R*cR; R = R + P*cP takes 1.0 block of
%     temporaries in MATLAB, which adds in the memory of the product, and
%     2.0 in Octave, which holds the old P, the product and the sum.
%     R = R*cR; P = P*cP; P = P + R, as in lobpcg.m, takes 1.0 in both.
%   - Order: lobpcg.m normalizes P before it computes A*R, so that A*R is
%     not kept together with the temporaries of that. This lowers the peak
%     of Octave where P is reduced; that of MATLAB stays about the same,
%     as its Ritz update, or its reduction of R, peaks as high.
%   - Octave computes A'*A of one array by a symmetric product (syrk) and
%     A'*B of two arrays by gemm, which round differently. This is no
%     memory difference, but it is why keeping only the active columns
%     changed Octave's results without B at rounding level, once some
%     columns have converged, and left MATLAB's bitwise the same.
%   - Setup: building the sparse matrices takes more transient memory in
%     Octave. The driver reports the setup's peak above the memory at
%     MARK1; the peak of a run is valid only if it is higher.
%
%   See also BENCHMARK_LOBPCG_MEMORY.PY, LOBPCG.

if nargin == 0
    fprintf(['benchmark_lobpcg_memory is run by benchmark_lobpcg_memory.py, ', ...
        'from this folder:\n  python benchmark_lobpcg_memory.py ', ...
        '--programs matlab,octave\n']);
    return
end
scriptFolder = fileparts(mfilename('fullpath'));
lobpcgFolder = fullfile(fileparts(scriptFolder), 'src');
originalPath = path;
pathCleanup = onCleanup(@() path(originalPath));
addpath(lobpcgFolder, '-begin');
warningState = warning;
warningCleanup = onCleanup(@() warning(warningState));
warning('off', 'all');

lap = @(m) spdiags(ones(m, 1) * [-1 2 -1], -1:1, m, m);
mass = @(m) spdiags(ones(m, 1) * [1/6 2/3 1/6], -1:1, m, m);
operatorB = [];
constraints = [];
switch scenario
    case {'normalB', 'normal', 'largeB'}
        operatorA = lap(n);
        if scenario(end) == 'B'
            operatorB = mass(n);
        end
        initialVectors = make_initial_vectors(n, blockSize, 1);
    case {'reductionB', 'reductionYB', 'reduction'}
        d = 2 * blockSize - 1;
        operatorA = blkdiag(lap(d), lap(n - d));
        if scenario(end) == 'B'
            operatorB = blkdiag(mass(d), mass(n - d));
        end
        initialVectors = zeros(n, blockSize);
        initialVectors(1:d, :) = make_initial_vectors(d, blockSize, 1);
        if any(scenario == 'Y')
            constraints = zeros(n, 2);
            constraints(n - 1, 1) = 1;
            constraints(n, 2) = 1;
        end
    otherwise
        error('benchmark_lobpcg_memory:scenario', ...
            'Unknown scenario %s', scenario);
end
clear lap mass d

fprintf('MARK1\n');
drawnow;
pause(2);
if isempty(constraints)
    [~, lambda] = lobpcg(initialVectors, operatorA, operatorB, 1e-300, ...
        maxIterations, 0);
else
    [~, lambda] = lobpcg(initialVectors, operatorA, operatorB, [], ...
        constraints, 1e-300, maxIterations, 0);
end
if exist('OCTAVE_VERSION', 'builtin')
    runtime = ['Octave_' OCTAVE_VERSION];
    threads = nproc;
else
    runtime = ['MATLAB_' version('-release')];
    threads = maxNumCompThreads;
end
fprintf('MARK2 %s threads=%d lambda1=%.6g\n', runtime, threads, lambda(1));
drawnow;
pause(2);
end

function vectors = make_initial_vectors(rowCount, columnCount, seed)
% Deterministic IEEE-754 integer-exact quadratic congruential generator
% producing bit-identical initial vectors in MATLAB and GNU Octave: the
% values of the generator of the other benchmarks, made one column at a
% time, so that the setup takes less memory than a run.
modulus = 67108859;
vectors = zeros(rowCount, columnCount);
for column = 1:columnCount
    indices = (column - 1) * rowCount + (1:rowCount)';
    state1 = mod(indices * 48271 + double(seed) * 69621, modulus);
    state1 = mod(state1 .* state1 + indices + 12345, modulus);
    state2 = mod(state1 .* state1 + state1 + 67890, modulus);
    state3 = mod(state2 .* state2 + state1 + 54321, modulus);
    vectors(:, column) = 2 * ((state1 / modulus - 0.5) + ...
        (state2 / modulus - 0.5) + (state3 / modulus - 0.5));
end
end
