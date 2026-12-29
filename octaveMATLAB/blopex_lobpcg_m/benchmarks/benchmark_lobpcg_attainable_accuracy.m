function accuracyResults = benchmark_lobpcg_attainable_accuracy( ...
    unpreconditionedMaxIterations, preconditionedMaxIterations, ...
    referenceJsonPath, diffJsonPath, gridShapes, blockSizes)
%BENCHMARK_LOBPCG_ATTAINABLE_ACCURACY Measure LOBPCG accuracy near its precision limit.
%
%   RESULTS = BENCHMARK_LOBPCG_ATTAINABLE_ACCURACY() runs 16 solves over
%   two 3-D Dirichlet grids, block sizes 4 and 19, double/single precision,
%   and preconditioned/unpreconditioned modes using bit-identical initial
%   vectors seeded per (gridIndex, blockIndex). Residual tolerance is zero.
%   Iteration caps default to 1000 unpreconditioned and 400 preconditioned.
%   Zero tolerance can cause rank deficiency and ill-conditioning; results
%   may stagnate or lose accuracy near the precision limit.
%
%   RESULTS = BENCHMARK_LOBPCG_ATTAINABLE_ACCURACY(UNPRECONDITIONEDMAXITERATIONS,
%   PRECONDITIONEDMAXITERATIONS, REFERENCEJSONPATH, DIFFJSONPATH, GRIDSHAPES,
%   BLOCKSIZES) sets the two iteration caps, JSON paths, and optional custom
%   grid shapes (rows of length 3) and block sizes. Default JSON paths use a
%   *_matlab.json or *_octave.json tag depending on the runtime. Reference
%   and diff paths must be distinct. Existing reference JSON is preserved; a
%   missing baseline is created and the diff file is overwritten each run.
%   Cases are matched by full configuration metadata (precision, grid shape,
%   block size, seed, preconditioner, maxIterations, and residualTolerance).
%
%   RESULTS is a struct array with configuration, iteration/failure/warning
%   metadata, final accuracy metrics, and best-trajectory residual metrics.
%   The function prints accuracy metrics only, not eigenvalues, vectors, or
%   timings. Full vectors and histories are not retained.
%
%   Accuracy metrics are computed after sorting the returned eigenvalues and
%   matching eigenvectors in ascending eigenvalue order. Exact eigenvalues
%   come from LAPLACIAN_ND. The exact reference vectors include the complete
%   eigenspace at the block's cutoff eigenvalue, so repeated eigenvalues are
%   compared as a subspace rather than by individual eigenvector directions.
%
%   MAXABSOLUTEEIGENVALUEERROR is max_i(abs(lambda_i - lambdaExact_i)).
%   MAXRELATIVEEIGENVALUEERROR is max_i(abs(lambda_i - lambdaExact_i) /
%   max(abs(lambdaExact_i), eps('double'))).
%   EIGENVECTORSUBSPACEERROR is norm(V - Q*(Q'*V), 'fro') / sqrt(k), where
%   V contains the k computed vectors and Q is an orthonormal basis for the
%   exact reference eigenspace.
%   RELATIVERESIDUAL is norm(A*V - V*diag(lambda), 'fro') /
%   max(norm(A*V, 'fro'), eps('double')). For single-precision cases, this
%   diagnostic is evaluated in double precision using the original double A.
%   FINALMAXRESIDUALNORM is max_i(norm(A*v_i - lambda_i*v_i, 2)) for the
%   postprocessed eigenvectors, while MINMAXRESIDUALNORM and
%   BESTRESIDUALITERATION record the smallest per-iteration maximum residual
%   2-norm achieved along the trajectory (including postprocessing).
%   Matched-iterate diagnostics separate recurrence residuals from true
%   double-precision residuals at the same iterate (via an isolated read-only
%   instrumented copy of lobpcg.m verified bit-identical to ../src/lobpcg.m):
%   MINLOOPRECRESIDUALNORM / BESTLOOPRECRESIDUALITERATION and
%   TRUERESIDUALATBESTLOOPRECITERATION (matched-iterate drift at the
%   recurrence minimum), MINTRUERESIDUALNORM / BESTTRUERESIDUALITERATION
%   (smallest true double-precision max residual over loop iterates), and
%   FINALLOOPRECRESIDUALNORM / TRUERESIDUALATFINALLOOPITERATION (matched
%   residuals at the final loop iterate before postprocessing).
%   ORTHOGONALITYERROR is norm(V'*V - eye(k), 'fro').
%
%   When Python with SciPy is available, the benchmark also runs paired
%   scipy.sparse.linalg.lobpcg cases via scipy_lobpcg_runner.py (using
%   tol = 1e-300 in double and 1e-35 in single so SciPy does not substitute
%   its default tolerance for tol <= 0), storing matched-iterate metrics in
%   RESULTS(i).scipy. Set BLOPEX_PYTHON to choose a Python executable and
%   BLOPEX_SCIPY_LOBPCG to test an alternate lobpcg.py (e.g. a PR branch).
%
%   MATLAB Command Window: benchmark_lobpcg_attainable_accuracy()
%
%   Windows PowerShell with MATLAB, from the root of the repository:
%       & 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
%         -sd 'octaveMATLAB\blopex_lobpcg_m\benchmarks' `
%         -batch 'benchmark_lobpcg_attainable_accuracy'
%
%   Windows PowerShell with Octave, from the root of the repository:
%       & 'C:\Program Files\GNU Octave\Octave-10.2.0\mingw64\bin\octave-cli.exe' `
%         --quiet `
%         --path 'octaveMATLAB/blopex_lobpcg_m/benchmarks' `
%         --eval 'benchmark_lobpcg_attainable_accuracy'

if nargin < 1 || isempty(unpreconditionedMaxIterations)
    unpreconditionedMaxIterations = 1000;
end
if nargin < 2 || isempty(preconditionedMaxIterations)
    preconditionedMaxIterations = 400;
end
if nargin < 3
    referenceJsonPath = '';
end
if nargin < 4
    diffJsonPath = '';
end
if nargin < 5 || isempty(gridShapes)
    gridShapes = [49, 50, 51; 50, 50, 50];
end
if nargin < 6 || isempty(blockSizes)
    blockSizes = [4, 19];
end
if size(gridShapes, 2) ~= 3
    error('BLOPEX:benchmark_lobpcg_accuracy:InvalidGridShapes', ...
        'GRIDSHAPES must be an M-by-3 matrix of positive grid dimensions.');
end
blockSizes = reshape(double(blockSizes), 1, []);
referenceJsonPath = normalize_json_path(referenceJsonPath);
diffJsonPath = normalize_json_path(diffJsonPath);

scriptFolder = fileparts(mfilename('fullpath'));
if isempty(referenceJsonPath)
    referenceJsonPath = fullfile(scriptFolder, sprintf( ...
        'benchmark_lobpcg_attainable_accuracy_reference_%s.json', ...
        accuracy_runtime_tag()));
end
if isempty(diffJsonPath)
    diffJsonPath = make_diff_path(referenceJsonPath);
end
assert_distinct_json_paths(referenceJsonPath, diffJsonPath);
lobpcgFolder = fullfile(fileparts(scriptFolder), 'src');
laplacianFolder = scriptFolder; %laplacian_nd.m sits beside this file
folders = {lobpcgFolder, laplacianFolder};
oldPathEntries = strsplit(path, pathsep);
addedFolders = {};
for folderIndex = 1:numel(folders)
    if ~any(strcmp(oldPathEntries, folders{folderIndex}))
        addpath(folders{folderIndex}, '-begin');
        addedFolders{end + 1} = folders{folderIndex}; %#ok<AGROW>
    end
end
pathCleanup = onCleanup(@() remove_added_paths(addedFolders));
rehash;
assert(strcmpi(which('lobpcg'), fullfile(lobpcgFolder, 'lobpcg.m')), ...
    'MATLAB/Octave did not resolve ../src/lobpcg.m.');

oldRng = rng;
rngCleanup = onCleanup(@() rng(oldRng));

[tracedDir, tracedCleanup] = build_traced_lobpcg(lobpcgFolder); %#ok<ASGLU>
hasScipy = scipy_lobpcg_available();

precisionNames = {'double', 'single'};
solverModes = {'unpreconditioned', 'modified incomplete-Cholesky'};
referenceClusterMargin = 16;
caseCount = size(gridShapes, 1) * numel(blockSizes) * ...
    numel(precisionNames) * numel(solverModes);
emptyCase = struct('precision', '', 'gridShape', [], 'blockSize', 0, ...
    'seed', 0, 'preconditioner', '', 'maxIterations', 0, ...
    'iterationCount', 0, 'failureFlag', 1, 'lastWarningId', '', ...
    'residualTolerance', 0, ...
    'maxAbsoluteEigenvalueError', NaN, 'maxRelativeEigenvalueError', NaN, ...
    'eigenvectorSubspaceError', NaN, 'relativeResidual', NaN, ...
    'finalMaxResidualNorm', NaN, 'minMaxResidualNorm', NaN, ...
    'bestResidualIteration', 0, ...
    'minLoopRecResidualNorm', NaN, 'bestLoopRecResidualIteration', 0, ...
    'trueResidualAtBestLoopRecIteration', NaN, ...
    'minTrueResidualNorm', NaN, 'bestTrueResidualIteration', 0, ...
    'finalLoopRecResidualNorm', NaN, ...
    'trueResidualAtFinalLoopIteration', NaN, ...
    'orthogonalityError', NaN, 'scipy', []);
accuracyResults = repmat(emptyCase, 1, caseCount);
resultIndex = 0;

for gridIndex = 1:size(gridShapes, 1)
    gridShape = gridShapes(gridIndex, :);
    boundaryConditions = repmat({'DD'}, 1, 3);
    matrixOrder = prod(gridShape);
    referenceModeCount = min(matrixOrder, max(blockSizes) + referenceClusterMargin);
    warningState = warning;
    warningCleanup = onCleanup(@() warning(warningState));
    warning('off', 'all');
    [operatorADouble, expandedEigenvalues, expandedEigenvectors] = ...
        laplacian_nd(gridShape, boundaryConditions, referenceModeCount);
    clear warningCleanup

    for blockIndex = 1:numel(blockSizes)
        blockSize = blockSizes(blockIndex);
        exactEigenvalues = expandedEigenvalues(1:blockSize);
        cutoffTolerance = 100 * eps('double') * max(1, abs(exactEigenvalues(end)));
        referenceSubspaceCount = find(...
            expandedEigenvalues <= exactEigenvalues(end) + cutoffTolerance, 1, 'last');
        if isempty(referenceSubspaceCount)
            error('BLOPEX:benchmark_lobpcg_accuracy:ReferenceSubspaceNotFound', ...
                'No exact reference subspace for grid %s, block %d.', ...
                mat2str(gridShape), blockSize);
        end
        referenceVectors = expandedEigenvectors(:, 1:referenceSubspaceCount);
        [referenceVectors, ~] = qr(referenceVectors, 0);

        seed = 1729 + gridIndex * numel(blockSizes) + blockIndex;
        initialVectorsDouble = make_initial_vectors(matrixOrder, blockSize, seed);
        for precisionIndex = 1:numel(precisionNames)
            precisionName = precisionNames{precisionIndex};
            useOctaveSingle = strcmp(precisionName, 'single') && ...
                exist('OCTAVE_VERSION', 'builtin') ~= 0;
            if strcmp(precisionName, 'single')
                initialVectors = single(initialVectorsDouble);
                if useOctaveSingle
                    operatorA = @(vectors) single(operatorADouble * double(vectors));
                    preconditionerMatrix = operatorADouble;
                else
                    operatorA = single(operatorADouble);
                    preconditionerMatrix = operatorA;
                end
            else
                operatorA = operatorADouble;
                initialVectors = initialVectorsDouble;
                preconditionerMatrix = operatorA;
            end

            preconditionerL = ichol(preconditionerMatrix, struct('michol', 'on'));
            if useOctaveSingle
                preconditioner = @(vectors) single(preconditionerL' \ ...
                    (preconditionerL \ double(vectors)));
            else
                preconditioner = @(vectors) preconditionerL' \ ...
                    (preconditionerL \ vectors);
            end
            for modeIndex = 1:numel(solverModes)
                usePreconditioner = modeIndex == 2;
                if usePreconditioner
                    currentPreconditioner = preconditioner;
                    iterationLimit = preconditionedMaxIterations;
                else
                    currentPreconditioner = [];
                    iterationLimit = unpreconditionedMaxIterations;
                end

                metrics = measure_accuracy(operatorA, operatorADouble, ...
                    initialVectors, exactEigenvalues, referenceVectors, ...
                    iterationLimit, currentPreconditioner);
                scipyMetrics = [];
                if hasScipy
                    if usePreconditioner
                        scipyL = double(preconditionerL);
                    else
                        scipyL = [];
                    end
                    scipyMetrics = run_scipy_accuracy_case( ...
                        operatorADouble, scipyL, initialVectorsDouble, ...
                        precisionName, exactEigenvalues, referenceVectors, ...
                        iterationLimit);
                end
                resultIndex = resultIndex + 1;
                accuracyResults(resultIndex) = struct(...
                    'precision', precisionName, 'gridShape', gridShape, ...
                    'blockSize', blockSize, 'seed', seed, ...
                    'preconditioner', solverModes{modeIndex}, ...
                    'maxIterations', iterationLimit, ...
                    'iterationCount', metrics.iterationCount, ...
                    'failureFlag', metrics.failureFlag, ...
                    'lastWarningId', metrics.lastWarningId, ...
                    'residualTolerance', 0, ...
                    'maxAbsoluteEigenvalueError', metrics.maxAbsoluteEigenvalueError, ...
                    'maxRelativeEigenvalueError', metrics.maxRelativeEigenvalueError, ...
                    'eigenvectorSubspaceError', metrics.eigenvectorSubspaceError, ...
                    'relativeResidual', metrics.relativeResidual, ...
                    'finalMaxResidualNorm', metrics.finalMaxResidualNorm, ...
                    'minMaxResidualNorm', metrics.minMaxResidualNorm, ...
                    'bestResidualIteration', metrics.bestResidualIteration, ...
                    'minLoopRecResidualNorm', metrics.minLoopRecResidualNorm, ...
                    'bestLoopRecResidualIteration', metrics.bestLoopRecResidualIteration, ...
                    'trueResidualAtBestLoopRecIteration', ...
                        metrics.trueResidualAtBestLoopRecIteration, ...
                    'minTrueResidualNorm', metrics.minTrueResidualNorm, ...
                    'bestTrueResidualIteration', metrics.bestTrueResidualIteration, ...
                    'finalLoopRecResidualNorm', metrics.finalLoopRecResidualNorm, ...
                    'trueResidualAtFinalLoopIteration', ...
                        metrics.trueResidualAtFinalLoopIteration, ...
                    'orthogonalityError', metrics.orthogonalityError, ...
                    'scipy', scipyMetrics);
                fprintf(['%s grid %s block %d %s (iters %d/%d): abs-lambda %.3e, ', ...
                    'rel-lambda %.3e, subspace %.3e, residual %.3e, post-max-res %.3e ', ...
                    '(rec->true %.3e->%.3e @ %d; end %.3e->%.3e; min-true %.3e @ %d), ', ...
                    'orthogonality %.3e\n'], ...
                    precisionName, mat2str(gridShape), blockSize, ...
                    solverModes{modeIndex}, metrics.iterationCount, iterationLimit, ...
                    metrics.maxAbsoluteEigenvalueError, ...
                    metrics.maxRelativeEigenvalueError, ...
                    metrics.eigenvectorSubspaceError, metrics.relativeResidual, ...
                    metrics.finalMaxResidualNorm, ...
                    metrics.minLoopRecResidualNorm, ...
                    metrics.trueResidualAtBestLoopRecIteration, ...
                    metrics.bestLoopRecResidualIteration, ...
                    metrics.finalLoopRecResidualNorm, ...
                    metrics.trueResidualAtFinalLoopIteration, ...
                    metrics.minTrueResidualNorm, ...
                    metrics.bestTrueResidualIteration, ...
                    metrics.orthogonalityError);
                if hasScipy
                    fprintf(['  SciPy %s grid %s block %d %s (iters %d/%d, ret @ %d): ', ...
                        'abs-lambda %.3e, rel-lambda %.3e, subspace %.3e, residual %.3e, ', ...
                        'post-max-res %.3e (rec->true %.3e->%.3e @ %d; end %.3e->%.3e; ', ...
                        'min-true %.3e @ %d; true@ret %.3e), orthogonality %.3e\n'], ...
                        precisionName, mat2str(gridShape), blockSize, ...
                        solverModes{modeIndex}, scipyMetrics.iterationCount, ...
                        iterationLimit, scipyMetrics.returnedIteration, ...
                        scipyMetrics.maxAbsoluteEigenvalueError, ...
                        scipyMetrics.maxRelativeEigenvalueError, ...
                        scipyMetrics.eigenvectorSubspaceError, ...
                        scipyMetrics.relativeResidual, ...
                        scipyMetrics.finalMaxResidualNorm, ...
                        scipyMetrics.minLoopRecResidualNorm, ...
                        scipyMetrics.trueResidualAtBestLoopRecIteration, ...
                        scipyMetrics.bestLoopRecResidualIteration, ...
                        scipyMetrics.finalLoopRecResidualNorm, ...
                        scipyMetrics.trueResidualAtFinalLoopIteration, ...
                        scipyMetrics.minTrueResidualNorm, ...
                        scipyMetrics.bestTrueResidualIteration, ...
                        scipyMetrics.trueResidualAtReturnedIteration, ...
                        scipyMetrics.orthogonalityError);
                end
            end
            clear preconditionerL preconditioner
        end
    end
end

if exist(referenceJsonPath, 'file') == 2
    reference = jsondecode(fileread(referenceJsonPath));
else
    write_accuracy_reference(accuracyResults, referenceJsonPath);
    reference = jsondecode(fileread(referenceJsonPath));
end
accuracyDiff = compare_accuracy_results(accuracyResults, reference);
print_accuracy_diff(accuracyDiff, referenceJsonPath);
write_json_output(accuracyDiff, diffJsonPath);
fprintf('Saved attainable-accuracy diff: %s\n', diffJsonPath);
end

function vectors = make_initial_vectors(rowCount, columnCount, seed)
% Deterministic IEEE-754 integer-exact quadratic congruential generator
% producing bit-identical initial vectors in MATLAB and GNU Octave.
modulus = 67108859;
indices = (1:(rowCount * columnCount))';
state1 = mod(indices * 48271 + double(seed) * 69621, modulus);
state1 = mod(state1 .* state1 + indices + 12345, modulus);
state2 = mod(state1 .* state1 + state1 + 67890, modulus);
state3 = mod(state2 .* state2 + s1_offset(state1) + 54321, modulus);
u1 = state1 / modulus - 0.5;
u2 = state2 / modulus - 0.5;
u3 = state3 / modulus - 0.5;
vectors = reshape(2 * (u1 + u2 + u3), rowCount, columnCount);
end

function value = s1_offset(state1)
value = state1;
end

function metrics = measure_accuracy(operatorA, operatorADouble, initialVectors, ...
        exactEigenvalues, exactVectors, maxIterations, preconditioner)
global LOBPCG_ACCURACY_TRACE_A LOBPCG_ACCURACY_TRACE_REC LOBPCG_ACCURACY_TRACE_TRUE
traceCleanup = onCleanup(@() clear_accuracy_trace_globals());
warningState = warning;
warningCleanup = onCleanup(@() warning(warningState));
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    mean(1);
end
warning('off', 'all');
lastwarn('', '');
LOBPCG_ACCURACY_TRACE_A = operatorADouble;
LOBPCG_ACCURACY_TRACE_REC = [];
LOBPCG_ACCURACY_TRACE_TRUE = [];
if isempty(preconditioner)
    [vectors, values, failureFlag, lambdaHistory, residualHistory] = ...
        lobpcg_traced(initialVectors, operatorA, 0, maxIterations, 0);
else
    [vectors, values, failureFlag, lambdaHistory, residualHistory] = ...
        lobpcg_traced(initialVectors, operatorA, [], preconditioner, 0, ...
            maxIterations, 0);
end
[~, lastWarningId] = lastwarn;
recTrace = LOBPCG_ACCURACY_TRACE_REC;
trueTrace = LOBPCG_ACCURACY_TRACE_TRUE;
clear traceCleanup
assert(numel(recTrace) == size(residualHistory, 2) - 1, ...
    'Matched-iterate trace length %d did not match history columns %d.', ...
    numel(recTrace), size(residualHistory, 2) - 1);
% Iterations: the Rayleigh-Ritz steps of the loop, between the initial and
% the postprocessing columns of the history, at most maxIterations.
iterationCount = size(lambdaHistory, 2) - 2;
if exist('gather', 'file') ~= 0 || exist('gather', 'builtin') ~= 0
    vectors = gather(vectors);
    values = gather(values);
end
vectors = double(vectors);
values = double(values(:));
imaginaryTolerance = 100 * eps('double') * max(1, norm(values, 'fro'));
if max(abs(imag(values))) > imaginaryTolerance
    error('BLOPEX:benchmark_lobpcg_accuracy:ComplexEigenvalues', ...
        'LOBPCG returned non-real eigenvalues for a real symmetric operator.');
end
values = real(values);
[values, order] = sort(values);
vectors = vectors(:, order);
absoluteErrors = abs(values - exactEigenvalues);
relativeErrors = absoluteErrors ./ max(abs(exactEigenvalues), eps('double'));
projection = exactVectors' * vectors;
operatorAVectors = operatorADouble * vectors;
residuals = operatorAVectors - bsxfun(@times, vectors, values');
finalMaxResidualNorm = max(sqrt(sum(abs(residuals).^2, 1)));
% The last history column is lobpcg's postprocessing residual; use the
% double-precision one computed above in its place.
perStepMaxResiduals = [max(double(residualHistory(:, 1:end - 1)), [], 1), ...
    finalMaxResidualNorm];
[minMaxResidualNorm, bestColumn] = min(perStepMaxResiduals);
% As a number of iterations: history column j holds the iterate after j - 1
% Rayleigh-Ritz steps, and the last one that iterate postprocessed.
bestResidualIteration = min(bestColumn, numel(perStepMaxResiduals) - 1) - 1;
% Matched-iterate loop residual summaries (0-based iteration index j - 1).
[minLoopRecResidualNorm, bestRecColumn] = min(recTrace);
bestLoopRecResidualIteration = bestRecColumn - 1;
trueResidualAtBestLoopRecIteration = trueTrace(bestRecColumn);
[minTrueResidualNorm, bestTrueColumn] = min(trueTrace);
bestTrueResidualIteration = bestTrueColumn - 1;
finalLoopRecResidualNorm = recTrace(end);
trueResidualAtFinalLoopIteration = trueTrace(end);
residualScale = max(norm(operatorAVectors, 'fro'), eps('double'));
metrics = struct('iterationCount', iterationCount, ...
    'failureFlag', failureFlag, ...
    'lastWarningId', lastWarningId, ...
    'maxAbsoluteEigenvalueError', max(absoluteErrors), ...
    'maxRelativeEigenvalueError', max(relativeErrors), ...
    'eigenvectorSubspaceError', ...
        norm(vectors - exactVectors * projection, 'fro') / sqrt(size(vectors, 2)), ...
    'relativeResidual', norm(residuals, 'fro') / residualScale, ...
    'finalMaxResidualNorm', finalMaxResidualNorm, ...
    'minMaxResidualNorm', minMaxResidualNorm, ...
    'bestResidualIteration', bestResidualIteration, ...
    'minLoopRecResidualNorm', minLoopRecResidualNorm, ...
    'bestLoopRecResidualIteration', bestLoopRecResidualIteration, ...
    'trueResidualAtBestLoopRecIteration', trueResidualAtBestLoopRecIteration, ...
    'minTrueResidualNorm', minTrueResidualNorm, ...
    'bestTrueResidualIteration', bestTrueResidualIteration, ...
    'finalLoopRecResidualNorm', finalLoopRecResidualNorm, ...
    'trueResidualAtFinalLoopIteration', trueResidualAtFinalLoopIteration, ...
    'orthogonalityError', norm(vectors' * vectors - eye(size(vectors, 2)), 'fro'));
end

function [tracedDir, cleanupObj] = build_traced_lobpcg(lobpcgFolder)
% Build a read-only instrumented copy lobpcg_traced.m in a temporary folder
% to measure exact double-precision true residuals at every loop iterate
% without altering ../src/lobpcg.m or perturbing any iterate.
tracedDir = tempname;
assert(mkdir(tracedDir), 'Could not create temporary traced-lobpcg folder.');
srcText = fileread(fullfile(lobpcgFolder, 'lobpcg.m'));
tracedText = regexprep(srcText, ...
    'function\s+\[blockVectorX,lambda,varargout\]\s*=\s*\.\.\.\s*\r?\n\s*lobpcg\(', ...
    'function [blockVectorX,lambda,varargout] = lobpcg_traced(', 'once');
assert(~strcmp(tracedText, srcText), ...
    'Failed to patch function name in lobpcg_traced.m.');
targetLine = 'residualNorms = mygather(full(sqrt(sum(conj(blockVectorR).*blockVectorR)'')));';
hookCode = [targetLine, sprintf('\n'), ...
    '        global LOBPCG_ACCURACY_TRACE_A LOBPCG_ACCURACY_TRACE_REC LOBPCG_ACCURACY_TRACE_TRUE;', sprintf('\n'), ...
    '        if ~isempty(LOBPCG_ACCURACY_TRACE_A)', sprintf('\n'), ...
    '            LOBPCG_ACCURACY_TRACE_REC(iterationNumber) = max(double(residualNorms));', sprintf('\n'), ...
    '            tmpTraceX = double(mygather(blockVectorX));', sprintf('\n'), ...
    '            tmpTraceL = double(mygather(lambda(:)));', sprintf('\n'), ...
    '            tmpTraceR = LOBPCG_ACCURACY_TRACE_A * tmpTraceX - bsxfun(@times, tmpTraceX, tmpTraceL'');', sprintf('\n'), ...
    '            LOBPCG_ACCURACY_TRACE_TRUE(iterationNumber) = max(sqrt(sum(abs(tmpTraceR).^2, 1)));', sprintf('\n'), ...
    '            clear tmpTraceX tmpTraceL tmpTraceR;', sprintf('\n'), ...
    '        end'];
matches = strfind(tracedText, targetLine);
assert(numel(matches) == 1, ...
    'Expected 1 residualNorms line in lobpcg.m, found %d.', numel(matches));
tracedText = [tracedText(1:matches - 1), hookCode, ...
    tracedText(matches + numel(targetLine):end)];
tracedFile = fullfile(tracedDir, 'lobpcg_traced.m');
fileId = fopen(tracedFile, 'w');
assert(fileId ~= -1, 'Could not write %s.', tracedFile);
fwrite(fileId, tracedText, 'char');
fclose(fileId);
addpath(tracedDir, '-begin');
cleanupObj = onCleanup(@() cleanup_traced_lobpcg(tracedDir));
rehash;

% Verify bit-for-bit identity against uninstrumented ../src/lobpcg.m.
global LOBPCG_ACCURACY_TRACE_A LOBPCG_ACCURACY_TRACE_REC LOBPCG_ACCURACY_TRACE_TRUE
warningState = warning;
warningCleanup = onCleanup(@() warning(warningState));
warning('off', 'all');
[Achk, ~, ~] = laplacian_nd([6, 7, 8], {'DD', 'DD', 'DD'}, 4);
Xchk = make_initial_vectors(size(Achk, 1), 4, 1732);
[Vref, Lref] = lobpcg(Xchk, Achk, 0, 15, 0);
LOBPCG_ACCURACY_TRACE_A = Achk;
LOBPCG_ACCURACY_TRACE_REC = [];
LOBPCG_ACCURACY_TRACE_TRUE = [];
[Vtr, Ltr] = lobpcg_traced(Xchk, Achk, 0, 15, 0);
clear_accuracy_trace_globals();
clear warningCleanup
assert(isequal(Vref, Vtr) && isequal(Lref, Ltr), ...
    'Instrumented lobpcg_traced perturbed lobpcg output.');
end

function cleanup_traced_lobpcg(tracedDir)
clear_accuracy_trace_globals();
remove_added_paths({tracedDir});
if exist(tracedDir, 'dir') == 7
    rmdir(tracedDir, 's');
end
end

function clear_accuracy_trace_globals()
global LOBPCG_ACCURACY_TRACE_A LOBPCG_ACCURACY_TRACE_REC LOBPCG_ACCURACY_TRACE_TRUE
LOBPCG_ACCURACY_TRACE_A = [];
LOBPCG_ACCURACY_TRACE_REC = [];
LOBPCG_ACCURACY_TRACE_TRUE = [];
end

function write_accuracy_reference(results, filePath)
reference = struct('schemaVersion', 1, ...
    'benchmarkName', 'LOBPCG attainable-accuracy comparison', ...
    'generatedAt', accuracy_timestamp(), ...
    'runtime', accuracy_runtime_name(), ...
    'matlabVersion', version, ...
    'residualTolerance', 0, 'cases', {results});
write_json_output(reference, filePath);
fprintf('Saved attainable-accuracy reference: %s\n', filePath);
end

function diffReport = compare_accuracy_results(currentResults, referenceStruct)
hasTopLevelTolerance = false;
topLevelResidualTolerance = NaN;
if isstruct(referenceStruct) && isfield(referenceStruct, 'cases')
    referenceCases = referenceStruct.cases;
    if isfield(referenceStruct, 'generatedAt')
        referenceGeneratedAt = referenceStruct.generatedAt;
    else
        referenceGeneratedAt = '';
    end
    if isfield(referenceStruct, 'residualTolerance') && ...
            ~isempty(referenceStruct.residualTolerance)
        hasTopLevelTolerance = true;
        topLevelResidualTolerance = double(referenceStruct.residualTolerance);
    end
else
    referenceCases = referenceStruct;
    referenceGeneratedAt = '';
end
comparisonTemplate = struct('precision', '', 'gridShape', [], 'blockSize', 0, ...
    'seed', NaN, 'preconditioner', '', 'maxIterations', NaN, ...
    'residualTolerance', NaN, 'referenceFound', false, ...
    'iterationCountDelta', NaN, 'failureFlagChanged', false, ...
    'maxAbsoluteEigenvalueErrorDelta', NaN, ...
    'maxRelativeEigenvalueErrorDelta', NaN, ...
    'eigenvectorSubspaceErrorDelta', NaN, ...
    'relativeResidualDelta', NaN, ...
    'orthogonalityErrorDelta', NaN, ...
    'trueResidualAtBestLoopRecIterationDelta', NaN, ...
    'minTrueResidualNormDelta', NaN, ...
    'maxRelativeEigenvalueErrorLog10Ratio', NaN, ...
    'eigenvectorSubspaceErrorLog10Ratio', NaN, ...
    'relativeResidualLog10Ratio', NaN, ...
    'orthogonalityErrorLog10Ratio', NaN, ...
    'trueResidualAtBestLoopRecIterationLog10Ratio', NaN, ...
    'minTrueResidualNormLog10Ratio', NaN);
comparisons = repmat(comparisonTemplate, 1, numel(currentResults));
referenceMatched = false(1, numel(referenceCases));
for currentIndex = 1:numel(currentResults)
    current = currentResults(currentIndex);
    matchIndex = [];
    for referenceIndex = 1:numel(referenceCases)
        if referenceMatched(referenceIndex)
            continue
        end
        reference = referenceCases(referenceIndex);
        if is_matching_accuracy_case(current, reference, ...
                hasTopLevelTolerance, topLevelResidualTolerance)
            matchIndex = referenceIndex;
            break
        end
    end
    comparisons(currentIndex).precision = current.precision;
    comparisons(currentIndex).gridShape = current.gridShape;
    comparisons(currentIndex).blockSize = current.blockSize;
    comparisons(currentIndex).seed = current.seed;
    comparisons(currentIndex).preconditioner = current.preconditioner;
    comparisons(currentIndex).maxIterations = current.maxIterations;
    comparisons(currentIndex).residualTolerance = current.residualTolerance;
    comparisons(currentIndex).referenceFound = ~isempty(matchIndex);
    if ~isempty(matchIndex)
        referenceMatched(matchIndex) = true;
        reference = referenceCases(matchIndex);
        comparisons(currentIndex).iterationCountDelta = ...
            current.iterationCount - reference.iterationCount;
        comparisons(currentIndex).failureFlagChanged = ...
            current.failureFlag ~= reference.failureFlag;
        comparisons(currentIndex).maxAbsoluteEigenvalueErrorDelta = ...
            current.maxAbsoluteEigenvalueError - reference.maxAbsoluteEigenvalueError;
        comparisons(currentIndex).maxRelativeEigenvalueErrorDelta = ...
            current.maxRelativeEigenvalueError - reference.maxRelativeEigenvalueError;
        comparisons(currentIndex).eigenvectorSubspaceErrorDelta = ...
            current.eigenvectorSubspaceError - reference.eigenvectorSubspaceError;
        comparisons(currentIndex).relativeResidualDelta = ...
            current.relativeResidual - reference.relativeResidual;
        comparisons(currentIndex).orthogonalityErrorDelta = ...
            current.orthogonalityError - reference.orthogonalityError;
        comparisons(currentIndex).maxRelativeEigenvalueErrorLog10Ratio = ...
            safe_log10_ratio(current.maxRelativeEigenvalueError, ...
                reference.maxRelativeEigenvalueError);
        comparisons(currentIndex).eigenvectorSubspaceErrorLog10Ratio = ...
            safe_log10_ratio(current.eigenvectorSubspaceError, ...
                reference.eigenvectorSubspaceError);
        comparisons(currentIndex).relativeResidualLog10Ratio = ...
            safe_log10_ratio(current.relativeResidual, reference.relativeResidual);
        comparisons(currentIndex).orthogonalityErrorLog10Ratio = ...
            safe_log10_ratio(current.orthogonalityError, reference.orthogonalityError);
        refTrueAtBest = get_optional_numeric_field(reference, ...
            'trueResidualAtBestLoopRecIteration');
        if ~isnan(refTrueAtBest)
            comparisons(currentIndex).trueResidualAtBestLoopRecIterationDelta = ...
                current.trueResidualAtBestLoopRecIteration - refTrueAtBest;
            comparisons(currentIndex).trueResidualAtBestLoopRecIterationLog10Ratio = ...
                safe_log10_ratio(current.trueResidualAtBestLoopRecIteration, ...
                    refTrueAtBest);
        end
        refMinTrue = get_optional_numeric_field(reference, 'minTrueResidualNorm');
        if ~isnan(refMinTrue)
            comparisons(currentIndex).minTrueResidualNormDelta = ...
                current.minTrueResidualNorm - refMinTrue;
            comparisons(currentIndex).minTrueResidualNormLog10Ratio = ...
                safe_log10_ratio(current.minTrueResidualNorm, refMinTrue);
        end
    end
end
unmatched = find(~referenceMatched);
referenceOnly = repmat(struct('precision', '', 'gridShape', [], ...
    'blockSize', 0, 'seed', NaN, 'preconditioner', '', ...
    'maxIterations', NaN, 'residualTolerance', NaN), 1, numel(unmatched));
for index = 1:numel(unmatched)
    item = referenceCases(unmatched(index));
    referenceOnly(index) = struct('precision', item.precision, ...
        'gridShape', reshape(double(item.gridShape), 1, []), ...
        'blockSize', item.blockSize, ...
        'seed', get_optional_numeric_field(item, 'seed'), ...
        'preconditioner', item.preconditioner, ...
        'maxIterations', get_optional_numeric_field(item, 'maxIterations'), ...
        'residualTolerance', get_optional_numeric_field(item, 'residualTolerance'));
end
diffReport = struct('schemaVersion', 1, 'generatedAt', accuracy_timestamp(), ...
    'referenceGeneratedAt', referenceGeneratedAt, ...
    'runtime', accuracy_runtime_name(), ...
    'matlabVersion', version, 'comparisons', comparisons, ...
    'referenceOnly', referenceOnly);
end

function tf = is_matching_accuracy_case(current, reference, ...
        hasTopLevelTolerance, topLevelResidualTolerance)
tf = false;
if hasTopLevelTolerance && ...
        ~isequal(double(current.residualTolerance), topLevelResidualTolerance)
    return
end
if ~isfield(reference, 'precision') || ~isfield(reference, 'gridShape') || ...
        ~isfield(reference, 'blockSize') || ~isfield(reference, 'seed') || ...
        ~isfield(reference, 'preconditioner') || ...
        ~isfield(reference, 'maxIterations') || ...
        ~isfield(reference, 'residualTolerance')
    return
end
tf = strcmp(current.precision, reference.precision) && ...
    isequal(reshape(double(current.gridShape), 1, []), ...
        reshape(double(reference.gridShape), 1, [])) && ...
    isequal(double(current.blockSize), double(reference.blockSize)) && ...
    isequal(double(current.seed), double(reference.seed)) && ...
    strcmp(current.preconditioner, reference.preconditioner) && ...
    isequal(double(current.maxIterations), double(reference.maxIterations)) && ...
    isequal(double(current.residualTolerance), double(reference.residualTolerance));
end

function value = get_optional_numeric_field(structure, fieldName)
if isstruct(structure) && isfield(structure, fieldName) && ...
        ~isempty(structure.(fieldName))
    value = double(structure.(fieldName));
else
    value = NaN;
end
end

function ratio = safe_log10_ratio(currentValue, referenceValue)
floorValue = realmin('double');
ratio = log10(max(double(currentValue), floorValue) / ...
    max(double(referenceValue), floorValue));
end

function print_accuracy_diff(report, referencePath)
fprintf('\nAccuracy deltas versus %s\n', referencePath);
for index = 1:numel(report.comparisons)
    item = report.comparisons(index);
    fprintf('%s grid %s block %d %s: ', item.precision, ...
        mat2str(item.gridShape), item.blockSize, item.preconditioner);
    if item.referenceFound
        fprintf('abs-lambda %+.2e, rel-lambda %+.2e (%+.2f dex), ', ...
            item.maxAbsoluteEigenvalueErrorDelta, ...
            item.maxRelativeEigenvalueErrorDelta, ...
            item.maxRelativeEigenvalueErrorLog10Ratio);
        fprintf('subspace %+.2e (%+.2f dex), residual %+.2e (%+.2f dex), ', ...
            item.eigenvectorSubspaceErrorDelta, ...
            item.eigenvectorSubspaceErrorLog10Ratio, ...
            item.relativeResidualDelta, item.relativeResidualLog10Ratio);
        fprintf('orthogonality %+.2e (%+.2f dex)\n', ...
            item.orthogonalityErrorDelta, item.orthogonalityErrorLog10Ratio);
    else
        fprintf('no matching reference\n');
    end
end
end

function write_json_output(value, filePath)
if exist('OCTAVE_VERSION', 'builtin')
    value = preserve_sub_eps_for_octave_json(value);
end
try
    jsonText = jsonencode(value, 'PrettyPrint', true);
catch
    jsonText = jsonencode(value);
end
if exist('OCTAVE_VERSION', 'builtin')
    jsonText = regexprep(jsonText, '"__SUBEPS_([^"]+)__"', '$1');
end
fileId = fopen(filePath, 'w');
assert(fileId ~= -1, 'Could not open JSON file %s.', filePath);
cleanup = onCleanup(@() fclose(fileId));
fprintf(fileId, '%s\n', jsonText);
end

function value = preserve_sub_eps_for_octave_json(value)
if isstruct(value)
    fields = fieldnames(value);
    for elementIndex = 1:numel(value)
        for fieldIndex = 1:numel(fields)
            fieldName = fields{fieldIndex};
            value(elementIndex).(fieldName) = ...
                preserve_sub_eps_for_octave_json(value(elementIndex).(fieldName));
        end
    end
elseif iscell(value)
    for elementIndex = 1:numel(value)
        value{elementIndex} = preserve_sub_eps_for_octave_json(value{elementIndex});
    end
elseif isnumeric(value) && isscalar(value) && isreal(value) && ...
        isfinite(value) && value ~= 0 && abs(double(value)) < eps('double')
    value = sprintf('__SUBEPS_%.17g__', double(value));
end
end

function pathValue = normalize_json_path(pathValue)
if isempty(pathValue)
    pathValue = '';
elseif isstring(pathValue) && isscalar(pathValue)
    pathValue = char(pathValue);
elseif ~ischar(pathValue)
    error('BLOPEX:benchmark_lobpcg_accuracy:InvalidJsonPath', ...
        'JSON paths must be character vectors or scalar strings.');
end
end

function filePath = make_diff_path(referencePath)
[folder, name, extension] = fileparts(referencePath);
if isempty(extension)
    extension = '.json';
end
runtimeSuffix = ['_', accuracy_runtime_tag()];
if numel(name) >= numel(runtimeSuffix) && ...
        strcmpi(name(end - numel(runtimeSuffix) + 1:end), runtimeSuffix)
    filePath = fullfile(folder, [name, '_diff', extension]);
else
    filePath = fullfile(folder, [name, '_diff', runtimeSuffix, extension]);
end
end

function assert_distinct_json_paths(referencePath, diffPath)
referencePath = normalize_json_path(referencePath);
diffPath = normalize_json_path(diffPath);
if isempty(referencePath) || isempty(diffPath)
    return
end
canonicalReference = canonicalize_json_path(referencePath);
canonicalDiff = canonicalize_json_path(diffPath);
if ispc
    pathsMatch = strcmpi(canonicalReference, canonicalDiff);
else
    pathsMatch = strcmp(canonicalReference, canonicalDiff);
end
if pathsMatch
    error('BLOPEX:benchmark_lobpcg_accuracy:IdenticalJsonPaths', ...
        'Reference and diff JSON paths must refer to different files: %s', ...
        canonicalReference);
end
end

function canonicalPath = canonicalize_json_path(filePath)
filePath = strtrim(normalize_json_path(filePath));
if isempty(filePath)
    canonicalPath = '';
    return
end
if ~is_absolute_path(filePath)
    if ispc && (strncmp(filePath, '\', 1) || strncmp(filePath, '/', 1))
        currentFolder = pwd;
        filePath = [currentFolder(1:2), filePath];
    else
        filePath = fullfile(pwd, filePath);
    end
end
unifiedPath = strrep(filePath, '\', '/');
prefix = '';
if ispc
    if strncmp(unifiedPath, '//', 2)
        prefix = '//';
        unifiedPath = unifiedPath(3:end);
    elseif numel(unifiedPath) >= 2 && unifiedPath(2) == ':'
        prefix = unifiedPath(1:2);
        unifiedPath = unifiedPath(3:end);
    end
elseif strncmp(unifiedPath, '/', 1)
    prefix = '/';
    unifiedPath = unifiedPath(2:end);
end
rawParts = strsplit(unifiedPath, '/');
resolvedParts = {};
for partIndex = 1:numel(rawParts)
    part = rawParts{partIndex};
    if isempty(part) || strcmp(part, '.')
        continue
    elseif strcmp(part, '..')
        if ~isempty(resolvedParts)
            resolvedParts(end) = [];
        end
    else
        resolvedParts{end + 1} = part; %#ok<AGROW>
    end
end
if isempty(resolvedParts)
    joinedParts = '';
else
    joinedParts = strjoin(resolvedParts, '/');
end
if isempty(prefix)
    canonicalPath = joinedParts;
elseif strcmp(prefix, '/') || strcmp(prefix, '//')
    canonicalPath = [prefix, joinedParts];
else
    canonicalPath = [prefix, '/', joinedParts];
end
end

function tf = is_absolute_path(filePath)
if ispc
    tf = (numel(filePath) >= 2 && filePath(2) == ':') || ...
        strncmp(filePath, '\\', 2) || strncmp(filePath, '//', 2);
else
    tf = strncmp(filePath, '/', 1);
end
end

function timestamp = accuracy_timestamp()
if exist('OCTAVE_VERSION', 'builtin')
    timestamp = datestr(now, 30);
else
    timestamp = char(datetime("now", 'Format', "yyyyMMdd'T'HHmmss"));
end
end

function tag = accuracy_runtime_tag()
if exist('OCTAVE_VERSION', 'builtin')
    tag = 'octave';
else
    tag = 'matlab';
end
end

function name = accuracy_runtime_name()
if exist('OCTAVE_VERSION', 'builtin')
    name = 'Octave';
else
    name = 'MATLAB';
end
end

function remove_added_paths(folders)
for folderIndex = 1:numel(folders)
    folder = folders{folderIndex};
    if strcmpi(folder, pwd)
        continue
    end
    currentEntries = strsplit(path, pathsep);
    if any(strcmp(currentEntries, folder))
        rmpath(folder);
    end
end
end

function available = scipy_lobpcg_available()
[status, output] = system([scipy_runner_command({'--version'}), ' 2>&1']);
available = status == 0;
if available
    fprintf('SciPy %s lobpcg runs through scipy_lobpcg_runner.py\n', strtrim(output));
else
    fprintf('SciPy lobpcg runs skipped: %s\n', strtrim(output));
end
end

function metrics = run_scipy_accuracy_case(operatorADouble, preconditionerL, ...
        initialVectorsDouble, precisionName, exactEigenvalues, exactVectors, ...
        maxIterations)
% SciPy replaces tol <= 0 with its default sqrt(eps)*n; use a sub-precision
% positive tolerance so SciPy iterates through maxIterations like lobpcg.m.
if strcmp(precisionName, 'single')
    scipyTolerance = 1e-35;
else
    scipyTolerance = 1e-300;
end
inputFile = [tempname, '.mat'];
outputFile = [tempname, '.mat'];
fileCleanup = onCleanup(@() delete_existing_files({inputFile, outputFile}));
problem = 'standard'; %#ok<NASGU>
precision = precisionName; %#ok<NASGU>
A = operatorADouble; %#ok<NASGU>
B = []; %#ok<NASGU>
Y = []; %#ok<NASGU>
L = preconditionerL; %#ok<NASGU>
X = double(initialVectorsDouble); %#ok<NASGU>
tol = scipyTolerance; %#ok<NASGU>
maxiter = maxIterations - 1; %#ok<NASGU>
returnVectors = 1; %#ok<NASGU>
trackTrueResiduals = 1; %#ok<NASGU>
if exist('OCTAVE_VERSION', 'builtin')
    save('-v7', inputFile, 'problem', 'precision', 'A', 'B', 'Y', 'L', ...
        'X', 'tol', 'maxiter', 'returnVectors', 'trackTrueResiduals');
else
    save(inputFile, 'problem', 'precision', 'A', 'B', 'Y', 'L', ...
        'X', 'tol', 'maxiter', 'returnVectors', 'trackTrueResiduals', '-v7');
end
[status, output] = system([scipy_runner_command({inputFile, outputFile}), ' 2>&1']);
if status ~= 0
    error('BLOPEX:benchmark_lobpcg_accuracy:ScipyFailed', ...
        'scipy_lobpcg_runner.py failed: %s', strtrim(output));
end
raw = load(outputFile);
clear fileCleanup

values = double(raw.eigenvalues(:));
imaginaryTolerance = 100 * eps('double') * max(1, norm(values, 'fro'));
if max(abs(imag(values))) > imaginaryTolerance
    error('BLOPEX:benchmark_lobpcg_accuracy:ComplexEigenvalues', ...
        'SciPy LOBPCG returned non-real eigenvalues for a real symmetric operator.');
end
values = real(values);
[values, order] = sort(values);
vectors = double(raw.eigenvectors(:, order));
absoluteErrors = abs(values - exactEigenvalues);
relativeErrors = absoluteErrors ./ max(abs(exactEigenvalues), eps('double'));
projection = exactVectors' * vectors;
operatorAVectors = operatorADouble * vectors;
residuals = operatorAVectors - bsxfun(@times, vectors, values');
finalMaxResidualNorm = max(sqrt(sum(abs(residuals).^2, 1)));
residualScale = max(norm(operatorAVectors, 'fro'), eps('double'));
failureFlag = double(~all(double(raw.residualNormsHistory(end, :)) <= scipyTolerance));

metrics = struct( ...
    'scipyVersion', strtrim(char(raw.scipyVersion)), ...
    'residualTolerance', scipyTolerance, ...
    'maxIterations', maxIterations, ...
    'iterationCount', double(raw.actualIterationCount), ...
    'returnedIteration', double(raw.returnedIteration), ...
    'failureFlag', failureFlag, ...
    'maxAbsoluteEigenvalueError', max(absoluteErrors), ...
    'maxRelativeEigenvalueError', max(relativeErrors), ...
    'eigenvectorSubspaceError', ...
        norm(vectors - exactVectors * projection, 'fro') / sqrt(size(vectors, 2)), ...
    'relativeResidual', norm(residuals, 'fro') / residualScale, ...
    'finalMaxResidualNorm', finalMaxResidualNorm, ...
    'minLoopRecResidualNorm', double(raw.minLoopRecResidualNorm), ...
    'bestLoopRecResidualIteration', double(raw.bestLoopRecResidualIteration), ...
    'trueResidualAtBestLoopRecIteration', ...
        double(raw.trueResidualAtBestLoopRecIteration), ...
    'minTrueResidualNorm', double(raw.minTrueResidualNorm), ...
    'bestTrueResidualIteration', double(raw.bestTrueResidualIteration), ...
    'finalLoopRecResidualNorm', double(raw.finalLoopRecResidualNorm), ...
    'trueResidualAtFinalLoopIteration', ...
        double(raw.trueResidualAtFinalLoopIteration), ...
    'trueResidualAtReturnedIteration', ...
        double(raw.trueResidualAtReturnedIteration), ...
    'orthogonalityError', ...
        norm(vectors' * vectors - eye(size(vectors, 2)), 'fro'));
end

function command = scipy_runner_command(arguments)
pythonExecutable = getenv('BLOPEX_PYTHON');
if isempty(pythonExecutable)
    pythonExecutable = 'python';
end
runner = fullfile(fileparts(mfilename('fullpath')), 'scipy_lobpcg_runner.py');
parts = [{pythonExecutable, runner}, arguments];
for index = 1:numel(parts)
    if any(parts{index} == ' ')
        parts{index} = ['"', parts{index}, '"'];
    end
end
command = strjoin(parts, ' ');
end

function delete_existing_files(paths)
for index = 1:numel(paths)
    if exist(paths{index}, 'file') == 2
        delete(paths{index});
    end
end
end
