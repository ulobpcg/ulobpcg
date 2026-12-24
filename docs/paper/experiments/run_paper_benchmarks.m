function summary = run_paper_benchmarks(outputJsonPath, mode, lobpcgDir)
%RUN_PAPER_BENCHMARKS Reproducible benchmark & trace driver for the SIAM SISC paper.
%
%   SUMMARY = RUN_PAPER_BENCHMARKS() executes all three numerical experiment
%   suites reported in Section 4 of "Toward Efficient and Stable LOBPCG" and
%   saves all raw per-repeat timings, matched-iterate recursive vs. true
%   residual histories, accuracy metrics, and provenance/checksum metadata to
%   docs/paper/experiments/paper_benchmark_results.json.
%
%   Optional MODE:
%     'all' (default)            - run all three experiments end-to-end
%     'solvers_and_trajectories' - run provenance, the two plotted 49x50x51
%                                  m=4 MIC(0) matched-iterate histories, and
%                                  Experiment 3 (1 warmup + 5 repeats + FP32 check)
%
%   Optional LOBPCGDIR:
%     Folder containing lobpcg.m. Defaults to getenv('BLOPEX_LOBPCG_DIR') if
%     set, otherwise to octaveMATLAB/blopex_lobpcg_m/src of this repository.
%     A blopex_tools/matlab/lobpcg folder of lobpcg/blopex from before
%     2026-12-23, with benchmarks/ inside it, also works.
%
%   Windows PowerShell, from the root of the repository:
%       & 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
%         -sd 'docs\paper\experiments' `
%         -batch 'run_paper_benchmarks'

expDir = fileparts(mfilename('fullpath'));
if nargin < 3 || isempty(lobpcgDir)
    lobpcgDir = getenv('BLOPEX_LOBPCG_DIR');
end
if isempty(lobpcgDir)
    % docs/paper/experiments -> octaveMATLAB/blopex_lobpcg_m/src
    lobpcgDir = fullfile(fileparts(fileparts(fileparts(expDir))), ...
        'octaveMATLAB', 'blopex_lobpcg_m', 'src');
end
assert(exist(fullfile(lobpcgDir, 'lobpcg.m'), 'file') == 2, ...
    ['Could not locate lobpcg.m in %s. Pass lobpcgDir as the 3rd ', ...
     'argument or set environment variable BLOPEX_LOBPCG_DIR.'], lobpcgDir);
if exist(fullfile(lobpcgDir, 'benchmarks'), 'dir') == 7
    % blopex_tools/matlab/lobpcg of lobpcg/blopex before 2026-12-23:
    % benchmarks/ inside it and laplacian/ beside it
    benchDir = fullfile(lobpcgDir, 'benchmarks');
    lapDir = fullfile(fileparts(lobpcgDir), 'laplacian');
    codeFolder = 'blopex_tools/matlab/lobpcg';
else
    % octaveMATLAB/blopex_lobpcg_m/src of uLOBPCG: benchmarks/ beside src/,
    % with laplacian_nd.m in it
    benchDir = fullfile(fileparts(lobpcgDir), 'benchmarks');
    lapDir = benchDir;
    codeFolder = 'octaveMATLAB/blopex_lobpcg_m';
end
repoRoot = fileparts(fileparts(fileparts(lobpcgDir)));

if nargin < 1 || isempty(outputJsonPath)
    outputJsonPath = fullfile(expDir, 'paper_benchmark_results.json');
end
if nargin < 2 || isempty(mode)
    mode = 'all';
end

addpath(lobpcgDir, '-begin');
addpath(benchDir, '-begin');
addpath(lapDir, '-begin');
rehash;

fprintf('=== PROVENANCE & ENVIRONMENT ===\n');
prov = collect_provenance(repoRoot, lobpcgDir, benchDir, codeFolder);
fprintf('MATLAB: %s | maxNumCompThreads=%d\n', prov.matlabVersion, prov.matlabMaxThreads);
fprintf('BLAS:   %s\n', prov.matlabBlas);
fprintf('Python: %s | NumPy %s | SciPy %s\n', prov.pythonVersion, prov.numpyVersion, prov.scipyVersion);
fprintf('Git HEAD: %s (dirty=%d)\n', prov.gitHead, prov.gitDirty);

if strcmpi(mode, 'solvers_and_trajectories')
    fprintf('\n=== MATCHED-ITERATE TRAJECTORIES (49x50x51, m=4, MIC(0)) ===\n');
    exp1 = run_attainable_accuracy_with_trace(lobpcgDir, true);
    exp2 = struct();
else
    % ---------------------------------------------------------------------
    % Experiment 1: Attainable accuracy (Table 4.1) + matched-iterate residuals
    % ---------------------------------------------------------------------
    fprintf('\n=== EXPERIMENT 1: ATTAINABLE ACCURACY & MATCHED-ITERATE RESIDUALS ===\n');
    exp1 = run_attainable_accuracy_with_trace(lobpcgDir, false);

    % ---------------------------------------------------------------------
    % Experiment 2: 3-D Dirichlet Laplacian (Table 4.2, 3 in-session repeats)
    % ---------------------------------------------------------------------
    fprintf('\n=== EXPERIMENT 2: 3-D LAPLACIAN (3 IN-SESSION REPEATS) ===\n');
    exp2 = run_3d_repeated(3);
end

% -------------------------------------------------------------------------
% Experiment 3: Head-to-head solver suite (Table 4.3, 1 warmup + 5 repeats)
% -------------------------------------------------------------------------
fprintf('\n=== EXPERIMENT 3: HEAD-TO-HEAD SOLVERS (1 WARMUP + 5 REPEATS) ===\n');
exp3 = run_solvers_repeated(5, benchDir);

summary = struct( ...
    'schemaVersion', 1, ...
    'generatedAt', char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), ...
    'provenance', prov, ...
    'attainableAccuracy', exp1, ...
    'laplacian3d', exp2, ...
    'solvers', exp3);

jsonText = jsonencode(summary, 'PrettyPrint', true);
fid = fopen(outputJsonPath, 'w');
assert(fid ~= -1, 'Could not open %s for writing.', outputJsonPath);
cleaner = onCleanup(@() fclose(fid));
fwrite(fid, jsonText, 'char');
clear cleaner;
fprintf('\nSaved reproducible paper benchmark results to:\n  %s\n', outputJsonPath);
end

% =========================================================================
function prov = collect_provenance(repoRoot, lobpcgDir, benchDir, codeFolder)
[~, gitHead] = system(sprintf('git -C "%s" rev-parse HEAD', repoRoot));
[~, gitShort] = system(sprintf('git -C "%s" rev-parse --short HEAD', repoRoot));
[~, gitStat] = system(sprintf('git -C "%s" status --short %s', repoRoot, codeFolder));

pyCmd = ['python -c "import sys, json, numpy as np, scipy; ' ...
    'from scipy.linalg import cholesky_banded, cho_solve_banded, get_lapack_funcs; ' ...
    'f32 = cholesky_banded(np.vstack([np.ones(5), 4*np.ones(5)]).astype(np.float32)); ' ...
    'x64 = np.ones((5,2), dtype=np.float64); ' ...
    'd = {''python'': sys.version.split()[0], ''numpy'': np.__version__, ''scipy'': scipy.__version__, ' ...
    '''numpy_blas'': np.__config__.CONFIG[''Build Dependencies''][''blas''][''openblas configuration''], ' ...
    '''scipy_blas'': scipy.__config__.CONFIG[''Build Dependencies''][''blas''][''openblas configuration''], ' ...
    '''pbtrs_f32_f64'': get_lapack_funcs((''pbtrs'',), (f32, x64))[0].typecode, ' ...
    '''pbtrs_f32_f32'': get_lapack_funcs((''pbtrs'',), (f32, x64.astype(np.float32)))[0].typecode}; ' ...
    'print(json.dumps(d))"'];
[pyStatus, pyOut] = system(pyCmd);
assert(pyStatus == 0, 'Python metadata probe failed: %s', pyOut);
pyLines = strsplit(strtrim(pyOut), sprintf('\n'));
pyInfo = jsondecode(pyLines{end});

filesToHash = {
    'lobpcg.m', fullfile(lobpcgDir, 'lobpcg.m');
    'benchmark_lobpcg_attainable_accuracy.m', fullfile(benchDir, 'benchmark_lobpcg_attainable_accuracy.m');
    'benchmark_lobpcg_3d.m', fullfile(benchDir, 'benchmark_lobpcg_3d.m');
    'benchmark_lobpcg_solvers.m', fullfile(benchDir, 'benchmark_lobpcg_solvers.m');
    'scipy_lobpcg_runner.py', fullfile(benchDir, 'scipy_lobpcg_runner.py')
};
hashes = struct();
for k = 1:size(filesToHash, 1)
    fieldName = regexprep(filesToHash{k, 1}, '[^a-zA-Z0-9_]', '_');
    hashes.(fieldName) = sha256_file(filesToHash{k, 2});
end

prov = struct( ...
    'matlabVersion', version, ...
    'matlabBlas', version('-blas'), ...
    'matlabLapack', version('-lapack'), ...
    'matlabMaxThreads', maxNumCompThreads, ...
    'pythonVersion', pyInfo.python, ...
    'numpyVersion', pyInfo.numpy, ...
    'scipyVersion', pyInfo.scipy, ...
    'numpyOpenBlas', pyInfo.numpy_blas, ...
    'scipyOpenBlas', pyInfo.scipy_blas, ...
    'scipyRunnerOpenBlasThreads', 1, ...
    'scipyPbtrsTypecodeF32FactorF64Rhs', pyInfo.pbtrs_f32_f64, ...
    'scipyPbtrsTypecodeF32FactorF32Rhs', pyInfo.pbtrs_f32_f32, ...
    'gitHead', strtrim(gitHead), ...
    'gitShort', strtrim(gitShort), ...
    'gitDirty', ~isempty(strtrim(gitStat)), ...
    'fileSha256', hashes);
end

function hex = sha256_file(filePath)
cmd = sprintf('python -c "import hashlib; print(hashlib.sha256(open(r''%s'',''rb'').read()).hexdigest())"', filePath);
[st, out] = system(cmd);
assert(st == 0, 'SHA-256 hash failed for %s: %s', filePath, out);
hex = strtrim(out);
end

% =========================================================================
function exp1 = run_attainable_accuracy_with_trace(lobpcgDir, onlyPlotted)
if nargin < 2
    onlyPlotted = false;
end
% Build a read-only instrumented copy of lobpcg.m in a temp folder to record
% exact double-precision true residuals at EVERY iteration without altering
% any computation of lobpcg.m (verified bit-for-bit on a sanity check).
tmpDir = tempname;
mkdir(tmpDir);
cleanupDir = onCleanup(@() rmdir(tmpDir, 's'));

srcText = fileread(fullfile(lobpcgDir, 'lobpcg.m'));
% Rename function header to lobpcg_traced
tracedText = regexprep(srcText, ...
    'function\s+\[blockVectorX,lambda,varargout\]\s*=\s*\.\.\.\s*\r?\n\s*lobpcg\(', ...
    'function [blockVectorX,lambda,varargout] = lobpcg_traced(', 'once');
assert(~strcmp(tracedText, srcText), 'Failed to patch lobpcg function name.');

% Insert read-only trace hook immediately after residualNorms is computed
targetLine = 'residualNorms = mygather(full(sqrt(sum(conj(blockVectorR).*blockVectorR)'')));';
hookCode = [targetLine, sprintf('\n'), ...
    '    global LOBPCG_TRACE_A LOBPCG_TRACE_REC LOBPCG_TRACE_TRUE;', sprintf('\n'), ...
    '    if ~isempty(LOBPCG_TRACE_A)', sprintf('\n'), ...
    '        LOBPCG_TRACE_REC(iterationNumber) = max(double(residualNorms));', sprintf('\n'), ...
    '        _tx = double(mygather(blockVectorX)); _tl = double(mygather(lambda(:)));', sprintf('\n'), ...
    '        _tr = LOBPCG_TRACE_A * _tx - bsxfun(@times, _tx, _tl'');', sprintf('\n'), ...
    '        LOBPCG_TRACE_TRUE(iterationNumber) = max(sqrt(sum(abs(_tr).^2, 1)));', sprintf('\n'), ...
    '        clear _tx _tl _tr;', sprintf('\n'), ...
    '    end'];
% Note: MATLAB identifiers cannot start with underscore; use tmpTraceX etc.
hookCode = strrep(hookCode, '_tx', 'tmpTraceX');
hookCode = strrep(hookCode, '_tl', 'tmpTraceL');
hookCode = strrep(hookCode, '_tr', 'tmpTraceR');
idx = strfind(tracedText, targetLine);
assert(numel(idx) == 1, 'Expected exactly one residualNorms assignment in lobpcg.m, found %d.', numel(idx));
tracedText = [tracedText(1:idx - 1), hookCode, tracedText(idx + numel(targetLine):end)];

fid = fopen(fullfile(tmpDir, 'lobpcg_traced.m'), 'w');
fwrite(fid, tracedText, 'char');
fclose(fid);
addpath(tmpDir, '-begin');
cleanupPath = onCleanup(@() rmpath(tmpDir));
rehash;

% Verify bit-for-bit identity against uninstrumented lobpcg.m
global LOBPCG_TRACE_A LOBPCG_TRACE_REC LOBPCG_TRACE_TRUE; %#ok<GVMIS>
[Achk, ~, ~] = laplacian_nd([8, 9, 10], {'DD', 'DD', 'DD'}, 4);
Xchk = make_initial_vectors_paper(size(Achk, 1), 4, 1732);
[Vref, Lref] = lobpcg(Xchk, Achk, 0, 20, 0);
LOBPCG_TRACE_A = Achk; LOBPCG_TRACE_REC = []; LOBPCG_TRACE_TRUE = [];
[Vtr, Ltr] = lobpcg_traced(Xchk, Achk, 0, 20, 0);
assert(isequal(Vref, Vtr) && isequal(Lref, Ltr), 'Instrumented trace perturbed lobpcg!');
fprintf('Verified bit-for-bit identity of lobpcg_traced vs lobpcg.m.\n');

gridShapes = [49, 50, 51; 50, 50, 50];
blockSizes = [4, 19];
precisionNames = {'double', 'single'};
solverModes = {'unpreconditioned', 'modified incomplete-Cholesky'};
referenceClusterMargin = 16;

cases = repmat(struct( ...
    'precision', '', 'gridShape', [], 'blockSize', 0, 'referenceSubspaceCount', 0, ...
    'seed', 0, 'preconditioner', '', 'maxIterations', 0, 'iterationCount', 0, ...
    'failureFlag', 0, 'lastWarningId', '', ...
    'maxRelativeEigenvalueError', NaN, 'eigenvectorSubspaceError', NaN, ...
    'orthogonalityError', NaN, ...
    'minRecResidual', NaN, 'bestRecIter', 0, 'trueResAtBestRecIter', NaN, ...
    'finalLoopRecRes', NaN, 'trueResAtFinalLoopIter', NaN, ...
    'truePostprocRes', NaN), 1, 16);

plottedTrajectories = struct();
caseIdx = 0;

for g = 1:size(gridShapes, 1)
    gridShape = gridShapes(g, :);
    n = prod(gridShape);
    refCount = min(n, max(blockSizes) + referenceClusterMargin);
    ws = warning('off', 'all');
    [Adouble, expVals, expVecs] = laplacian_nd(gridShape, {'DD', 'DD', 'DD'}, refCount);
    warning(ws);

    for b = 1:numel(blockSizes)
        m = blockSizes(b);
        exactVals = expVals(1:m);
        cutoffTol = 100 * eps('double') * max(1, abs(exactVals(end)));
        refSubCount = find(expVals <= exactVals(end) + cutoffTol, 1, 'last');
        [Qref, ~] = qr(expVecs(:, 1:refSubCount), 0);
        seed = 1729 + g * numel(blockSizes) + b;
        X0double = make_initial_vectors_paper(n, m, seed);

        for p = 1:numel(precisionNames)
            precName = precisionNames{p};
            if strcmp(precName, 'single')
                Aop = single(Adouble);
                X0 = single(X0double);
            else
                Aop = Adouble;
                X0 = X0double;
            end
            Lmic = ichol(Aop, struct('michol', 'on'));
            Tfun = @(v) Lmic' \ (Lmic \ v);

            for sm = 1:numel(solverModes)
                if onlyPlotted && ~(g == 1 && b == 1 && sm == 2)
                    continue
                end
                if sm == 2
                    Tcur = Tfun;
                    maxIt = 400;
                else
                    Tcur = [];
                    maxIt = 1000;
                end

                ws = warning('off', 'all');
                lastwarn('', '');
                LOBPCG_TRACE_A = Adouble;
                LOBPCG_TRACE_REC = [];
                LOBPCG_TRACE_TRUE = [];
                if isempty(Tcur)
                    [V, vals, flag, lamHist, resHist] = lobpcg_traced(X0, Aop, 0, maxIt, 0);
                else
                    [V, vals, flag, lamHist, resHist] = lobpcg_traced(X0, Aop, [], Tcur, 0, maxIt, 0);
                end
                [~, warnId] = lastwarn;
                warning(ws);

                recTrace = LOBPCG_TRACE_REC;
                trueTrace = LOBPCG_TRACE_TRUE;
                assert(numel(recTrace) == size(resHist, 2) - 1, ...
                    'Trace length mismatch: %d vs %d', numel(recTrace), size(resHist, 2) - 1);

                V = double(V);
                vals = real(double(vals(:)));
                [vals, ord] = sort(vals);
                V = V(:, ord);
                relErr = max(abs(vals - exactVals) ./ max(abs(exactVals), eps('double')));
                subErr = norm(V - Qref * (Qref' * V), 'fro') / sqrt(m);
                orthErr = norm(V' * V - eye(m), 'fro');
                Rpost = Adouble * V - bsxfun(@times, V, vals');
                truePostRes = max(sqrt(sum(abs(Rpost).^2, 1)));

                % Matched-iterate minimum over loop iterations (0-based: index j => iter j-1)
                [minRec, minIdx] = min(recTrace);
                bestIter = minIdx - 1;
                trueAtBest = trueTrace(minIdx);
                finalRec = recTrace(end);
                trueAtFinalLoop = trueTrace(end);

                caseIdx = caseIdx + 1;
                cases(caseIdx) = struct( ...
                    'precision', precName, 'gridShape', gridShape, ...
                    'blockSize', m, 'referenceSubspaceCount', refSubCount, ...
                    'seed', seed, 'preconditioner', solverModes{sm}, ...
                    'maxIterations', maxIt, 'iterationCount', size(lamHist, 2) - 2, ...
                    'failureFlag', flag, 'lastWarningId', warnId, ...
                    'maxRelativeEigenvalueError', relErr, ...
                    'eigenvectorSubspaceError', subErr, ...
                    'orthogonalityError', orthErr, ...
                    'minRecResidual', minRec, 'bestRecIter', bestIter, ...
                    'trueResAtBestRecIter', trueAtBest, ...
                    'finalLoopRecRes', finalRec, ...
                    'trueResAtFinalLoopIter', trueAtFinalLoop, ...
                    'truePostprocRes', truePostRes);

                fprintf(['  %6s %s m=%2d (d_ref=%2d) %-5s: relLam=%.2e sub=%.2e ', ...
                    'minRec=%.2e@%d true@best=%.2e endRec=%.2e true@end=%.2e post=%.2e orth=%.2e [%s]\n'], ...
                    precName, mat2str(gridShape), m, refSubCount, solverModes{sm}(1:5), ...
                    relErr, subErr, minRec, bestIter, trueAtBest, ...
                    finalRec, trueAtFinalLoop, truePostRes, orthErr, warnId);

                % Save full trajectory for 49x50x51, m=4, MIC(0) in double & single
                if g == 1 && m == 4 && sm == 2
                    key = sprintf('grid49x50x51_m4_mic_%s', precName);
                    plottedTrajectories.(key) = struct( ...
                        'iterations', 0:(numel(recTrace) - 1), ...
                        'recMaxResidual', recTrace, ...
                        'trueMaxResidual', trueTrace, ...
                        'truePostprocResidual', truePostRes, ...
                        'bestRecIter', bestIter);
                end
            end
            clear Lmic Tfun
        end
    end
end

LOBPCG_TRACE_A = []; LOBPCG_TRACE_REC = []; LOBPCG_TRACE_TRUE = [];
clear cleanupPath cleanupDir;

exp1 = struct('cases', cases(1:caseIdx), 'trajectories', plottedTrajectories);
end

% =========================================================================
function exp2 = run_3d_repeated(nRepeats)
tmpRef = [tempname, '_3d_ref.json'];
tmpDiff = [tempname, '_3d_diff.json'];
c = onCleanup(@() delete_if_exists({tmpRef, tmpDiff}));

rawRuns = cell(1, nRepeats);
for r = 1:nRepeats
    fprintf('\n--- 3-D Laplacian repeat %d / %d ---\n', r, nRepeats);
    rawRuns{r} = benchmark_lobpcg_3d([], [], 1e-8, 400, 2000, tmpRef, tmpDiff);
end

nCases = numel(rawRuns{1});
cases = repmat(struct( ...
    'gridShape', [], 'blockSize', 0, 'referenceSubspaceCount', 0, 'seed', 0, ...
    'preconditionerSetupSeconds', [], ...
    'unprecIters', 0, 'unprecFlag', 0, 'unprecSecondsRaw', [], ...
    'unprecMedianSeconds', NaN, 'unprecMinSeconds', NaN, 'unprecMaxSeconds', NaN, ...
    'unprecMaxLambdaErr', NaN, 'unprecSubspaceErr', NaN, 'unprecTrueRes', NaN, 'unprecOrthoErr', NaN, ...
    'micIters', 0, 'micFlag', 0, 'micSecondsRaw', [], ...
    'micMedianSeconds', NaN, 'micMinSeconds', NaN, 'micMaxSeconds', NaN, ...
    'micMaxLambdaErr', NaN, 'micSubspaceErr', NaN, 'micTrueRes', NaN, 'micOrthoErr', NaN, ...
    'speedupValid', false, 'rawSpeedupRatios', [], ...
    'medianSpeedup', NaN, 'minSpeedup', NaN, 'maxSpeedup', NaN), 1, nCases);

fprintf('\n--- 3-D LAPLACIAN SUMMARY (%d repeats) ---\n', nRepeats);
for i = 1:nCases
    b1 = rawRuns{1}(i);
    uTimes = zeros(1, nRepeats);
    pTimes = zeros(1, nRepeats);
    sTimes = zeros(1, nRepeats);
    ratios = zeros(1, nRepeats);
    for r = 1:nRepeats
        br = rawRuns{r}(i);
        uTimes(r) = br.unpreconditioned.solverSeconds;
        pTimes(r) = br.modifiedIncompleteCholesky.solverSeconds;
        sTimes(r) = br.preconditionerSeconds;
        ratios(r) = uTimes(r) / pTimes(r);
    end
    cases(i) = struct( ...
        'gridShape', b1.gridShape, 'blockSize', b1.blockSize, ...
        'referenceSubspaceCount', b1.referenceSubspaceCount, 'seed', b1.seed, ...
        'preconditionerSetupSeconds', sTimes, ...
        'unprecIters', b1.unpreconditioned.iterationCount, ...
        'unprecFlag', b1.unpreconditioned.failureFlag, ...
        'unprecSecondsRaw', uTimes, ...
        'unprecMedianSeconds', median(uTimes), 'unprecMinSeconds', min(uTimes), 'unprecMaxSeconds', max(uTimes), ...
        'unprecMaxLambdaErr', b1.unpreconditioned.maxEigenvalueError, ...
        'unprecSubspaceErr', b1.unpreconditioned.eigenvectorSubspaceError, ...
        'unprecTrueRes', b1.unpreconditioned.maxResidualNorm, ...
        'unprecOrthoErr', b1.unpreconditioned.orthogonalityError, ...
        'micIters', b1.modifiedIncompleteCholesky.iterationCount, ...
        'micFlag', b1.modifiedIncompleteCholesky.failureFlag, ...
        'micSecondsRaw', pTimes, ...
        'micMedianSeconds', median(pTimes), 'micMinSeconds', min(pTimes), 'micMaxSeconds', max(pTimes), ...
        'micMaxLambdaErr', b1.modifiedIncompleteCholesky.maxEigenvalueError, ...
        'micSubspaceErr', b1.modifiedIncompleteCholesky.eigenvectorSubspaceError, ...
        'micTrueRes', b1.modifiedIncompleteCholesky.maxResidualNorm, ...
        'micOrthoErr', b1.modifiedIncompleteCholesky.orthogonalityError, ...
        'speedupValid', b1.speedupValid, ...
        'rawSpeedupRatios', ratios, ...
        'medianSpeedup', median(ratios), 'minSpeedup', min(ratios), 'maxSpeedup', max(ratios));
    fprintf('  %s m=%2d (d_ref=%2d): Unprec %d it (flag %d) %.2f [%.2f, %.2f]s | MIC %d it (flag %d) %.2f [%.2f, %.2f]s | ratio %.2fx [%.2f, %.2f] valid=%d\n', ...
        mat2str(b1.gridShape), b1.blockSize, b1.referenceSubspaceCount, ...
        b1.unpreconditioned.iterationCount, b1.unpreconditioned.failureFlag, ...
        median(uTimes), min(uTimes), max(uTimes), ...
        b1.modifiedIncompleteCholesky.iterationCount, b1.modifiedIncompleteCholesky.failureFlag, ...
        median(pTimes), min(pTimes), max(pTimes), ...
        median(ratios), min(ratios), max(ratios), b1.speedupValid);
end
clear c;
exp2 = struct('nRepeats', nRepeats, 'cases', cases);
end

% =========================================================================
function exp3 = run_solvers_repeated(nRepeats, benchDir)
tmpRef = [tempname, '_solv_ref.json'];
tmpDiff = [tempname, '_solv_diff.json'];
c = onCleanup(@() delete_if_exists({tmpRef, tmpDiff}));

% Exact condition number of Sakurai n = 50 (standard SPD 5-diagonal matrix)
e50 = ones(50, 1);
d50 = [5; 6 * ones(48, 1); 5];
S50 = full(spdiags([e50, -4 * e50, d50, -4 * e50, e50], -2:2, 50, 50));
sakurai50Cond = cond(S50);
fprintf('Exact cond_2(Sakurai n=50) = %.6e\n', sakurai50Cond);

fprintf('\n--- Solvers warmup pass ---\n');
benchmark_lobpcg_solvers([], [], [], tmpRef, tmpDiff);

rawRuns = cell(1, nRepeats);
for r = 1:nRepeats
    fprintf('\n--- Solvers timed repeat %d / %d ---\n', r, nRepeats);
    rawRuns{r} = benchmark_lobpcg_solvers([], [], [], tmpRef, tmpDiff);
end

nCases = numel(rawRuns{1});
cases = repmat(struct( ...
    'problem', '', 'matrixOrder', 0, 'blockSize', 0, 'seed', 0, 'solver', '', ...
    'iterationCount', NaN, 'failureFlag', 0, 'accuracyPassed', false, ...
    'maxRelativeEigenvalueError', NaN, ...
    'totalMsRaw', [], 'totalMsMedian', NaN, 'totalMsMin', NaN, 'totalMsMax', NaN, ...
    'solveMsRaw', [], 'solveMsMedian', NaN, 'solveMsMin', NaN, 'solveMsMax', NaN), 1, nCases);

fprintf('\n--- SOLVERS SUMMARY (1 warmup + %d repeats, ms) ---\n', nRepeats);
for i = 1:nCases
    c1 = rawRuns{1}(i);
    totMs = zeros(1, nRepeats);
    slvMs = zeros(1, nRepeats);
    for r = 1:nRepeats
        cr = rawRuns{r}(i);
        totMs(r) = 1e3 * cr.totalSeconds;
        slvMs(r) = 1e3 * cr.solverSeconds;
    end
    cases(i) = struct( ...
        'problem', c1.problem, 'matrixOrder', c1.matrixOrder, ...
        'blockSize', c1.blockSize, 'seed', c1.seed, 'solver', c1.solver, ...
        'iterationCount', c1.iterationCount, 'failureFlag', c1.failureFlag, ...
        'accuracyPassed', c1.accuracyPassed, ...
        'maxRelativeEigenvalueError', c1.maxRelativeEigenvalueError, ...
        'totalMsRaw', totMs, 'totalMsMedian', median(totMs), ...
        'totalMsMin', min(totMs), 'totalMsMax', max(totMs), ...
        'solveMsRaw', slvMs, 'solveMsMedian', median(slvMs), ...
        'solveMsMin', min(slvMs), 'solveMsMax', max(slvMs));
    fprintf('  %-15s n=%4d %-18s it=%4g flag=%d pass=%d total=%.2f [%.2f, %.2f] ms err=%.3e\n', ...
        c1.problem, c1.matrixOrder, c1.solver, c1.iterationCount, ...
        c1.failureFlag, c1.accuracyPassed, ...
        median(totMs), min(totMs), max(totMs), c1.maxRelativeEigenvalueError);
end

% Companion check: genuine FP32 triangular solves vs FP32-factor/FP64-solve on MikotaPair
fprintf('\n--- Companion check: Genuine FP32 solves vs FP32-factor/FP64-solve on MikotaPair ---\n');
fp32Check = run_mikota_fp32_solve_check([512, 2048], benchDir);

clear c;
exp3 = struct( ...
    'nWarmup', 1, 'nRepeats', nRepeats, ...
    'sakurai50Cond2', sakurai50Cond, ...
    'cases', cases, ...
    'mikotaGenuineFp32Check', fp32Check);
end

function checks = run_mikota_fp32_solve_check(sizes, ~)
m = 10;
tol = 1e-4;
maxIter = 40;
checks = repmat(struct( ...
    'matrixOrder', 0, ...
    'matlabFp32FactorFp64SolveIters', 0, 'matlabFp32FactorFp64SolveRelErr', NaN, ...
    'matlabGenuineFp32SolveIters', 0, 'matlabGenuineFp32SolveRelErr', NaN, ...
    'scipyDpbtrsIters', 0, 'scipyDpbtrsRelErr', NaN, ...
    'scipySpbtrsIters', 0, 'scipySpbtrsRelErr', NaN), 1, numel(sizes));

for k = 1:numel(sizes)
    n = sizes(k);
    if n == 512, seed = 2103; elseif n == 2048, seed = 2105; else, seed = 2100 + k; end
    d0 = (2 * n - 1:-2:1)';
    d1 = -(n - 1:-1:1)';
    mDiag = 1 ./ (1:n)';
    Ksp = spdiags([[d1; 0], d0, [0; d1]], -1:1, n, n);
    Msp = spdiags(mDiag, 0, n, n);
    exactVals = ((1:m)') .^ 2;
    X0 = make_initial_vectors_paper(n, m, seed);

    % Build FP32 tridiagonal Cholesky factor
    l0 = zeros(n, 1, 'single');
    l1 = zeros(n - 1, 1, 'single');
    l0(1) = sqrt(single(d0(1)));
    for j = 1:n - 1
        l1(j) = single(d1(j)) / l0(j);
        l0(j + 1) = sqrt(single(d0(j + 1)) - l1(j) * l1(j));
    end
    Lsp = spdiags([[double(l1); 0], double(l0)], [-1, 0], n, n);
    precFp64Solve = @(x) single(Lsp' \ (Lsp \ double(x)));
    precFp32Solve = @(x) tridiag_chol_solve_single(l0, l1, x);

    [~, v1, ~, lh1] = lobpcg(X0, Ksp, Msp, precFp64Solve, tol, maxIter, 0);
    [~, v2, ~, lh2] = lobpcg(X0, Ksp, Msp, precFp32Solve, tol, maxIter, 0);
    err1 = max(abs(sort(real(v1(:))) - exactVals) ./ exactVals);
    err2 = max(abs(sort(real(v2(:))) - exactVals) ./ exactVals);

    % SciPy check: dpbtrs (promoted) vs genuine spbtrs (float32 rhs)
    matIn = [tempname, '_mik.mat'];
    cMat = onCleanup(@() delete_if_exists({matIn}));
    save(matIn, 'Ksp', 'Msp', 'X0', 'exactVals', '-v7');
    pyStr = sprintf(['python -c "import os; os.environ[''OPENBLAS_NUM_THREADS'']=''1''; ' ...
        'import json, numpy as np; from scipy.io import loadmat; ' ...
        'from scipy.linalg import cholesky_banded, cho_solve_banded; ' ...
        'from scipy.sparse import csc_matrix; from scipy.sparse.linalg import lobpcg; ' ...
        'd = loadmat(r''%s''); A = csc_matrix(d[''Ksp'']); B = csc_matrix(d[''Msp'']); ' ...
        'X = np.asarray(d[''X0''], dtype=np.float64); ex = d[''exactVals''].ravel(); ' ...
        'n = A.shape[0]; ab = np.zeros((2, n)); ab[1, :] = A.diagonal(0); ab[0, 1:] = A.diagonal(1); ' ...
        'f32 = cholesky_banded(ab.astype(np.float32)); ' ...
        'v1, _, lh1 = lobpcg(A, X, B=B, M=lambda x: cho_solve_banded((f32, False), x), tol=1e-4, maxiter=39, largest=False, retLambdaHistory=True); ' ...
        'v2, _, lh2 = lobpcg(A, X, B=B, M=lambda x: cho_solve_banded((f32, False), x.astype(np.float32)).astype(np.float64), tol=1e-4, maxiter=39, largest=False, retLambdaHistory=True); ' ...
        'e1 = float(np.max(np.abs(np.sort(v1) - ex) / ex)); e2 = float(np.max(np.abs(np.sort(v2) - ex) / ex)); ' ...
        'print(json.dumps({''it1'': len(lh1)-2, ''e1'': e1, ''it2'': len(lh2)-2, ''e2'': e2}))"'], matIn);
    [st, out] = system(pyStr);
    assert(st == 0, 'SciPy genuine FP32 check failed: %s', out);
    outLines = strsplit(strtrim(out), sprintf('\n'));
    spRes = jsondecode(outLines{end});
    clear cMat;

    checks(k) = struct( ...
        'matrixOrder', n, ...
        'matlabFp32FactorFp64SolveIters', size(lh1, 2) - 2, ...
        'matlabFp32FactorFp64SolveRelErr', err1, ...
        'matlabGenuineFp32SolveIters', size(lh2, 2) - 2, ...
        'matlabGenuineFp32SolveRelErr', err2, ...
        'scipyDpbtrsIters', spRes.it1, 'scipyDpbtrsRelErr', spRes.e1, ...
        'scipySpbtrsIters', spRes.it2, 'scipySpbtrsRelErr', spRes.e2);
    fprintf('  n=%4d: MATLAB(f32-fac/f64-sol)=%d it (%.2e) vs genuine-f32=%d it (%.2e) | SciPy(dpbtrs)=%d it (%.2e) vs spbtrs=%d it (%.2e)\n', ...
        n, size(lh1, 2) - 2, err1, size(lh2, 2) - 2, err2, ...
        spRes.it1, spRes.e1, spRes.it2, spRes.e2);
end
end

function y = tridiag_chol_solve_single(l0, l1, x)
% Genuine FP32 forward and backward bidiagonal solves in single precision.
y = single(x);
n = numel(l0);
y(1, :) = y(1, :) / l0(1);
for i = 2:n
    y(i, :) = (y(i, :) - l1(i - 1) * y(i - 1, :)) / l0(i);
end
y(n, :) = y(n, :) / l0(n);
for i = n - 1:-1:1
    y(i, :) = (y(i, :) - l1(i) * y(i + 1, :)) / l0(i);
end
end

function vectors = make_initial_vectors_paper(rowCount, columnCount, seed)
modulus = 67108859;
indices = (1:(rowCount * columnCount))';
state1 = mod(indices * 48271 + double(seed) * 69621, modulus);
state1 = mod(state1 .* state1 + indices + 12345, modulus);
state2 = mod(state1 .* state1 + state1 + 67890, modulus);
state3 = mod(state2 .* state2 + state1 + 54321, modulus);
u1 = state1 / modulus - 0.5;
u2 = state2 / modulus - 0.5;
u3 = state3 / modulus - 0.5;
vectors = reshape(2 * (u1 + u2 + u3), rowCount, columnCount);
end

function delete_if_exists(paths)
for k = 1:numel(paths)
    if exist(paths{k}, 'file') == 2
        delete(paths{k});
    end
end
end
