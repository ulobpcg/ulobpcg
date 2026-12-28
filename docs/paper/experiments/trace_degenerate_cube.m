function summary = trace_degenerate_cube(rev419Dir, outputJsonPath, versions)
%TRACE_DEGENERATE_CUBE Residual norms by column in the 50^3 runs of Table 4.2.
%
%   SUMMARY = TRACE_DEGENERATE_CUBE(REV419DIR) repeats the four 50^3 runs of
%   run_paper_benchmarks.m (tau = 1e-8, the same matrix, preconditioner, and
%   initial vectors) and records the residual norm of every column of X in
%   every step, from the recursive A*X and from a fresh A*X, and after the
%   final Rayleigh-Ritz step. It shows why the final residual norms exceed
%   tau. The two norms agree, so it is not drift: the Rayleigh-Ritz method
%   rotates the columns that belong to a multiple eigenvalue, and a locked
%   column can take over the residual of one that is still iterated.
%
%   REV419DIR is the folder blopex_tools/matlab/lobpcg of lobpcg/blopex at
%   commit f1c6afd. The runs are repeated with two other locking rules put
%   into that lobpcg.m, and with lobpcg.m of this repository; VERSIONS, a
%   subset of 1:4, selects some of these four. The summary is saved in
%   degenerate_cube_traces.json, or in OUTPUTJSONPATH. The archived file joins
%   the results of four parallel runs, one per version. The numbers of
%   iterations can depend on the number of threads, 8 in the paper.
%
%   Windows PowerShell, from the root of the repository:
%       & 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
%         -sd 'docs\paper\experiments' `
%         -batch "trace_degenerate_cube('<blopex>\blopex_tools\matlab\lobpcg');"

assert(nargin > 0 && exist(fullfile(rev419Dir, 'lobpcg.m'), 'file') == 2, ...
    'Pass the folder of lobpcg.m Rev. 4.19 (lobpcg/blopex at f1c6afd).');
expDir = fileparts(mfilename('fullpath'));
codeDir = fullfile(fileparts(fileparts(fileparts(expDir))), ...
    'octaveMATLAB', 'blopex_lobpcg_m');
if nargin < 2 || isempty(outputJsonPath)
    outputJsonPath = fullfile(expDir, 'degenerate_cube_traces.json');
end
addpath(fullfile(codeDir, 'benchmarks'), '-begin');   % laplacian_nd.m
warningState = warning('off', 'all');
warningCleanup = onCleanup(@() warning(warningState));

% Name, folder of lobpcg.m, and the locking rule put into it, if any
variants = {
    'Rev. 4.19', rev419Dir, '';
    'Rev. 4.19, locking at 0.1*tau', rev419Dir, ...
        'activeMask = full(residualNorms > 0.1*residualTolerance) & activeMask;';
    'Rev. 4.19, in-order locking', rev419Dir, ...
        'activeMask = cumsum(full(residualNorms > residualTolerance) & activeMask) > 0;';
    'lobpcg.m of this repository', fullfile(codeDir, 'src'), ''};
if nargin < 3 || isempty(versions)
    versions = 1:size(variants, 1);
end

tolerance = 1e-8;
operatorA = laplacian_nd([50, 50, 50], {'DD', 'DD', 'DD'}, 1);
choleskyL = ichol(operatorA, struct('michol', 'on'));
operatorT = @(v) choleskyL' \ (choleskyL \ v);
blockSizes = [4, 19];
multiplicities = {[1, 3], [1, 3, 3, 3, 1, 6, 2]};   % within the block

global CUBE_TRACE; %#ok<GVMIS>
runs = struct([]);
for v = versions(:)'
    sourceFile = fullfile(variants{v, 2}, 'lobpcg.m');
    tracedDir = write_traced_copy(sourceFile, variants{v, 3});
    addpath(tracedDir, '-begin');
    rehash;
    clear lobpcg_traced;
    for b = 1:numel(blockSizes)
        m = blockSizes(b);
        X0 = make_initial_vectors(size(operatorA, 1), m, 1733 + b);
        for preconditioned = [false, true]
            CUBE_TRACE = struct('operatorA', operatorA, 'recursive', [], 'fresh', []);
            if preconditioned
                [X, lambda, failureFlag] = ...
                    lobpcg_traced(X0, operatorA, [], operatorT, tolerance, 400, 0);
            else
                [X, lambda, failureFlag] = ...
                    lobpcg_traced(X0, operatorA, tolerance, 2000, 0);
            end
            returned = column_norms(operatorA*X - X.*lambda(:)');
            run = struct('lobpcg', variants{v, 1}, ...
                'sourceSha256', sha256_file(sourceFile), 'blockSize', m, ...
                'preconditioner', 'none', 'failureFlag', failureFlag, ...
                'iterationCount', size(CUBE_TRACE.fresh, 2) - 1);
            if preconditioned
                run.preconditioner = 'modified incomplete-Cholesky';
            end
            run = summarize_trace(run, CUBE_TRACE, returned, multiplicities{b}, tolerance);
            fprintf(['%-32s m=%2d %-28s flag %d, %3d iterations; rec.-true %.1e; ', ...
                'rises %2d (%d simple); last iterate %d above tau, max %.2e; returned max %.2e\n'], ...
                run.lobpcg, m, run.preconditioner, failureFlag, run.iterationCount, ...
                run.maxRecursiveMinusTrue, run.risesAboveTolerance, ...
                run.risesOfSimpleEigenvalues, sum(run.lastIterateNorms > tolerance), ...
                max(run.lastIterateNorms), max(returned));
            runs = [runs, run]; %#ok<AGROW>
        end
    end
    rmpath(tracedDir);
    rmdir(tracedDir, 's');
end

summary = struct('schemaVersion', 1, ...
    'generatedAt', char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), ...
    'matlabVersion', version, 'matlabBlas', version('-blas'), ...
    'matlabMaxThreads', maxNumCompThreads, 'gridShape', [50, 50, 50], ...
    'tolerance', tolerance, 'seeds', [1734, 1735], 'runs', runs);
fid = fopen(outputJsonPath, 'w');
assert(fid ~= -1, 'Could not open %s for writing.', outputJsonPath);
fileCleanup = onCleanup(@() fclose(fid));
fwrite(fid, [jsonencode(summary, 'PrettyPrint', true), newline], 'char');
end

% =========================================================================
function run = summarize_trace(run, trace, returned, multiplicities, tolerance)
% Columns of trace.recursive and trace.fresh: the initial step, then the steps
fresh = trace.fresh;
run.maxRecursiveMinusTrue = max(abs(trace.recursive(:) - fresh(:)));
last = cumsum(multiplicities);
first = last - multiplicities + 1;
sumOfSquares = @(norms, g) sum(norms(first(g):last(g), :).^2, 1);

% A rise: at most tau in one step, but above it in the next
run.risesAboveTolerance = 0;
run.risesOfSimpleEigenvalues = 0;
run.maxNormAfterMeetingTolerance = 0; % of a column that was at most tau before
run.maxGrowthOfEigenspaceNorm = 0;    % in a step with a rise in the eigenspace
for g = 1:numel(multiplicities)
    norms = fresh(first(g):last(g), :);
    rises = norms(:, 1:end - 1) <= tolerance & norms(:, 2:end) > tolerance;
    run.risesAboveTolerance = run.risesAboveTolerance + sum(rises(:));
    if multiplicities(g) == 1
        run.risesOfSimpleEigenvalues = run.risesOfSimpleEigenvalues + sum(rises(:));
    end
    hasMet = cumsum(norms <= tolerance, 2) > 0;
    run.maxNormAfterMeetingTolerance = ...
        max([run.maxNormAfterMeetingTolerance; norms(hasMet & norms > tolerance)]);
    total = sqrt(sumOfSquares(fresh, g));
    growth = total(2:end)./total(1:end - 1);
    run.maxGrowthOfEigenspaceNorm = ...
        max([run.maxGrowthOfEigenspaceNorm, growth(any(rises, 1))]);
end

% The last iterate of the loop against the returned one, after the final
% Rayleigh-Ritz step, by column and by eigenvalue
run.lastIterateNorms = fresh(:, end)';
run.returnedNorms = returned;
run.eigenvalueMultiplicities = multiplicities;
run.lastIterateEigenspaceNorms = ...
    arrayfun(@(g) sqrt(sumOfSquares(fresh(:, end), g)), 1:numel(multiplicities));
run.returnedEigenspaceNorms = ...
    arrayfun(@(g) sqrt(sumOfSquares(returned(:), g)), 1:numel(multiplicities));
end

function tracedDir = write_traced_copy(sourceFile, lockingRule)
% A copy of lobpcg.m, named lobpcg_traced, that records the residual norms
text = fileread(sourceFile);
if ~isempty(lockingRule)
    text = replace_once(text, ...
        'activeMask = full(residualNorms > residualTolerance) & activeMask;', lockingRule);
end
normsLine = 'residualNorms = mygather(full(sqrt(sum(conj(blockVectorR).*blockVectorR)'')));';
text = replace_once(text, normsLine, [normsLine, newline, ...
    'global CUBE_TRACE;', newline, ...
    'CUBE_TRACE.recursive(:, iterationNumber) = residualNorms;', newline, ...
    'CUBE_TRACE.fresh(:, iterationNumber) = sqrt(sum((', ...
    'CUBE_TRACE.operatorA*blockVectorX - blockVectorX.*lambda(:)'').^2, 1))'';', newline]);
tracedText = regexprep(text, ...
    'function\s+\[blockVectorX,lambda,varargout\]\s*=\s*\.\.\.\s*\r?\n\s*lobpcg\(', ...
    'function [blockVectorX,lambda,varargout] = lobpcg_traced(', 'once');
assert(~strcmp(tracedText, text), 'Function line of lobpcg.m not found.');
tracedDir = tempname;
mkdir(tracedDir);
fid = fopen(fullfile(tracedDir, 'lobpcg_traced.m'), 'w');
fwrite(fid, tracedText, 'char');
fclose(fid);
end

function text = replace_once(text, old, new)
at = strfind(text, old);
assert(numel(at) == 1, 'Expected "%s" once in lobpcg.m, found %d.', old, numel(at));
text = [text(1:at - 1), new, text(at + numel(old):end)];
end

function norms = column_norms(block)
norms = sqrt(sum(block.^2, 1));
end

function hex = sha256_file(filePath)
[status, output] = system(sprintf(['python -c "import hashlib; ', ...
    'print(hashlib.sha256(open(r''%s'',''rb'').read()).hexdigest())"'], filePath));
assert(status == 0, 'SHA-256 hash failed for %s: %s', filePath, output);
hex = strtrim(output);
end

function vectors = make_initial_vectors(rowCount, columnCount, seed)
% As in run_paper_benchmarks.m and benchmark_lobpcg_3d.m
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
