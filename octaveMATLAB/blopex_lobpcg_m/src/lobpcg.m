function [blockVectorX,lambda,varargout] = ...
    lobpcg(blockVectorX,operatorA,varargin)
%LOBPCG solves Hermitian partial eigenproblems using preconditioning
%
% [blockVectorX,lambda]=lobpcg(blockVectorX,operatorA)
%
% outputs the array of algebraic smallest eigenvalues lambda and
% corresponding matrix of ortho-normalized eigenvectors blockVectorX of the
% Hermitian (full or sparse) operator operatorA using input matrix
% blockVectorX as an initial guess, without preconditioning, somewhat
% similar to
%
% opts.issym=1;opts.isreal=1;K=size(blockVectorX,2);
% [blockVectorX,lambda]=eigs(operatorA,K,'SR',opts);
%
% for real symmetric operator operatorA, or
%
% K=size(blockVectorX,2);[blockVectorX,lambda]=eigs(operatorA,K,'SR');
% for Hermitian operator operatorA.
%
% [blockVectorX,lambda,failureFlag]=lobpcg(blockVectorX,operatorA)
% also returns a convergence flag: failureFlag is 1 if any residual norm
% of the returned eigenpairs exceeds residualTolerance, when SciPy's
% lobpcg warns that the tolerance is not reached, or if the final
% Rayleigh-Ritz step is skipped, and 0 otherwise.
%
% [blockVectorX,lambda,failureFlag,lambdaHistory,residualNormsHistory]=...
% lobpcg(blockVectorX,'operatorA','operatorB','operatorT',blockVectorY,...
% residualTolerance,maxIterations,verbosityLevel);
%
% computes smallest eigenvalues lambda and corresponding eigenvectors
% blockVectorX of the generalized eigenproblem Ax=lambda Bx, where
% Hermitian operators operatorA and operatorB are given as functions, as
% well as a preconditioner, operatorT. The operators operatorB and
% operatorT must be in addition POSITIVE DEFINITE. To compute the largest
% eigenpairs of operatorA, simply apply the code to operatorA multiplied by
% -1. The code does not involve ANY matrix factorizations of operatorA and
% operatorB, thus, e.g., it preserves the sparsity and the structure of
% operatorA and operatorB.
%
% residualTolerance and maxIterations control tolerance and max number of
% steps, and verbosityLevel = 0, 1, or 2 controls the amount of printed
% info. lambdaHistory and residualNormsHistory have one column per
% Rayleigh-Ritz step (the initial one, one per iteration, and the final
% postprocessing), holding the Ritz values and the 2-norms of the
% residuals of the Ritz vectors, so lambdaHistory(:,end) = lambda and
% residualNormsHistory(:,end) are the residual norms of the returned
% blockVectorX; there are at most maxIterations+2 columns. SciPy's lobpcg
% returns histories of the same form, but ending with its best iterate
% rather than the last one.
%
% Required input:
%  * blockVectorX (class numeric) - initial approximation to eigenvectors,
%    full or sparse matrix n-by-blockSize. blockVectorX must be full rank.
%  * operatorA (class numeric, char, or function_handle) - the main operator
%    of the eigenproblem, can be a matrix, a function name, or handle
%
% Optional function input:
%   * operatorB (class numeric, char, or function_handle) - the second
%     operator, if solving a generalized eigenproblem, can be a matrix,
%      a function name, or handle; by default if empty, operatorB=I.
%   * operatorT  (class char or function_handle) - the preconditioner,
%     by default operatorT(blockVectorX)=blockVectorX.
%
% Optional constraints input:
%   blockVectorY (class numeric) - a full or sparse n-by-sizeY matrix of
%   constraints, where sizeY < n. blockVectorY must be full rank.
%   The iterations will be performed in the (operatorB-)
%   orthogonal complement of the column-space of blockVectorY.
%   The residuals are projected orthogonally onto the orthogonal
%   complement of the column-space of operatorB*blockVectorY, so that they
%   vanish at the constrained eigenpairs; residualTolerance and
%   residualNormsHistory refer to these projected residuals.
%
% Optional scalar input parameters:
%   * residualTolerance (class numeric) - tolerance, by default,
%     residualTolerance = n*sqrt(eps(class(blockVectorX))).
%   * maxIterations - max number of iterations, by default,
%     maxIterations = min(n,20).
%   * verbosityLevel - either 0 (no info), 1, or 2 (with pictures, and a
%     report of every n-by-blockSize or small block made or released, with
%     the numbers and memory of those still referenced, gh-27362);
%     by default, verbosityLevel = 0. When verbosityLevel > 0, lobpcg also
%     warns (BLOPEX:lobpcg:NonHermitianGram) if a freshly computed Gram
%     matrix (or dense operator in the small-problem fallback) is not
%     Hermitian within 10*eps relative in the 1-norm, as in SciPy.
%
% Required output: blockVectorX and lambda (both class numeric) are
% computed blockSize eigenpairs, where blockSize=size(blockVectorX,2)
% for the initial guess blockVectorX if it is full rank.
% When n - sizeY < 5*blockSize, lobpcg warns
% (BLOPEX:lobpcg:SmallProblemDenseFallback) and solves the (optionally
% constrained) problem directly with a dense eigensolver instead of LOBPCG
% iterations (for n = 1, numeric 1-by-1 optional arguments are parsed as
% scalar parameters, so pass a generalized operatorB as a function handle).
%
% Optional output: failureFlag (0 or 1), lambdaHistory (class numeric)
% and residualNormsHistory (class numeric) are described above.
%
% Functions operatorA(blockVectorX), operatorB(blockVectorX) and
% operatorT(blockVectorX) must support blockVectorX being a matrix, not
% just a column vector.
%
% Every iteration involves one application of operatorA and operatorB, and
% one of operatorT.
%
% Main memory requirements: 6 (9 if isempty(operatorB)=0) matrices of the
% same size as blockVectorX, 2 (3 if isempty(operatorB)=0) matrices of the
% same size as blockVectorY (if present), one more if operatorT is also
% given, and two square matrices of the size 3*blockSize.
%
% In all examples below, we use the Laplacian operator in a 20x20 square
% with the mesh size 1 which can be generated in MATLAB by running
% A = delsq(numgrid('S',21)); n=size(A,1);
% or in MATLAB and Octave by
% [~,~,A] = laplacian([19,19]); n=size(A,1);
% see http://www.mathworks.com/matlabcentral/fileexchange/27279
%
% The following Example:
%
% [blockVectorX,lambda,failureFlag]=lobpcg(randn(n,8),A,1e-5,50,2);
%
% attempts to compute 8 first eigenpairs without preconditioning,
% but not all eigenpairs converge after 50 steps, so failureFlag=1.
%
% The next Example:
%
% blockVectorY=[];lambda_all=[];
% for j=1:4
%   [blockVectorX,lambda]=...
%                    lobpcg(randn(n,2),A,blockVectorY,1e-5,200,2);
%   blockVectorY=[blockVectorY,blockVectorX];
%   lambda_all=[lambda_all' lambda']'; pause;
% end
%
% attempts to compute the same 8 eigenpairs by calling the code 4 times
% with blockSize=2 using orthogonalization to the previously found
% eigenvectors.
%
% The following Example:
%
% L=ichol(A,struct('michol','on')); precfun = @(x)L'\(L\x);
% [blockVectorX,lambda,failureFlag]=lobpcg(randn(n,8),A,[],@(x)precfun(x),1e-5,60,2);
%
% computes the same eigenpairs in less than 25 steps, so that failureFlag=0
% using the preconditioner function "precfun", defined inline. If "precfun"
% is defined as a MATLAB function in a file, the function handle
% @(x)precfun(x) can be equivalently replaced by the function name 'precfun'
% Running
%
% [blockVectorX,lambda,failureFlag]=...
%          lobpcg(randn(n,8),A,speye(n),@(x)precfun(x),1e-5,50,2);
%
% produces similar answers, but is somewhat slower and needs more memory as
% technically a generalized eigenproblem with B=I is solved here.
%
% The following Example for a mostly diagonally dominant sparse matrix A
% demonstrates different types of preconditioning, compared to the standard
% use of the main diagonal of A:
%
% clear all; close all;
% n = 1000; M = spdiags([1:n]',0,n,n); precfun=@(x)M\x;
% A=M+sprandsym(n,.1); Xini=randn(n,5); maxiter=15; tol=1e-5;
% [~,~,~,~,rnp]=lobpcg(Xini,A,tol,maxiter,1);
% [~,~,~,~,r]=lobpcg(Xini,A,[],@(x)precfun(x),tol,maxiter,1);
% subplot(2,2,1), semilogy(r'); hold on; semilogy(rnp',':>');
% title('No preconditioning (top)'); axis tight;
% M(1,2) = 2; precfun=@(x)M\x; % M is no longer symmetric
% [~,~,~,~,rns]=lobpcg(Xini,A,[],@(x)precfun(x),tol,maxiter,1);
% subplot(2,2,2),  semilogy(r'); hold on; semilogy(rns','--s');
% title('Nonsymmetric preconditioning (square)'); axis tight;
% M(1,2) = 0; precfun=@(x)M\(x+10*sin(x)); % nonlinear preconditioning
% [~,~,~,~,rnl]=lobpcg(Xini,A,[],@(x)precfun(x),tol,maxiter,1);
% subplot(2,2,3),  semilogy(r'); hold on; semilogy(rnl','-.*');
% title('Nonlinear preconditioning (star)'); axis tight;
% M=abs(M-3.5*speye(n,n)); precfun=@(x)M\x;
% [~,~,~,~,rs]=lobpcg(Xini,A,[],@(x)precfun(x),tol,maxiter,1);
% subplot(2,2,4),  semilogy(r'); hold on; semilogy(rs','-d');
% title('Selective preconditioning (diamond)'); axis tight;
%
% Revision 4.16 adds support for distributed or codistributed arrays
% available in MATLAB Parallel Computing Toolbox, e.g.,
%
% A = codistributed(diag(1:100)); B = codistributed(diag(101:200));
% [blockVectorX,lambda]=lobpcg(randn(100,2),A,B,1e-5,5,2)
%
% Revision 4.17 adds support for single precision, e.g.,
% A = diag(1:100); B = single(diag(101:200));
% [blockVectorX,lambda]=lobpcg(randn(100,2),A,B,1e-5,15,2);
% A = diag(1:100); B = diag(101:200);
% [blockVectorX,lambda]=lobpcg(randn(100,2,'single'),A,B,1e-5,15,2);
%
% Revision 4.18 removes the check for the size of operatorA apparently
% not working for function handles
%
% Revision 4.19 fixes a crash after an ill-conditioned Gram matrix on
% restart and bugs in the support for distributed and codistributed
% arrays, in the switch to explicit Gram matrices, and in the parsing of
% extra function inputs; the default tolerance now depends on the class
% of blockVectorX. Constraints now work also when blockVectorY does not
% span an invariant subspace (of eigenvectors): the residuals are
% projected as described above, the preconditioner is projected
% symmetrically, and the iterates are re-projected against drift.
% lambdaHistory and residualNormsHistory now have one column per
% Rayleigh-Ritz step, as described above; earlier revisions dropped the
% last columns, e.g., residualNormsHistory was empty for maxIterations=1.
% The last iterate is also checked for convergence. failureFlag is now set
% from the residual norms of the returned eigenpairs, as SciPy warns, also
% when the iterations stop with all the eigenpairs converged, since soft
% locking or the final Rayleigh-Ritz step may move their residual norms
% above the tolerance. The Rayleigh-Ritz steps now factor the Gram matrix
% with chol and sort the Ritz values, as LAPACK sygv inside eigh in
% SciPy, instead of calling eig(gramA,gramB), which silently switches to
% QZ if the Gram matrix is not positive definite; such a step, or one
% with non-finite Gram matrices, is redone without the directions P, as
% in SciPy, and the iterations stop if that fails too. Once the Gram
% matrices are computed explicitly near convergence, they stay explicit,
% as in SciPy; the switch is relative to the Ritz values if they exceed 1,
% and the restart thresholds depend on the precision. The constraints
% are orthonormalized by Cholesky QR twice, and B-orthonormalized so if
% operatorB is given, which keeps the projections accurate also if the
% constraints are ill-conditioned. Invalid maxIterations,
% residualTolerance and verbosityLevel are rejected, integer inputs are
% converted to double, and operator outputs of a wrong size are reported.
% The directions P are dropped once P'*(A*P) or P'*(B*P), with A*P and
% B*P updated by the recurrence, is not Hermitian, which past stagnation
% kept the Rayleigh-Ritz step from giving Ritz values below the exact ones.
% If the residuals are not full rank, A*X and B*X are recomputed, and the
% residuals from them. If these are still numerically dependent, also by
% the rcond of their Cholesky factor, the iterations go on with the
% independent directions of the residuals, and stop only if none is left;
% dependent directions P are reduced in the same way. Only the active
% columns of the residuals and of the directions P are kept, blocks no
% longer used are released, and verbosityLevel = 2 reports every block made
% or released, gh-27362 (as in SciPy). With verbosityLevel = 2, the figures
% 491 and 492, if they exist, are redrawn without being shown or brought to
% the front, so they stay hidden after, e.g.,
% set(0,'DefaultFigureVisible','off').
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% This main function LOBPCG is a version of
% the preconditioned conjugate gradient method (Algorithm 5.1) described in
% A. V. Knyazev, Toward the Optimal Preconditioned Eigensolver:
% Locally Optimal Block Preconditioned Conjugate Gradient Method,
% SIAM Journal on Scientific Computing 23 (2001), no. 2, pp. 517-541.
% http://dx.doi.org/10.1137/S1064827500366124
%
% Known bugs/features:
%
% - an excessively small requested tolerance may result in often restarts
% and instability. The code is not written to produce an eps-level
% accuracy! Use common sense.
%
% - the code may be very sensitive to the number of eigenpairs computed,
% if there is a cluster of eigenvalues not completely included, cf.
%
% operatorA=diag([1 1.99 2:99]);
% [blockVectorX,lambda]=lobpcg(randn(100,1),operatorA,1e-10,80,2);
% [blockVectorX,lambda]=lobpcg(randn(100,2),operatorA,1e-10,80,2);
% [blockVectorX,lambda]=lobpcg(randn(100,3),operatorA,1e-10,80,2);
%
% - using a nonsymmetric preconditioner is possible, but may be unstable
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The main distribution site:
% https://github.com/ulobpcg/ulobpcg/tree/main/octaveMATLAB/blopex_lobpcg_m
%
% A C-version of this code is a part of the
% https://github.com/lobpcg/blopex
% package and is directly available, e.g., in SLEPc and HYPRE.
%
% A python version of this code is in
% https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.lobpcg.html
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   License:  MIT / Apache-2.0
%   Copyright (c) 2000-2026 A.V. Knyazev, Andrew.Knyazev@ucdenver.edu
%   $Revision: 4.19 $  $Date: 16-December-2026
%   This bug-fixing revision is tested in GNU Octave Version: 10.2.0 and
%   MATLAB with Parallel Computing Toolbox 26.2 (R2026b), but is
%   expected to work on any post 2008 MATLAB and Octave.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Begin
% Function gather defined to be identity if nonexistent, before 2016a
if exist('gather', 'file') == 2 || exist('gather', 'builtin') == 5
    mygather=@(x)gather(x);
else
    mygather=@(x)x;
end
%Initial settings
if nargin < 2
    error('BLOPEX:lobpcg:NotEnoughInputs',...
        ['There must be at least 2 input arguments: ',...
        'blockVectorX and operatorA']);
end
if nargin > 8
    warning('BLOPEX:lobpcg:TooManyInputs',...
        ['There must be at most 8 input arguments ',...
        'unless arguments are passed to a function']);
end
if ~isnumeric(blockVectorX)
    error('BLOPEX:lobpcg:FirstInputNotNumeric',...
        'The first input argument blockVectorX must be numeric');
end
if ~isfloat(blockVectorX)
    warning('BLOPEX:lobpcg:FirstInputNotFloat',...
        'blockVectorX of class %s is converted to double.',class(blockVectorX));
    blockVectorX = double(blockVectorX);
end
[n,blockSize]=size(blockVectorX);
if blockSize > n
    error('BLOPEX:lobpcg:FirstInputFat',...
        'The first input argument blockVectorX must be tall, not fat');
end
count_string = 0;
operatorT = [];
operatorB = [];
residualTolerance = [];
maxIterations = [];
verbosityLevel = [];
blockVectorY = []; sizeY = 0;
if isa(operatorA, 'string') && isscalar(operatorA)
    operatorA = char(operatorA);
end
for j = 1:nargin-2
    if isa(varargin{j}, 'string') && isscalar(varargin{j})
        varargin{j} = char(varargin{j}); %a function name, not a scalar
    end
    if isnumeric(varargin{j}) && n > 1 && ndims(varargin{j}) == 2 && ...
            size(varargin{j}, 1) == n && size(varargin{j}, 2) == n
        if isempty(operatorB)
            operatorB = varargin{j};
        else
            error('BLOPEX:lobpcg:TooManyMatrixInputs',...
                ['Too many matrix input arguments. ',...
                'Preconditioner operatorT must be an M-function']);
        end
    elseif isnumeric(varargin{j}) && ndims(varargin{j}) == 2 && ...
            size(varargin{j}, 1) == n && size(varargin{j}, 2) < n && ...
            size(varargin{j}, 2) > 0
        if isempty(blockVectorY)
            blockVectorY = varargin{j};
            sizeY=size(blockVectorY,2);
        else
            error('BLOPEX:lobpcg:WrongConstraintsFormat',...
                'Something wrong with blockVectorY input argument');
        end
    elseif (ischar(varargin{j}) && ~isempty(varargin{j})) || ...
            isa(varargin{j},'function_handle') %'' and "" act as []
        if count_string == 0
            if isempty(operatorB)
                operatorB = varargin{j};
                count_string = count_string + 1;
            else
                operatorT = varargin{j};
                count_string = count_string + 2;
            end
        elseif count_string == 1
            operatorT = varargin{j};
            count_string = count_string + 1;
        else
            warning('BLOPEX:lobpcg:TooManyStringFunctionHandleInputs',...
                'Too many string or FunctionHandle input arguments');
        end
    elseif max(size(varargin{j})) == 1
        if isempty(residualTolerance)
            residualTolerance = varargin{j};
        elseif isempty(maxIterations)
            maxIterations = varargin{j};
        elseif isempty(verbosityLevel)
            verbosityLevel = varargin{j};
        else
            warning('BLOPEX:lobpcg:TooManyScalarInputs',...
                'Too many scalar parameters, need only three');
        end
    elseif isempty(varargin{j})
        if isempty(operatorB)
            count_string = count_string + 1;
        elseif ~isempty(operatorT)
            count_string = count_string + 1;
        elseif ~isempty(blockVectorY)
            error('BLOPEX:lobpcg:UnrecognizedEmptyInput',...
                ['Unrecognized empty input argument number ' int2str(j+2)]);
        end
    else
        error('BLOPEX:lobpcg:UnrecognizedInput',...
            ['Input argument number ' int2str(j+2) ' not recognized.']);
    end
end
if ~isempty(verbosityLevel) && ~((isnumeric(verbosityLevel) || ...
        islogical(verbosityLevel)) && isreal(verbosityLevel) && ...
        isfinite(verbosityLevel) && verbosityLevel >= 0)
    error('BLOPEX:lobpcg:InvalidVerbosityLevel',...
        'verbosityLevel must be 0, 1, or 2.');
end
if ~isempty(blockVectorY) && ~isfloat(blockVectorY)
    warning('BLOPEX:lobpcg:ConstraintsNotFloat',...
        'blockVectorY of class %s is converted to double.',class(blockVectorY));
    blockVectorY = double(blockVectorY);
end
if isnumeric(operatorA) && ~isfloat(operatorA)
    warning('BLOPEX:lobpcg:OperatorNotFloat',...
        'operatorA of class %s is converted to double.',class(operatorA));
    operatorA = double(operatorA);
end
if isnumeric(operatorB) && ~isfloat(operatorB)
    warning('BLOPEX:lobpcg:OperatorNotFloat',...
        'operatorB of class %s is converted to double.',class(operatorB));
    operatorB = double(operatorB);
end
blockVectorX = mygather(blockVectorX);
blockVectorY = mygather(blockVectorY);
if verbosityLevel
    if issparse(blockVectorX)
        fprintf(['The sparse initial guess with %i rows '...
            'and %i columns is detected  \n'],n,blockSize);
    else
        fprintf(['The full initial guess with %i rows '...
            'and %i columns is detected  \n'],n,blockSize);
    end
    if ischar(operatorA)
        fprintf('The main operator is detected as an M-function %s \n',...
            operatorA);
    elseif isa(operatorA,'function_handle')
        fprintf('The main operator is detected as an M-function %s \n',...
            func2str(operatorA));
    elseif issparse(operatorA)
        fprintf('The main operator is detected as a sparse matrix \n');
    else
        fprintf('The main operator is detected as a full matrix \n');
    end
    if isempty(operatorB)
        fprintf('Solving standard eigenvalue problem, not generalized \n');
    elseif ischar(operatorB)
        fprintf(['The second operator of the generalized eigenproblem \n'...
            'is detected as an M-function %s \n'],operatorB);
    elseif isa(operatorB,'function_handle')
        fprintf(['The second operator of the generalized eigenproblem \n'...
            'is detected as an M-function %s \n'],func2str(operatorB));
    elseif issparse(operatorB)
        fprintf(['The second operator of the generalized ',...
            'eigenproblem \n is detected as a sparse matrix \n']);
    else
        fprintf(['The second operator of the generalized ',...
            'eigenproblem \n is detected as a full matrix \n']);
    end
    if isempty(operatorT)
        fprintf('No preconditioner is detected \n');
    elseif ischar(operatorT)
        fprintf('The preconditioner is detected as an M-function %s \n',...
            operatorT);
    elseif isa(operatorT,'function_handle')
        fprintf('The preconditioner is detected as an M-function %s \n',...
            func2str(operatorT));
    end
    if isempty(blockVectorY)
        fprintf('No matrix of constraints is detected \n')
    elseif issparse(blockVectorY)
        fprintf('The sparse matrix of %i constraints is detected \n',sizeY);
    else
        fprintf('The full matrix of %i constraints is detected \n',sizeY);
    end
    if ~isempty(blockVectorY) && issparse(blockVectorY) ~= issparse(blockVectorX)
        warning('BLOPEX:lobpcg:SparsityInconsistent',...
            ['The sparsity formats of the initial guess and ',...
            'the constraints are inconsistent']);
    end
end
% Set defaults
if isempty(residualTolerance)
    residualTolerance = sqrt(eps(class(blockVectorX)))*n;
end
if isempty(maxIterations)
    maxIterations = min(n,20);
end
if isempty(verbosityLevel)
    verbosityLevel = 0;
end
if ~(isnumeric(residualTolerance) && isreal(residualTolerance) && ...
        residualTolerance >= 0)
    error('BLOPEX:lobpcg:InvalidResidualTolerance',...
        'residualTolerance must be a nonnegative number.');
end
if ~(isnumeric(maxIterations) && isreal(maxIterations) && ...
        maxIterations >= 0 && isfinite(maxIterations) && ...
        maxIterations == fix(maxIterations))
    error('BLOPEX:lobpcg:InvalidMaxIterations',...
        'maxIterations must be a nonnegative integer.');
end
if verbosityLevel
    fprintf('Tolerance %e and maximum number of iterations %i \n',...
        residualTolerance,maxIterations)
end
%With verbosityLevel 2, every n-by-blockSize or small block made or released
%is reported, with the numbers and memory of those still referenced,
%gh-27362 (as in SciPy); see memory_track
if verbosityLevel > 1
    memoryMonitor = struct('n', n, 'stage', 'setup', 'names', {{}}, ...
        'sizes', zeros(0, 2), 'bytes', zeros(0, 1));
else
    memoryMonitor = [];
end
memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
memoryMonitor = memory_track(memoryMonitor, 'blockVectorY', blockVectorY);
%constraints preprocessing
% Constraint subspace is S = {x : Y'*B*x = 0} = C^\perp where C = B*Y (or Y).
% Primal vectors X are projected B-orthogonally onto S via P_B.
% Dual residuals R = A*X - B*X*diag(lambda) are projected orthogonally onto
% C^\perp via P_C = I - Q_C*Q_C', so R_proj = 0 exactly at constrained
% eigenpairs (even when span(Y) is not (A,B)-invariant).
% When operatorT is supplied, the symmetric Schur-complement projected
% preconditioner P_T * T * P_T' is applied to R_proj, preserving S and
% vanishing identically at constrained eigenpairs.
hasConstraints = ~isempty(blockVectorY);
if hasConstraints
    colNormsY = mygather(full(sqrt(sum(conj(blockVectorY) .* blockVectorY, 1))));
    if any(colNormsY == 0) || any(~isfinite(colNormsY))
        error('BLOPEX:lobpcg:ConstraintsNotFullRank',...
            'The constraint matrix blockVectorY is not full rank.');
    end
    if issparse(blockVectorY) && isa(colNormsY, 'double')
        blockVectorY = blockVectorY * spdiags(1 ./ colNormsY(:), 0, sizeY, sizeY);
    else
        blockVectorY = bsxfun(@rdivide, blockVectorY, colNormsY);
    end
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorY', blockVectorY);

    if isempty(operatorB)
        blockVectorBY = blockVectorY;
    else
        if isnumeric(operatorB) && isa(operatorB, 'single') && ...
                ~issparse(operatorB) && issparse(blockVectorY)
            blockVectorY = full(blockVectorY);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorY', blockVectorY);
        end
        if isnumeric(operatorB)
            blockVectorBY = mygather(operatorB*blockVectorY);
        else
            blockVectorBY = mygather(feval(operatorB,blockVectorY));
        end
        check_output_size(blockVectorBY, size(blockVectorY), 'operatorB');
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorBY', blockVectorBY);
        % B-orthonormalize Y by Cholesky QR twice, as Q_C below, so that
        % Y'*B*Y = I: the B-orthogonal projections then need no solves with
        % Y'*B*Y, whose condition number is about cond(Y)^2
        for qrPass = 1:2
            gramYB = mygather(full(blockVectorY'*blockVectorBY));
            gramYB = (gramYB'+gramYB)*0.5;
            [cholYB, cholFlagYB] = chol(gramYB);
            memoryMonitor = memory_track(memoryMonitor, 'gramYB', gramYB);
            memoryMonitor = memory_track(memoryMonitor, 'cholYB', cholYB);
            if cholFlagYB ~= 0
                error('BLOPEX:lobpcg:ConstraintsNotFullRank',...
                    ['The constraint matrix blockVectorY is not full rank ',...
                    'or/and operatorB is not positive definite.']);
            end
            if issparse(blockVectorY) && isa(cholYB, 'double')
                blockVectorY = blockVectorY / sparse(cholYB);
            else
                blockVectorY = blockVectorY / cholYB;
            end
            if issparse(blockVectorBY) && isa(cholYB, 'double')
                blockVectorBY = blockVectorBY / sparse(cholYB);
            else
                blockVectorBY = blockVectorBY / cholYB;
            end
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorY', blockVectorY);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorBY', blockVectorBY);
        end
        clear gramYB cholYB cholFlagYB
        memoryMonitor = memory_release(memoryMonitor, 'gramYB', 'cholYB');
    end

    % Build an orthonormal basis Q_C for span(C), C = B*Y (or Y).
    colNormsC = mygather(full(sqrt(sum(conj(blockVectorBY) .* blockVectorBY, 1))));
    if any(colNormsC == 0) || any(~isfinite(colNormsC))
        error('BLOPEX:lobpcg:ConstraintsNotFullRank',...
            'The constraint matrix blockVectorY is not full rank.');
    end
    if issparse(blockVectorBY) && isa(colNormsC, 'double')
        blockVectorQC = blockVectorBY * spdiags(1 ./ colNormsC(:), 0, sizeY, sizeY);
    else
        blockVectorQC = bsxfun(@rdivide, blockVectorBY, colNormsC);
    end
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorQC', blockVectorQC);
    % Cholesky QR twice (CholeskyQR2): the second pass makes Q_C orthonormal
    % to working precision also if C is ill-conditioned, which the first
    % pass alone does not, so the projections stay accurate; Q_C stays a
    % combination of the columns of C, sparse if C is, unlike with
    % Householder QR, which also follows span(C) less closely
    for qrPass = 1:2
        gramC = mygather(full(blockVectorQC'*blockVectorQC));
        gramC = (gramC'+gramC)*0.5;
        [cholPass, cholFlagC] = chol(gramC);
        memoryMonitor = memory_track(memoryMonitor, 'gramC', gramC);
        memoryMonitor = memory_track(memoryMonitor, 'cholPass', cholPass);
        if cholFlagC ~= 0
            error('BLOPEX:lobpcg:ConstraintsNotFullRank',...
                'The constraint matrix blockVectorY is not full rank.');
        end
        if issparse(blockVectorQC) && isa(cholPass, 'double')
            blockVectorQC = blockVectorQC / sparse(cholPass);
        else
            blockVectorQC = blockVectorQC / cholPass;
        end
        if qrPass == 1
            cholC = cholPass;
        else
            cholC = cholPass*cholC; %upper triangular, C = Q_C*cholC
        end
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorQC', blockVectorQC);
        memoryMonitor = memory_track(memoryMonitor, 'cholC', cholC);
    end
    % Keep only Q_C (and Y if operatorB is given): B*Y = Q_C*coordBY with
    % the small upper triangular coordBY, so B*Y itself is not stored
    if isempty(operatorB)
        blockVectorY = [];
        memoryMonitor = memory_release(memoryMonitor, 'blockVectorY');
    else
        coordBY = cholC*diag(colNormsC);
        memoryMonitor = memory_track(memoryMonitor, 'coordBY', coordBY);
    end
    clear blockVectorBY colNormsY colNormsC gramC cholC cholPass cholFlagC qrPass gramYB
    memoryMonitor = memory_release(memoryMonitor, 'blockVectorBY', 'gramC', 'cholC', ...
        'cholPass');

    if n - sizeY < blockSize
        error('BLOPEX:lobpcg:ConstraintsTooTight',...
            ['The problem size minus the number of constraints is ',...
            'smaller than the block size.']);
    end

    if ~isempty(operatorT) && n - sizeY >= 5*blockSize
        blockVectorTQC = mygather(feval(operatorT, blockVectorQC));
        check_output_size(blockVectorTQC, size(blockVectorQC), 'operatorT');
        if isa(blockVectorQC, 'double') && isa(blockVectorTQC, 'single')
            blockVectorTQC = double(blockVectorTQC);
        end
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorTQC', blockVectorTQC);
        gramYT = mygather(full(blockVectorQC'*blockVectorTQC));
        memoryMonitor = memory_track(memoryMonitor, 'gramYT', gramYT);
        gramYTNorm = norm(gramYT, 'fro');
        if norm(gramYT - gramYT', 'fro') <= ...
                1e-6 * max(gramYTNorm, eps(class(gramYT)))
            gramYT = (gramYT'+gramYT)*0.5;
            memoryMonitor = memory_track(memoryMonitor, 'gramYT', gramYT);
        end
        clear gramYTNorm
        % operatorT singular on the constraints, e.g., one that already
        % projects them out, makes gramYT singular: then the preconditioned
        % residuals are projected orthogonally, P_C*T*P_C, instead
        schurPreconditioner = all(isfinite(gramYT(:))) && ...
            rcond(gramYT) > eps(class(gramYT));
        if ~schurPreconditioner
            warning('BLOPEX:lobpcg:PreconditionerSingularOnConstraints',...
                ['operatorT is singular on the constraints, so its output ',...
                'is projected orthogonally onto their complement.']);
            blockVectorTQC = [];
            gramYT = [];
            memoryMonitor = memory_release(memoryMonitor, 'blockVectorTQC', 'gramYT');
        end
    end

    if ~issparse(blockVectorX) && isa(blockVectorX, 'single') && ...
            n - sizeY >= 5*blockSize
        if issparse(blockVectorQC)
            blockVectorQC = full(blockVectorQC);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorQC', blockVectorQC);
        end
        if issparse(blockVectorY)
            blockVectorY = full(blockVectorY);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorY', blockVectorY);
        end
        if ~isempty(operatorT) && issparse(blockVectorTQC)
            blockVectorTQC = full(blockVectorTQC);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorTQC', blockVectorTQC);
        end
    end
else
    blockVectorQC = [];
end
% Small problems (n - sizeY < 5*blockSize): fall back to a dense
% eigensolver with a warning, as in SciPy, also supporting constraints Y.
if n - sizeY < 5*blockSize
    [blockVectorX, lambda, failureFlag, lambdaHistory, ...
        residualNormsHistory, memoryMonitor] = solve_small_dense( ...
        blockVectorX, operatorA, operatorB, hasConstraints, ...
        blockVectorQC, sizeY, residualTolerance, verbosityLevel, ...
        mygather, memoryMonitor);
    clear blockVectorQC blockVectorY coordBY
    memoryMonitor = memory_release(memoryMonitor, 'blockVectorQC', ...
        'blockVectorY', 'coordBY');
    memory_close(memoryMonitor);
    varargout(1) = {failureFlag};
    varargout(2) = {lambdaHistory};
    varargout(3) = {residualNormsHistory};
    return
end
if hasConstraints
    colNormsXBefore = mygather(full(sqrt(sum(conj(blockVectorX) .* blockVectorX, 1))));
    for projPass = 1:2
        if isempty(operatorB)
            projCoeffX = mygather(blockVectorQC'*blockVectorX);
            if issparse(blockVectorX) && issparse(blockVectorQC) && isa(projCoeffX, 'double')
                blockVectorX = blockVectorX - blockVectorQC*sparse(projCoeffX);
            else
                blockVectorX = blockVectorX - blockVectorQC*projCoeffX;
            end
            memoryMonitor = memory_track(memoryMonitor, 'projCoeffX', projCoeffX);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
        else
            projCoeffX = coordBY'*mygather(full(blockVectorQC'*blockVectorX));
            if issparse(blockVectorX) && issparse(blockVectorY) && isa(projCoeffX, 'double')
                blockVectorX = blockVectorX - blockVectorY*sparse(projCoeffX);
            else
                blockVectorX = blockVectorX - blockVectorY*projCoeffX;
            end
            memoryMonitor = memory_track(memoryMonitor, 'projCoeffX', projCoeffX);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
        end
    end
    colNormsXAfter = mygather(full(sqrt(sum(conj(blockVectorX) .* blockVectorX, 1))));
    constraintsCollapsed = any(colNormsXBefore > 0 & ...
        colNormsXAfter <= sqrt(eps(class(colNormsXAfter))) * colNormsXBefore);
    clear projCoeffX projPass colNormsXBefore colNormsXAfter
    memoryMonitor = memory_release(memoryMonitor, 'projCoeffX');
else
    constraintsCollapsed = false;
end
%Making the initial vectors (operatorB-) orthonormal
if isempty(operatorB)
    %[blockVectorX,gramXBX] = qr(blockVectorX,0);
    if hasConstraints && constraintsCollapsed
        error('BLOPEX:lobpcg:ConstraintsTooTight',...
            'The initial approximation after constraints is not full rank');
    end
    gramXBX=mygather(blockVectorX'*blockVectorX);
    if ~isreal(gramXBX)
        gramXBX=(gramXBX+gramXBX')*0.5;
    end
    [gramXBX,cholFlag]=chol(gramXBX);
    memoryMonitor = memory_track(memoryMonitor, 'gramXBX', gramXBX);
    if cholFlag == 0 && hasConstraints && blockSize > 1
        cholColNorms = sqrt(sum(conj(gramXBX) .* gramXBX, 1));
        if any(real(diag(gramXBX))' <= 4 * sqrt(eps(class(gramXBX))) * cholColNorms)
            cholFlag = 1;
        end
        clear cholColNorms
    end
    if  cholFlag ~= 0
        error('BLOPEX:lobpcg:ConstraintsTooTight',...
            'The initial approximation after constraints is not full rank');
    end
    blockVectorX = blockVectorX/gramXBX;
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
else
    %[blockVectorX,blockVectorBX] = orth(operatorB,blockVectorX);
    if hasConstraints && constraintsCollapsed
        error('BLOPEX:lobpcg:InitialNotFullRank',...
            '%s\n%s', ...
            'The initial approximation after constraints is not ',...
            'full rank or/and operatorB is not positive definite');
    end
    if isnumeric(operatorB)
        blockVectorBX = mygather(operatorB*blockVectorX);
    else
        blockVectorBX = mygather(feval(operatorB,blockVectorX));
    end
    check_output_size(blockVectorBX, size(blockVectorX), 'operatorB');
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorBX', blockVectorBX);
    gramXBX=mygather(blockVectorX'*blockVectorBX);
    if verbosityLevel > 0
        report_nonhermitian(gramXBX, 'gramB');
    end
    if ~isreal(gramXBX)
        gramXBX=(gramXBX+gramXBX')*0.5;
    end
    [gramXBX,cholFlag]=chol(gramXBX);
    memoryMonitor = memory_track(memoryMonitor, 'gramXBX', gramXBX);
    if cholFlag == 0 && hasConstraints && blockSize > 1
        cholColNorms = sqrt(sum(conj(gramXBX) .* gramXBX, 1));
        if any(real(diag(gramXBX))' <= 4 * sqrt(eps(class(gramXBX))) * cholColNorms)
            cholFlag = 1;
        end
        clear cholColNorms
    end
    if  cholFlag ~= 0
        error('BLOPEX:lobpcg:InitialNotFullRank',...
            '%s\n%s', ...
            'The initial approximation after constraints is not ',...
            'full rank or/and operatorB is not positive definite');
    end
    blockVectorX = blockVectorX/gramXBX;
    blockVectorBX = blockVectorBX/gramXBX;
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorBX', blockVectorBX);
end
%Whether X, R and P are (operatorB-)orthonormal to about sqrt(eps), as the
%implicit Gram matrices take them, see factor_rcond, gh-27325
accurate = factor_rcond(gramXBX) > eps(class(gramXBX))^(1/4);
%gramXBX is not used anymore, gh-27362
clear gramXBX
memoryMonitor = memory_release(memoryMonitor, 'gramXBX');
% Preallocation; R, A*R and B*R are made in each iteration, and P, A*P and
% B*P by its update, so that none is kept while not used, gh-27362
residualNormsHistory=zeros(blockSize,maxIterations+2);
lambdaHistory=zeros(blockSize,maxIterations+2);
condestGhistory=zeros(1,maxIterations+1);
%Initial settings for the loop
if isnumeric(operatorA)
    blockVectorAX = mygather(operatorA*blockVectorX);
else
    blockVectorAX = mygather(feval(operatorA,blockVectorX));
end
check_output_size(blockVectorAX, size(blockVectorX), 'operatorA');
memoryMonitor = memory_track(memoryMonitor, 'blockVectorAX', blockVectorAX);
if hasConstraints
    if ~issparse(blockVectorAX) && isa(blockVectorAX, 'single')
        if issparse(blockVectorQC)
            blockVectorQC = full(blockVectorQC);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorQC', blockVectorQC);
        end
        if issparse(blockVectorY)
            blockVectorY = full(blockVectorY);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorY', blockVectorY);
        end
        if ~isempty(operatorT) && issparse(blockVectorTQC)
            blockVectorTQC = full(blockVectorTQC);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorTQC', blockVectorTQC);
        end
    end
    if isempty(operatorB)
        if isnumeric(operatorA)
            blockVectorAY = mygather(operatorA*blockVectorQC);
        else
            blockVectorAY = mygather(feval(operatorA,blockVectorQC));
        end
    else
        if isnumeric(operatorA)
            blockVectorAY = mygather(operatorA*blockVectorY);
        else
            blockVectorAY = mygather(feval(operatorA,blockVectorY));
        end
    end
    check_output_size(blockVectorAY, [n, sizeY], 'operatorA');
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorAY', blockVectorAY);
end
gramXAX = mygather(full(blockVectorX'*blockVectorAX));
if verbosityLevel > 0
    report_nonhermitian(gramXAX, 'gramA');
end
gramXAX = (gramXAX + gramXAX')*0.5;
memoryMonitor = memory_track(memoryMonitor, 'gramXAX', gramXAX);
if ~all(isfinite(gramXAX(:)))
    error('BLOPEX:lobpcg:InitialGramNotFinite',...
        'blockVectorX''*operatorA*blockVectorX is not finite.');
end
% X is already (operatorB-)orthonormal, so the initial Rayleigh-Ritz step
% is a standard Hermitian eigenproblem, as in SciPy; the later steps use
% rayleigh_ritz
[coordX,gramXAX]=eig(gramXAX);
[lambda,order]=sort(real(diag(gramXAX))); %eig may not sort the eigenvalues
coordX=coordX(:,order);
memoryMonitor = memory_track(memoryMonitor, 'gramXAX', gramXAX);
memoryMonitor = memory_track(memoryMonitor, 'coordX', coordX);
if issparse(blockVectorX)
    coordX=sparse(coordX);
    memoryMonitor = memory_track(memoryMonitor, 'coordX', coordX);
end
blockVectorX  =  blockVectorX*coordX;
blockVectorAX = blockVectorAX*coordX;
if ~isempty(operatorB)
    blockVectorBX = blockVectorBX*coordX;
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorBX', blockVectorBX);
end
memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
memoryMonitor = memory_track(memoryMonitor, 'blockVectorAX', blockVectorAX);
%gramXAX of the initial step is not used anymore, gh-27362
clear coordX gramXAX
memoryMonitor = memory_release(memoryMonitor, 'coordX', 'gramXAX');
condestGhistory(1)=-log10(eps(class(lambda)))/2; %if too small cause unnecessary restarts
lambdaHistory(1:blockSize,1) = mygather(lambda);
activeMask = true(blockSize,1);
% currentBlockSize = blockSize; %iterate all
%
% restart=1;%steepest descent
%The main part of the method is the loop of the CG method: begin
%The extra pass maxIterations+1 only computes the residuals of the last
%iterate, for the convergence check and the histories, and then stops.
%implicit Gram matrices until X has converged
explicitGramFlag = false;
%Whether A*X and B*X were just computed, not updated by the recurrence, and
%whether their last recomputation for dependent residuals did not help,
%gh-27325 (as in SciPy)
axFresh = true;
retryUseless = false;
%The constraints for b_orthonormalize_reduce, empty if there are none: Q_C,
%A*Q_C or A*Y, and with operatorB also Y and coordBY
if ~hasConstraints
    blockVectorQC = [];
    blockVectorAY = [];
end
if ~hasConstraints || isempty(operatorB)
    coordBY = [];
end
for iterationNumber=1:maxIterations+1
    if ~isempty(memoryMonitor)
        memoryMonitor.stage = sprintf('iteration %i', iterationNumber);
    end
    
    %     %Computing the active residuals
    %     if isempty(operatorB)
    %%         if currentBlockSize > 1
    %%             blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %%                 blockVectorX(:,activeMask)*spdiags(lambda(activeMask),0,currentBlockSize,currentBlockSize);
    %%         else
    %%             blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %%                 blockVectorX(:,activeMask)*lambda(activeMask);
    %%         end
    %         blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %         bsxfun(@times,blockVectorX(:,activeMask),lambda(activeMask)');
    %     else
    %%         if currentBlockSize > 1
    %%             blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %%                 blockVectorBX(:,activeMask)*spdiags(lambda(activeMask),0,currentBlockSize,currentBlockSize);
    %%         else
    %%             blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %%                 blockVectorBX(:,activeMask)*lambda(activeMask);
    %%         end
    %         blockVectorR(:,activeMask)=blockVectorAX(:,activeMask) - ...
    %         bsxfun(@times,blockVectorBX(:,activeMask),lambda(activeMask)');
    %     end
    
    %The residuals are computed from A*X and B*X updated by the recurrence.
    %Near attainable accuracy, more so in single, its errors can make the
    %residuals nearly dependent, while those of operatorA times X are not:
    %on a Sakurai matrix in single, 10 of 20 runs stopped early without
    %the retry below. If the Cholesky factorization of the residuals' Gram
    %matrix fails, or its factor is too ill-conditioned (Cholesky can pass
    %on a numerically singular Gram matrix), A*X and B*X are recomputed, and
    %the residuals from them, and P is dropped in this step. If the
    %residuals are still dependent, the iterations have run out of space,
    %e.g., in an invariant subspace of dimension less than twice the block
    %size: they go on in the space that is left, with the independent
    %directions of the residuals, gh-27325 (as in SciPy). A*X and B*X are
    %not recomputed if they are fresh, nor after a recomputation that did
    %not help, until the residuals are independent again; but they are
    %recomputed before the iterations stop, if no direction is left
    residualRefreshed = 0;
    stopIterations = false;
    %B*R and A*R are made in each iteration, of the active columns of R,
    %with the types of B*X and A*X, which may differ from X in class or
    %sparsity, gh-27362
    for residualPass = 1:2
        if residualPass == 2
            if verbosityLevel
                fprintf(['Restart on step %i with A*X and B*X recomputed, ',...
                    'as the residuals were not full rank \n'],iterationNumber);
            end
            if isnumeric(operatorA)
                blockVectorAX = mygather(operatorA*blockVectorX);
            else
                blockVectorAX = mygather(feval(operatorA,blockVectorX));
            end
            if ~isempty(operatorB)
                if isnumeric(operatorB)
                    blockVectorBX = mygather(operatorB*blockVectorX);
                else
                    blockVectorBX = mygather(feval(operatorB,blockVectorX));
                end
                memoryMonitor = memory_track(memoryMonitor, 'blockVectorBX', blockVectorBX);
            end
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorAX', blockVectorAX);
            residualRefreshed = 1;
            axFresh = true;
        end
        %Computing all residuals
        if isempty(operatorB)
            %         if blockSize > 1
            %     
            %                 blockVectorX*spdiags(lambda,0,blockSize,blockSize);
            %         else
            %             blockVectorR = blockVectorAX - blockVectorX*lambda;
            %             %to make blockVectorR full when lambda is just a scalar
            %         end

            if issparse(blockVectorX) && isa(lambda,'double')
                blockVectorR = blockVectorAX - ...
                    blockVectorX*spdiags(lambda,0,blockSize,blockSize);
            else
                blockVectorR = blockVectorAX - ...
                    bsxfun(@times,blockVectorX,lambda');
            end
        else
            %        if blockSize > 1
            %     
            %                 blockVectorBX*spdiags(lambda,0,blockSize,blockSize);
            %        else
            %             blockVectorR = blockVectorAX - blockVectorBX*lambda;
            %        end

            if issparse(blockVectorX) && isa(lambda,'double')
                blockVectorR = blockVectorAX - ...
                    blockVectorBX*spdiags(lambda,0,blockSize,blockSize);
            else
                blockVectorR = blockVectorAX - ...
                    bsxfun(@times,blockVectorBX,lambda');
            end
        end
    
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorR', blockVectorR);
        %Projecting all residuals onto C^\perp = (B*Y)^\perp before measuring norms
        if hasConstraints
            if ~issparse(blockVectorR) && isa(blockVectorR, 'single')
                if issparse(blockVectorQC)
                    blockVectorQC = full(blockVectorQC);
                    memoryMonitor = memory_track(memoryMonitor, 'blockVectorQC', blockVectorQC);
                end
                if issparse(blockVectorY)
                    blockVectorY = full(blockVectorY);
                    memoryMonitor = memory_track(memoryMonitor, 'blockVectorY', blockVectorY);
                end
                if ~isempty(operatorT) && issparse(blockVectorTQC)
                    blockVectorTQC = full(blockVectorTQC);
                    memoryMonitor = memory_track(memoryMonitor, 'blockVectorTQC', blockVectorTQC);
                end
                if issparse(blockVectorAY)
                    blockVectorAY = full(blockVectorAY);
                    memoryMonitor = memory_track(memoryMonitor, 'blockVectorAY', blockVectorAY);
                end
            end
            for projPass = 1:2
                projCoeffR = mygather(blockVectorQC'*blockVectorR);
                if issparse(blockVectorR) && issparse(blockVectorQC) && isa(projCoeffR, 'double')
                    blockVectorR = blockVectorR - blockVectorQC*sparse(projCoeffR);
                else
                    blockVectorR = blockVectorR - blockVectorQC*projCoeffR;
                end
                memoryMonitor = memory_track(memoryMonitor, 'projCoeffR', projCoeffR);
                memoryMonitor = memory_track(memoryMonitor, 'blockVectorR', blockVectorR);
            end
            clear projCoeffR projPass
            memoryMonitor = memory_release(memoryMonitor, 'projCoeffR');
        end
    
        residualNorms = mygather(full(sqrt(sum(conj(blockVectorR).*blockVectorR)')));
        residualNormsHistory(1:blockSize,iterationNumber) = ...
            mygather(residualNorms);
    
        %index antifreeze, also with the residual norms recomputed in pass 2.
        %A converged vector iterates again if its residual norm exceeds the
        %tolerance: the Rayleigh-Ritz method rotates the vectors in the
        %eigenspace of a multiple eigenvalue arbitrarily, so that a converged
        %one can change places with one still iterated, scipy gh-27325. Every
        %step updates P of all vectors, so none is outdated.
        activeMask = full(residualNorms > residualTolerance);
        %activeMask = full(residualNorms > 0);      %iterate all, ignore freeze
        
        currentBlockSize = mygather(sum(activeMask));
        if  currentBlockSize == 0
            stopIterations = true;
            break %all eigenpairs converged
        end
        if residualPass == 1 && iterationNumber > maxIterations
            stopIterations = true;
            break %maxIterations steps are done; the last iterate is checked
        end
        %From here on, only the active columns of R, and of P, A*P and B*P,
        %are kept, as in SciPy, gh-27362; P is dropped in the second pass
        blockVectorR = active_columns(blockVectorR, activeMask);
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorR', blockVectorR);
        if residualPass == 1 && iterationNumber > 1
            blockVectorP = active_columns(blockVectorP, activeMask);
            blockVectorAP = active_columns(blockVectorAP, activeMask);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorP', blockVectorP);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorAP', blockVectorAP);
            if ~isempty(operatorB)
                blockVectorBP = active_columns(blockVectorBP, activeMask);
                memoryMonitor = memory_track(memoryMonitor, 'blockVectorBP', blockVectorBP);
            end
        elseif residualPass == 2
            blockVectorP = [];
            blockVectorAP = [];
            blockVectorBP = [];
            memoryMonitor = memory_release(memoryMonitor, 'blockVectorP', ...
                'blockVectorAP', 'blockVectorBP');
        end
    
        %Applying the (constraint-projected) preconditioner operatorT to active residuals
        if ~isempty(operatorT)
            if hasConstraints && schurPreconditioner
                blockVectorR = like_block(blockVectorR - ...
                    blockVectorQC*(gramYT\mygather(full(blockVectorTQC'*...
                    blockVectorR))), blockVectorR);
            end
            blockVectorR = like_block(...
                mygather(feval(operatorT,blockVectorR)), blockVectorR);
            if hasConstraints
                for projPass = 1:2
                    if schurPreconditioner
                        blockVectorR = like_block(blockVectorR - ...
                            blockVectorTQC*(gramYT\mygather(full(blockVectorQC'*...
                            blockVectorR))), blockVectorR);
                    else
                        blockVectorR = like_block(blockVectorR - ...
                            blockVectorQC*mygather(full(blockVectorQC'*...
                            blockVectorR)), blockVectorR);
                    end
                end
                clear projPass
            end
        end
    
        %Making active (preconditioned) residuals orthogonal to blockVectorX,
        %in place in MATLAB, gh-27362; a sparse R stays sparse
        if isempty(operatorB)
            coefR = mygather(blockVectorX'*blockVectorR);
        else
            coefR = mygather(blockVectorBX'*blockVectorR);
        end
        if issparse(blockVectorR)
            blockVectorR = like_block(blockVectorR - blockVectorX*coefR, ...
                blockVectorR);
        else
            blockVectorR = blockVectorR - blockVectorX*coefR;
        end
        clear coefR
    
        %Making active residuals orthonormal; gramRBR is kept for
        %b_orthonormalize_reduce
        if isempty(operatorB)
            %[blockVectorR(:,activeMask),gramRBR]=...
            %qr(blockVectorR(:,activeMask),0); %to increase stability
            gramRBR=mygather(blockVectorR'*blockVectorR);
        else
            if isnumeric(operatorB)
                blockVectorBR = like_block( ...
                    mygather(operatorB*blockVectorR), blockVectorBX);
            else
                blockVectorBR = like_block( ...
                    mygather(feval(operatorB,blockVectorR)), blockVectorBX);
            end
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorBR', blockVectorBR);
            gramRBR=mygather(blockVectorR'*blockVectorBR);
            if verbosityLevel > 0
                report_nonhermitian(gramRBR, 'gramB');
            end
        end
        if ~isreal(gramRBR)
            gramRBR=(gramRBR+gramRBR')*0.5;
        end
        memoryMonitor = memory_track(memoryMonitor, 'gramRBR', gramRBR);
        [cholRBR,cholFlag]=chol(gramRBR);
        memoryMonitor = memory_track(memoryMonitor, 'cholRBR', cholRBR);
        if cholFlag == 0
            rcondR = factor_rcond(cholRBR);
            if ~(rcondR > eps(class(cholRBR))^(1/3))
                cholFlag = -1; %numerically dependent, gh-27325
            end
        end
        accurate = accurate && cholFlag == 0 && ...
            rcondR > eps(class(cholRBR))^(1/4);
        if  cholFlag == 0
            %Multiply by the inverse Cholesky factor, as in SciPy, rather
            %than dividing by cholRBR: V/U transposes V twice and peaks
            %about 1 block higher in MATLAB and GNU Octave, gh-27362
            cholRBR = invert_cholesky(cholRBR);
            if issparse(blockVectorR) && isa(cholRBR, 'double')
                blockVectorR = like_block(...
                    blockVectorR*sparse(cholRBR), blockVectorR);
            else
                blockVectorR = like_block(blockVectorR*cholRBR, blockVectorR);
            end
            if ~isempty(operatorB)
                if issparse(blockVectorBR) && isa(cholRBR, 'double')
                    blockVectorBR = like_block(...
                        blockVectorBR*sparse(cholRBR), blockVectorBR);
                else
                    blockVectorBR = like_block(...
                        blockVectorBR*cholRBR, blockVectorBR);
                end
            end
            retryUseless = false;
            break
        end
        if residualPass == 1 && ~axFresh && ~retryUseless
            continue %retry with A*X and B*X recomputed
        end
        %Keep the independent directions of the residuals, gh-27325
        %R and B*R are handed over to the reduction, in MATLAB's in-place
        %call form, so that each is released once reduced, as in SciPy,
        %gh-27362; their types are kept in templates without columns
        templateR = blockVectorR(:,[]);
        if isempty(operatorB)
            [blockVectorR, ~, ~, memoryMonitor] = b_orthonormalize_reduce( ...
                gramRBR, blockVectorR, [], [], blockVectorX, [], ...
                blockVectorQC, blockVectorY, coordBY, [], false, mygather, ...
                memoryMonitor);
        else
            templateBR = blockVectorBR(:,[]);
            [blockVectorR, blockVectorBR, ~, memoryMonitor] = b_orthonormalize_reduce( ...
                gramRBR, blockVectorR, blockVectorBR, ...
                [], blockVectorX, blockVectorBX, blockVectorQC, ...
                blockVectorY, coordBY, [], false, mygather, memoryMonitor);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorBR', blockVectorBR);
        end
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorR', blockVectorR);
        if ~isempty(blockVectorR)
            blockVectorR = like_block(blockVectorR, templateR);
            if ~isempty(operatorB)
                blockVectorBR = like_block(blockVectorBR, templateBR);
            end
            if residualPass == 2
                retryUseless = true; %the recomputation did not help
            end
            break
        end
        if axFresh
            if isempty(operatorB)
                warning('BLOPEX:lobpcg:ResidualNotFullRank',...
                    'The residual is not full rank.');
            else
                warning('BLOPEX:lobpcg:ResidualNotFullRankOrElse',...
                    ['The residual is not full rank or/and operatorB ',...
                    'is not positive definite.']);
            end
            stopIterations = true;
            break
        end
        %no direction is left, but A*X is not fresh: A*X and B*X are
        %recomputed before the iterations stop
    end
    if stopIterations
        break
    end
    clear gramRBR cholRBR;
    memoryMonitor = memory_release(memoryMonitor, 'gramRBR', 'cholRBR');
    if hasConstraints
        for projPass = 1:2
            if isempty(operatorB)
                alphaR = mygather(blockVectorQC'*blockVectorR);
                memoryMonitor = memory_track(memoryMonitor, 'alphaR', alphaR);
                if issparse(blockVectorR) && issparse(blockVectorQC) && isa(alphaR, 'double')
                    blockVectorR = like_block(blockVectorR - ...
                        blockVectorQC*sparse(alphaR), blockVectorR);
                else
                    blockVectorR = like_block(blockVectorR - ...
                        blockVectorQC*alphaR, blockVectorR);
                end
            else
                alphaR = coordBY'*mygather(full(blockVectorQC'*...
                    blockVectorR));
                memoryMonitor = memory_track(memoryMonitor, 'alphaR', alphaR);
                if issparse(blockVectorR) && issparse(blockVectorY) && isa(alphaR, 'double')
                    blockVectorR = like_block(blockVectorR - ...
                        blockVectorY*sparse(alphaR), blockVectorR);
                else
                    blockVectorR = like_block(blockVectorR - ...
                        blockVectorY*alphaR, blockVectorR);
                end
                if issparse(blockVectorBR) && issparse(blockVectorQC) && isa(alphaR, 'double')
                    blockVectorBR = like_block(blockVectorBR - ...
                        blockVectorQC*sparse(coordBY*alphaR), blockVectorBR);
                else
                    blockVectorBR = like_block(blockVectorBR - ...
                        blockVectorQC*(coordBY*alphaR), blockVectorBR);
                end
            end
        end
        clear alphaR projPass
        memoryMonitor = memory_release(memoryMonitor, 'alphaR');
    end
    
    if iterationNumber == 1
        restart=1;
    else
        restart=0;
    end
    if residualRefreshed
        %P is dropped after A*X and B*X are recomputed, also if that did
        %not help: P comes from the residuals of the updated A*X
        restart=1;
    end

    %Making active conjugate directions orthonormal, before A*R is computed,
    %so that A*R is not alive together with the temporaries made here,
    %gh-27362 (as in SciPy), and only if P is kept:
    %restart is already 1 on the first step and after A*X and B*X were
    %recomputed above, and P is then dropped, as in SciPy, with no work on
    %it. The Cholesky factorization of P'*B*P below only sets restart to 1,
    %when it fails: resetting it to 0 on success kept P after the
    %recomputation. If P is numerically dependent, but has not drifted, its
    %independent directions are kept, gh-27325 (as in SciPy)
    if iterationNumber > 1 && ~restart
        skewedPBP = false;
        if isempty(operatorB)
            %[blockVectorP(:,activeMask),gramPBP] = qr(blockVectorP(:,activeMask),0);
            gramPBP=mygather(blockVectorP'*blockVectorP);
        else
            gramPBP=mygather(blockVectorP'*blockVectorBP);
            %B*P is updated by the recurrence, as A*P is; see the test of
            %P'*(A*P) in the Rayleigh-Ritz step below
            skewedPBP = is_skewed(gramPBP);
        end
        memoryMonitor = memory_track(memoryMonitor, 'gramPBP', gramPBP);
        if ~skewedPBP
            if ~isreal(gramPBP)
                gramPBP=(gramPBP+gramPBP')*0.5;
                memoryMonitor = memory_track(memoryMonitor, 'gramPBP', gramPBP);
            end
            %gramPBP is kept for b_orthonormalize_reduce
            [cholPBP,cholFlag]=chol(gramPBP);
            memoryMonitor = memory_track(memoryMonitor, 'cholPBP', cholPBP);
            if cholFlag == 0
                rcondP = factor_rcond(cholPBP);
                if ~(rcondP > eps(class(cholPBP))^(1/3))
                    cholFlag = -1; %numerically dependent, gh-27325
                end
            end
        end
        accurate = accurate && ~skewedPBP && cholFlag == 0 && ...
            rcondP > eps(class(cholPBP))^(1/4);
        if skewedPBP
            if verbosityLevel
                fprintf(['Restart on step %i as B*P drifted from ',...
                    'operatorB times P \n'],iterationNumber);
            end
            restart = 1;
        elseif  cholFlag == 0
            %Multiply by the inverse Cholesky factor rather than dividing by
            %cholPBP: V/U peaks ~1 block higher here in MATLAB and Octave,
            %gh-27362
            cholPBP = invert_cholesky(cholPBP);
            if issparse(blockVectorP) && isa(cholPBP, 'double')
                blockVectorP = like_block(...
                    blockVectorP*sparse(cholPBP), blockVectorP);
            else
                blockVectorP = like_block(blockVectorP*cholPBP, blockVectorP);
            end
            if issparse(blockVectorAP) && isa(cholPBP, 'double')
                blockVectorAP = like_block(...
                    blockVectorAP*sparse(cholPBP), blockVectorAP);
            else
                blockVectorAP = like_block(...
                    blockVectorAP*cholPBP, blockVectorAP);
            end
            if ~isempty(operatorB)
                if issparse(blockVectorBP) && isa(cholPBP, 'double')
                    blockVectorBP = like_block(...
                        blockVectorBP*sparse(cholPBP), blockVectorBP);
                else
                    blockVectorBP = like_block(...
                        blockVectorBP*cholPBP, blockVectorBP);
                end
            end
        else
            %P, B*P and A*P are handed over likewise, gh-27362
            templateP = blockVectorP(:,[]);
            templateAP = blockVectorAP(:,[]);
            if isempty(operatorB)
                [blockVectorP, ~, blockVectorAP, memoryMonitor] = b_orthonormalize_reduce( ...
                    gramPBP, blockVectorP, [], ...
                    blockVectorAP, [], [], blockVectorQC, ...
                    blockVectorY, coordBY, blockVectorAY, false, mygather, ...
                    memoryMonitor);
            else
                templateBP = blockVectorBP(:,[]);
                [blockVectorP, blockVectorBP, blockVectorAP, memoryMonitor] = ...
                    b_orthonormalize_reduce(gramPBP, blockVectorP, ...
                    blockVectorBP, blockVectorAP, ...
                    [], [], blockVectorQC, blockVectorY, coordBY, ...
                    blockVectorAY, true, mygather, memoryMonitor);
                memoryMonitor = memory_track(memoryMonitor, 'blockVectorBP', blockVectorBP);
            end
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorP', blockVectorP);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorAP', blockVectorAP);
            if isempty(blockVectorP)
                %no warning by default, as for the other restarts and in
                %SciPy, since lobpcg goes on without P in this step
                if verbosityLevel
                    if isempty(operatorB)
                        warning('BLOPEX:lobpcg:DirectionNotFullRank',...
                            'The direction matrix is not full rank.');
                    else
                        warning('BLOPEX:lobpcg:DirectionNotFullRank',...
                            ['The direction matrix is not full rank ',...
                            'or/and operatorB is not positive definite.']);
                    end
                end
                restart = 1;
            else
                blockVectorP = like_block(blockVectorP, templateP);
                blockVectorAP = like_block(blockVectorAP, templateAP);
                if ~isempty(operatorB)
                    blockVectorBP = like_block(blockVectorBP, templateBP);
                end
            end
        end
        clear gramPBP
        if ~skewedPBP
            clear cholPBP
        end
        memoryMonitor = memory_release(memoryMonitor, 'gramPBP', 'cholPBP');
        if hasConstraints && ~restart
            for projPass = 1:2
                if isempty(operatorB)
                    alphaP = mygather(blockVectorQC'*blockVectorP);
                    memoryMonitor = memory_track(memoryMonitor, 'alphaP', alphaP);
                    if issparse(blockVectorP) && issparse(blockVectorQC) && isa(alphaP, 'double')
                        blockVectorP = like_block(blockVectorP - ...
                            blockVectorQC*sparse(alphaP), blockVectorP);
                    else
                        blockVectorP = like_block(blockVectorP - ...
                            blockVectorQC*alphaP, blockVectorP);
                    end
                    if issparse(blockVectorAP) && issparse(blockVectorAY) && isa(alphaP, 'double')
                        blockVectorAP = like_block(blockVectorAP - ...
                            blockVectorAY*sparse(alphaP), blockVectorAP);
                    else
                        blockVectorAP = like_block(blockVectorAP - ...
                            blockVectorAY*alphaP, blockVectorAP);
                    end
                else
                    alphaP = coordBY'*mygather(full(blockVectorQC'*...
                        blockVectorP));
                    memoryMonitor = memory_track(memoryMonitor, 'alphaP', alphaP);
                    if issparse(blockVectorP) && issparse(blockVectorY) && isa(alphaP, 'double')
                        blockVectorP = like_block(blockVectorP - ...
                            blockVectorY*sparse(alphaP), blockVectorP);
                    else
                        blockVectorP = like_block(blockVectorP - ...
                            blockVectorY*alphaP, blockVectorP);
                    end
                    if issparse(blockVectorBP) && issparse(blockVectorQC) && isa(alphaP, 'double')
                        blockVectorBP = like_block(blockVectorBP - ...
                            blockVectorQC*sparse(coordBY*alphaP), blockVectorBP);
                    else
                        blockVectorBP = like_block(blockVectorBP - ...
                            blockVectorQC*(coordBY*alphaP), blockVectorBP);
                    end
                    if issparse(blockVectorAP) && issparse(blockVectorAY) && isa(alphaP, 'double')
                        blockVectorAP = like_block(blockVectorAP - ...
                            blockVectorAY*sparse(alphaP), blockVectorAP);
                    else
                        blockVectorAP = like_block(blockVectorAP - ...
                            blockVectorAY*alphaP, blockVectorAP);
                    end
                end
            end
            clear alphaP projPass
            memoryMonitor = memory_release(memoryMonitor, 'alphaP');
        end
    end
    if restart
        activePSize = 0;
    else
        activePSize = size(blockVectorP,2); %fewer than active if P was reduced
    end

    %like operatorA*X, which may differ from X in class, e.g., if operatorA
    %is single, or sparsity, e.g., if operatorA is full and X sparse; the
    %class of A*R sets the switch to explicit Gram matrices, as in SciPy
    if isnumeric(operatorA)
        blockVectorAR = like_block(mygather(operatorA*blockVectorR), ...
            blockVectorAX);
    else
        blockVectorAR = like_block(mygather(feval(operatorA,blockVectorR)), ...
            blockVectorAX);
    end
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorAR', blockVectorAR);
    
    condestGmean = mean(condestGhistory(max(1,iterationNumber-10-...
        round(log(currentBlockSize))):iterationNumber));
    
    %  restart=1;
    
    % The Raileight-Ritz method for [blockVectorX blockVectorR blockVectorP]
    activeRSize=size(blockVectorR,2); %fewer than active if R was reduced
    
    % (A*X)'*R and below (B*X)'*R, not X'*(A*R) and X'*(B*R) (as in older
    % SciPy; updated in gh-27325): the rows of X in the Gram matrices then
    % use only the A*X and B*X updated in the loop, as in gramXAX and
    % gramXAP. With the fresh A*R instead, iterations continued past
    % convergence, where [X R P] is nearly dependent, gave spurious Ritz
    % values (in the test test_non_invariant_forced_iteration_stability)
    gramXAR=mygather(full(blockVectorAX'*blockVectorR));
    gramRAR=mygather(full(blockVectorAR'*blockVectorR));
    if verbosityLevel > 0
        report_nonhermitian(gramRAR, 'gramA');
    end
    gramRAR=(gramRAR'+gramRAR)*0.5;
    memoryMonitor = memory_track(memoryMonitor, 'gramXAR', gramXAR);
    memoryMonitor = memory_track(memoryMonitor, 'gramRAR', gramRAR);
    
    normPAP = 0;
    if ~restart
        %A*P is updated by the recurrence, never recomputed, so P'*(A*P)
        %is Hermitian only while A*P stays consistent with operatorA
        %times P. Past stagnation, P is rounding noise, the two terms of
        %its update nearly cancel, and the error of A*P can grow in every
        %step until the Rayleigh-Ritz step gives Ritz values below the
        %exact ones: in forced iterations past convergence, 0 to 3 of
        %100 runs returned a wrong eigenvalue, in MATLAB and Octave, in
        %double and single, with and without operatorB. P is dropped, as
        %for an ill-conditioned gramB, once P'*(A*P) is not Hermitian
        %beyond sqrt(eps). P'*(A*P) is tested before the other Gram
        %blocks of P are made, and released with the restart, gh-27362
        gramPAP=mygather(full(blockVectorAP'*...
            blockVectorP));
        memoryMonitor = memory_track(memoryMonitor, 'gramPAP', gramPAP);
        [skewed, normPAP] = is_skewed(gramPAP);
        if skewed
            if verbosityLevel
                fprintf(['Restart on step %i as A*P drifted from ',...
                    'operatorA times P \n'],iterationNumber);
            end
            clear gramPAP
            memoryMonitor = memory_release(memoryMonitor, 'gramPAP');
            normPAP = 0;
            restart=1;
        end
    end
    
    % Explicit Gram matrices near convergence, suggested by Garrett Moran,
    % private; once explicit, always explicit, as in SciPy. The implicit Gram
    % matrices take X'*(A*X) as diag(lambda), X as B-orthonormal, and R as
    % B-orthogonal to X, so X stops improving once its residuals reach the
    % errors of that. The residuals are measured by the rows of gramXAR, as
    % the Rayleigh-Ritz method sees them, relative to the norms of lambda and
    % gramPAP, which does not depend on the scaling of operatorA, operatorB
    % and operatorT, unlike the residual norms. The Gram matrices become
    % explicit once all active columns of X have converged to sqrt(eps), or
    % one of them to eps^0.7: its residual is soon rounding noise, so that R
    % is not B-orthogonal to X, and X would be lost while other columns still
    % converge, gh-27325
    if ~explicitGramFlag
        scale = max(mygather(norm(lambda)), normPAP);
        rowNorms = sqrt(sum(abs(gramXAR(activeMask,:)).^2, 2));
        e = eps(class(gramXAR));
        explicitGramFlag = ~(max(rowNorms) > e^0.5*scale && ...
            min(rowNorms) > e^0.7*scale);
        clear scale rowNorms e
    end
    % After an inaccurate (operatorB-)orthonormalization of X, R or P, the
    % Gram matrices of the step are explicit: implicit ones would give X
    % errors that later implicit ones never correct. In single, they are
    % explicit in all steps, as the errors of implicit ones can reach
    % sqrt(eps), so X could stop improving before the switch above. The first
    % step is implicit, as in SciPy, and the next one then corrects X,
    % gh-27325
    explicitStep = explicitGramFlag || (iterationNumber > 1 && ...
        (~accurate || isa(gramXAR, 'single')));
    accurate = accurate || explicitStep; %the step also orthonormalizes X
    
    if explicitStep
        gramXAX=mygather(full(blockVectorAX'*blockVectorX));
        gramXAX=(gramXAX'+gramXAX)*0.5;
        if isempty(operatorB)
            gramXBX=mygather(full(blockVectorX'*blockVectorX));
            gramRBR=mygather(full(blockVectorR'*...
                blockVectorR));
            gramXBR=mygather(full(blockVectorX'*blockVectorR));
        else
            gramXBX=mygather(full(blockVectorBX'*blockVectorX));
            gramRBR=mygather(full(blockVectorBR'*...
                blockVectorR));
            gramXBR=mygather(full(blockVectorBX'*blockVectorR));
        end
        gramXBX=(gramXBX'+gramXBX)*0.5;
        gramRBR=(gramRBR'+gramRBR)*0.5;
        memoryMonitor = memory_track(memoryMonitor, 'gramXAX', gramXAX);
        memoryMonitor = memory_track(memoryMonitor, 'gramXBX', gramXBX);
        memoryMonitor = memory_track(memoryMonitor, 'gramRBR', gramRBR);
        memoryMonitor = memory_track(memoryMonitor, 'gramXBR', gramXBR);
        
    end
    
    
    for cond_try=1:2           %cond_try == 2 when restart
        
        if ~restart
            gramXAP=mygather(full(blockVectorAX'*blockVectorP));
            gramRAP=mygather(full(blockVectorAR'*...
                blockVectorP));
            memoryMonitor = memory_track(memoryMonitor, 'gramXAP', gramXAP);
            memoryMonitor = memory_track(memoryMonitor, 'gramRAP', gramRAP);
            gramPAP=(gramPAP'+gramPAP)*0.5;
            memoryMonitor = memory_track(memoryMonitor, 'gramPAP', gramPAP);
            
            if explicitStep
                gramA = [ gramXAX     gramXAR     gramXAP
                    gramXAR'    gramRAR     gramRAP
                    gramXAP'     gramRAP'    gramPAP ];
            else
                gramA = [ diag(lambda)  gramXAR  gramXAP
                    gramXAR'      gramRAR  gramRAP
                    gramXAP'      gramRAP'  gramPAP ];
            end
            
            memoryMonitor = memory_track(memoryMonitor, 'gramA', gramA);
            clear gramXAP  gramRAP gramPAP
            memoryMonitor = memory_release(memoryMonitor, 'gramXAP', 'gramRAP', 'gramPAP');
            
            if isempty(operatorB)
                gramXBP=mygather(full(blockVectorX'*blockVectorP));
                gramRBP=mygather(full(blockVectorR'*...
                    blockVectorP));
            else
                gramXBP=mygather(full(blockVectorBX'*blockVectorP));
                gramRBP=mygather(full(blockVectorBR'*...
                    blockVectorP));
                %or blockVectorR'*blockVectorBP;
            end
            memoryMonitor = memory_track(memoryMonitor, 'gramXBP', gramXBP);
            memoryMonitor = memory_track(memoryMonitor, 'gramRBP', gramRBP);
            
            if explicitStep
                if isempty(operatorB)
                    gramPBP=mygather(full(blockVectorP'*...
                        blockVectorP));
                else
                    gramPBP=mygather(full(blockVectorBP'*...
                        blockVectorP));
                end
                gramPBP=(gramPBP'+gramPBP)*0.5;
                memoryMonitor = memory_track(memoryMonitor, 'gramPBP', gramPBP);
                gramB = [ gramXBX  gramXBR  gramXBP
                    gramXBR' gramRBR  gramRBP
                    gramXBP' gramRBP' gramPBP ];
                clear   gramPBP
                memoryMonitor = memory_release(memoryMonitor, 'gramPBP');
            else
                gramClass = class(gramA); %as for the [X R] Gram matrix below
                gramB=[eye(blockSize,gramClass) ...
                    zeros(blockSize,activeRSize,gramClass) gramXBP
                    zeros(activeRSize,blockSize,gramClass) ...
                    eye(activeRSize,gramClass) gramRBP
                    gramXBP' gramRBP' eye(activePSize,gramClass) ];
            end
            
            memoryMonitor = memory_track(memoryMonitor, 'gramB', gramB);
            clear gramXBP  gramRBP;
            memoryMonitor = memory_release(memoryMonitor, 'gramXBP', 'gramRBP');
            
        else
            
            %P is not used: P, A*P and B*P are released, with the Gram
            %matrices of a failed step with P, before the step without P,
            %as in SciPy, also when the step started without P, gh-27362
            blockVectorP = []; blockVectorAP = []; blockVectorBP = [];
            if cond_try == 2
                clear gramA gramB cholGramB
            end
            memoryMonitor = memory_release(memoryMonitor, 'blockVectorP', ...
                'blockVectorAP', 'blockVectorBP', 'gramA', 'gramB', 'cholGramB');
            if explicitStep
                gramA = [ gramXAX   gramXAR
                    gramXAR'    gramRAR  ];
                gramB = [ gramXBX  gramXBR
                    gramXBR' gramRBR  ];  %computed R'*B*R, as in SciPy
                clear gramXAX gramXBX gramXBR gramRBR
                memoryMonitor = memory_release(memoryMonitor, 'gramXAX', 'gramXBX', ...
                    'gramXBR', 'gramRBR');
            else
                gramA = [ diag(lambda)  gramXAR
                    gramXAR'        gramRAR  ];
                gramB = eye(blockSize+activeRSize, class(gramA));
            end
            
            memoryMonitor = memory_track(memoryMonitor, 'gramA', gramA);
            memoryMonitor = memory_track(memoryMonitor, 'gramB', gramB);
            clear gramXAR gramRAR;
            memoryMonitor = memory_release(memoryMonitor, 'gramXAR', 'gramRAR');
            
        end
        
        % Why not eig(gramA,gramB) for the Rayleigh-Ritz step below: if gramB
        % is not numerically positive definite, eig in MATLAB and Octave
        % silently switches from Cholesky to QZ, even with the 'chol' flag,
        % and returns unsorted, possibly spurious eigenvalues (e.g., 1e12)
        % and eigenvectors that are not gramB-orthonormal, so X loses its
        % B-orthonormality. chol gives the failure signal that SciPy gets
        % from LAPACK sygv in eigh, and its factor is reused below, so gramB
        % is factored once. As in SciPy, a failed step is redone without P;
        % if even [X R] fails, the iterations stop below.
        % Non-finite Gram matrices, e.g., from operators returning NaN or
        % Inf, fail in the same way, since chol may not detect them
        if all(isfinite(gramA(:))) && all(isfinite(gramB(:)))
            [cholGramB, cholFlagGramB] = chol(gramB);
            memoryMonitor = memory_track(memoryMonitor, 'cholGramB', cholGramB);
        else
            cholGramB = [];
            cholFlagGramB = 1;
        end
        if cholFlagGramB ~= 0
            if restart
                break
            end
            if verbosityLevel
                fprintf(['Restart on step %i as the Gram matrix is not ',...
                    'finite or not positive definite \n'],iterationNumber);
            end
            restart=1;
            continue
        end

        %cond(gramB) is capped at 1/eps, so that a singular gramB, with
        %cond(gramB) = Inf, cannot make condestGmean infinite afterwards
        condestG = min(log10(cond(gramB)), -log10(eps(class(gramB))))+1;
        %the thresholds 2 = 1+1 and 8 = 1+7 for double are scaled to the
        %precision of gramB, e.g., to 1+0.44 and 1+7*0.44 for single
        condScale = log10(eps(class(gramB)))/log10(eps);
        if (condestG/condestGmean > 2 && condestG > 1+condScale) || ...
                condestG > 1+7*condScale
            %black magic - need to guess the restart
            if verbosityLevel
                fprintf('Restart on step %i as condestG %5.4e \n',...
                    iterationNumber,condestG);
            end
            if cond_try == 1 && ~restart
                restart=1; %steepest descent restart for stability
            else
                warning('BLOPEX:lobpcg:IllConditioning',...
                    'Gramm matrix ill-conditioned: results unpredictable');
                break %[X R] Gram matrices already built; inputs cleared
            end
        else
            break
        end
        
    end
    
    %The blocks of gramA and gramB are not used anymore, gh-27362, nor gramB
    %itself after cond(gramB): Rayleigh-Ritz uses its factor cholGramB
    clear gramB
    if ~restart %already cleared in the restart branch; clearing non-variables is slow in MATLAB
        clear gramXAR gramRAR
        if explicitStep
            clear gramXAX gramXBX gramXBR gramRBR
        end
    end
    memoryMonitor = memory_release(memoryMonitor, 'gramXAX', 'gramXAR', ...
        'gramRAR', 'gramXBX', 'gramXBR', 'gramRBR', 'gramB');
    if cholFlagGramB ~= 0
        warning('BLOPEX:lobpcg:GramNotPositiveDefinite',...
            ['The Gram matrices of [X R] are not finite or not positive ',...
            'definite, or/and operatorB is not positive definite; ',...
            'iterations stop.']);
        break
    end
    
    % Not eig(gramA,gramB), which would factor gramB again and could switch
    % to QZ (see the chol call above): the Ritz pairs come from the factor,
    % as in eigh in SciPy (scipy/sparse/linalg/_eigen/lobpcg/lobpcg.py on
    % main, lines 881-913), with ascending lambda and gramB-orthonormal coordX
    % The transform is done here, over gramA, so that gramA is not held twice
    % during eig, untransformed here and transformed in rayleigh_ritz, gh-27362
    gramA = (cholGramB'\gramA)/cholGramB;
    gramA = (gramA+gramA')*0.5;
    memoryMonitor = memory_track(memoryMonitor, 'gramA', gramA);
    [coordX,lambda,memoryMonitor]=rayleigh_ritz(gramA,cholGramB,blockSize,...
        memoryMonitor,true);
    memoryMonitor = memory_track(memoryMonitor, 'coordX', coordX);
    
    clear gramA cholGramB
    memoryMonitor = memory_release(memoryMonitor, 'gramA', 'cholGramB');
    
    if issparse(blockVectorX)
        coordX=sparse(coordX);
        memoryMonitor = memory_track(memoryMonitor, 'coordX', coordX);
    end
    
    %R and P, then A*R and A*P, then B*R and B*P are released once used, as
    %in SciPy, each block reported where it is made or released, gh-27362
    coordR = coordX(blockSize+1:blockSize+activeRSize,:);
    if ~restart
        coordP = coordX(blockSize+activeRSize+1:blockSize+activeRSize+activePSize,:);
        %Overwrite R and P (then A*R and A*P, B*R and B*P) with their parts
        %before adding these: the old blocks are then freed first, whereas
        %in R + P*coordP GNU Octave holds the old P, the product and the
        %sum, one block more; MATLAB adds in place either way, gh-27362
        blockVectorR = blockVectorR*coordR;
        blockVectorP = blockVectorP*coordP;
        blockVectorP = blockVectorP + blockVectorR;
        blockVectorR = [];
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorP', blockVectorP);
        memoryMonitor = memory_release(memoryMonitor, 'blockVectorR');
        blockVectorAR = blockVectorAR*coordR;
        blockVectorAP = blockVectorAP*coordP;
        blockVectorAP = blockVectorAP + blockVectorAR;
        blockVectorAR = [];
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorAP', blockVectorAP);
        memoryMonitor = memory_release(memoryMonitor, 'blockVectorAR');
        if ~isempty(operatorB)
            blockVectorBR = blockVectorBR*coordR;
            blockVectorBP = blockVectorBP*coordP;
            blockVectorBP = blockVectorBP + blockVectorBR;
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorBP', blockVectorBP);
        end
        blockVectorBR = [];
        memoryMonitor = memory_release(memoryMonitor, 'blockVectorBR');
    else %use block steepest descent
        blockVectorP = blockVectorR*coordR;
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorP', blockVectorP);
        blockVectorR = [];
        memoryMonitor = memory_release(memoryMonitor, 'blockVectorR');
        blockVectorAP = blockVectorAR*coordR;
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorAP', blockVectorAP);
        blockVectorAR = [];
        memoryMonitor = memory_release(memoryMonitor, 'blockVectorAR');
        if ~isempty(operatorB)
            blockVectorBP = blockVectorBR*coordR;
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorBP', blockVectorBP);
        end
        blockVectorBR = [];
        memoryMonitor = memory_release(memoryMonitor, 'blockVectorBR');
    end
    clear coordR
    if ~restart
        clear coordP
    end
    blockVectorX = blockVectorX*coordX(1:blockSize,:) + blockVectorP;
    blockVectorAX = blockVectorAX*coordX(1:blockSize,:) + blockVectorAP;
    if ~isempty(operatorB)
        blockVectorBX = blockVectorBX*coordX(1:blockSize,:) + blockVectorBP;
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorBX', blockVectorBX);
    end
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorAX', blockVectorAX);
    clear coordX
    memoryMonitor = memory_release(memoryMonitor, 'coordX');
    axFresh = false; %A*X and B*X are now updated by the recurrence
    if hasConstraints
        for projPass = 1:2
            if isempty(operatorB)
                alphaX = mygather(blockVectorQC'*blockVectorX);
                if issparse(blockVectorX) && issparse(blockVectorQC) && isa(alphaX, 'double')
                    blockVectorX = blockVectorX - blockVectorQC*sparse(alphaX);
                else
                    blockVectorX = blockVectorX - blockVectorQC*alphaX;
                end
                if issparse(blockVectorAX) && issparse(blockVectorAY) && isa(alphaX, 'double')
                    blockVectorAX = blockVectorAX - blockVectorAY*sparse(alphaX);
                else
                    blockVectorAX = blockVectorAX - blockVectorAY*alphaX;
                end
            else
                alphaX = coordBY'*mygather(full(blockVectorQC'*blockVectorX));
                if issparse(blockVectorX) && issparse(blockVectorY) && isa(alphaX, 'double')
                    blockVectorX = blockVectorX - blockVectorY*sparse(alphaX);
                else
                    blockVectorX = blockVectorX - blockVectorY*alphaX;
                end
                if issparse(blockVectorBX) && issparse(blockVectorQC) && isa(alphaX, 'double')
                    blockVectorBX = blockVectorBX - blockVectorQC*sparse(coordBY*alphaX);
                else
                    blockVectorBX = blockVectorBX - blockVectorQC*(coordBY*alphaX);
                end
                if issparse(blockVectorAX) && issparse(blockVectorAY) && isa(alphaX, 'double')
                    blockVectorAX = blockVectorAX - blockVectorAY*sparse(alphaX);
                else
                    blockVectorAX = blockVectorAX - blockVectorAY*alphaX;
                end
            end
            memoryMonitor = memory_track(memoryMonitor, 'alphaX', alphaX);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorAX', blockVectorAX);
            if ~isempty(operatorB)
                memoryMonitor = memory_track(memoryMonitor, 'blockVectorBX', blockVectorBX);
            end
        end
        clear alphaX projPass
        memoryMonitor = memory_release(memoryMonitor, 'alphaX');
    end
    %%end RR
    
    lambdaHistory(1:blockSize,iterationNumber+1) = mygather(lambda);
    condestGhistory(iterationNumber+1) = mygather(condestG);
    
    if verbosityLevel
        fprintf('Iteration %i current block size %i \n',...
            iterationNumber,currentBlockSize);
        fprintf('Eigenvalues lambda %17.16e \n',mygather(lambda));
        fprintf('Residual Norms %e \n',mygather(residualNorms'));
    end
end
%The main step of the method was the CG cycle: end
%Release what only the iterations use, gh-27362
clear blockVectorR blockVectorAR blockVectorBR blockVectorP blockVectorAP
clear blockVectorBP gramRBR cholRBR gramA cholGramB coordX
clear blockVectorAY blockVectorTQC gramYT
memoryMonitor = memory_release(memoryMonitor, 'blockVectorR', 'blockVectorAR', ...
    'blockVectorBR', 'blockVectorP', 'blockVectorAP', 'blockVectorBP', ...
    'gramRBR', 'cholRBR', 'gramA', 'cholGramB', 'coordX', ...
    'blockVectorAY', 'blockVectorTQC', 'gramYT');
if ~isempty(memoryMonitor)
    memoryMonitor.stage = 'postprocessing';
end
%Postprocessing
%The last iterate is postprocessed, not the one with the smallest mean
%residual norm, as SciPy does (lobpcg.py on main, lines 702-707, 989-993
%and 1009, ending its histories there too). The residual norms in the
%loop use A*X updated by the recurrence, so near convergence they fall far
%below the attainable eps*norm(A), e.g., to 1e-17 for the 3-D Laplacian,
%and do not tell which iterate is the most accurate: with tol = 0 (grid
%20x21x22, blockSize 4, double and single, with and without
%preconditioning), the true residual norms of the best iterate were at
%most 2.3 times smaller than those of the last one, and those of SciPy's
%choice at most 1.7 times; not worth one more n-by-blockSize array and
%returning an earlier iterate.
%Making sure blockVectorX satisfies the blockVectorY constraints before final RR
if hasConstraints
    for projPass = 1:2
        if isempty(operatorB)
            projCoeffX = mygather(blockVectorQC'*blockVectorX);
            if issparse(blockVectorX) && issparse(blockVectorQC) && isa(projCoeffX, 'double')
                blockVectorX = blockVectorX - blockVectorQC*sparse(projCoeffX);
            else
                blockVectorX = blockVectorX - blockVectorQC*projCoeffX;
            end
            memoryMonitor = memory_track(memoryMonitor, 'projCoeffX', projCoeffX);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
        else
            projCoeffX = coordBY'*mygather(full(blockVectorQC'*blockVectorX));
            if issparse(blockVectorX) && issparse(blockVectorY) && isa(projCoeffX, 'double')
                blockVectorX = blockVectorX - blockVectorY*sparse(projCoeffX);
            else
                blockVectorX = blockVectorX - blockVectorY*projCoeffX;
            end
            memoryMonitor = memory_track(memoryMonitor, 'projCoeffX', projCoeffX);
            memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
        end
    end
    clear projCoeffX projPass
    memoryMonitor = memory_release(memoryMonitor, 'projCoeffX');
end
%Making sure blockVectorX's are "exactly" othonormalized by final "exact" RR
if isempty(operatorB)
    gramXBX=mygather(full(blockVectorX'*blockVectorX));
else
    if isnumeric(operatorB)
        blockVectorBX = mygather(operatorB*blockVectorX);
    else
        blockVectorBX = mygather(feval(operatorB,blockVectorX));
    end
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorBX', blockVectorBX);
    gramXBX = mygather(full(blockVectorX'*blockVectorBX));
    if verbosityLevel > 0
        report_nonhermitian(gramXBX, 'gramB');
    end
end
gramXBX=(gramXBX'+gramXBX)*0.5;
memoryMonitor = memory_track(memoryMonitor, 'gramXBX', gramXBX);
if isnumeric(operatorA)
    blockVectorAX = mygather(operatorA*blockVectorX);
else
    blockVectorAX = mygather(feval(operatorA,blockVectorX));
end
memoryMonitor = memory_track(memoryMonitor, 'blockVectorAX', blockVectorAX);
gramXAX = mygather(full(blockVectorX'*blockVectorAX));
if verbosityLevel > 0
    report_nonhermitian(gramXAX, 'gramA');
end
gramXAX = (gramXAX + gramXAX')*0.5;
memoryMonitor = memory_track(memoryMonitor, 'gramXAX', gramXAX);
%Raileigh-Ritz for blockVectorX, which is already operatorB-orthonormal.
%Not eig(gramXAX,gramXBX): it would silently switch to QZ if X'*B*X were
%not positive definite (see the chol call in the loop); the step is then
%skipped with a warning instead, as for non-finite Gram matrices, and
%otherwise uses the Cholesky factor
finalRayleighRitz = all(isfinite(gramXAX(:))) && all(isfinite(gramXBX(:)));
if finalRayleighRitz
    [cholGramB, cholFlagGramB] = chol(gramXBX);
    memoryMonitor = memory_track(memoryMonitor, 'cholGramB', cholGramB);
    finalRayleighRitz = cholFlagGramB == 0;
end
if finalRayleighRitz
    [coordX,lambda,memoryMonitor]=rayleigh_ritz(gramXAX,cholGramB,blockSize,...
        memoryMonitor);
else
    warning('BLOPEX:lobpcg:GramNotPositiveDefinite',...
        ['The final Gram matrices are not finite or ',...
        'blockVectorX''*operatorB*blockVectorX is not positive definite; ',...
        'the final Rayleigh-Ritz step is skipped.']);
    coordX=eye(blockSize);
end
memoryMonitor = memory_track(memoryMonitor, 'coordX', coordX);
clear cholGramB cholFlagGramB
memoryMonitor = memory_release(memoryMonitor, 'cholGramB');
if issparse(blockVectorX)
    coordX=sparse(coordX);
    memoryMonitor = memory_track(memoryMonitor, 'coordX', coordX);
end
blockVectorX  =   blockVectorX*coordX;
blockVectorAX  =  blockVectorAX*coordX;
if ~isempty(operatorB)
    blockVectorBX  =  blockVectorBX*coordX;
    memoryMonitor = memory_track(memoryMonitor, 'blockVectorBX', blockVectorBX);
end
memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
memoryMonitor = memory_track(memoryMonitor, 'blockVectorAX', blockVectorAX);
%The final Rayleigh-Ritz matrices are not used anymore, gh-27362
clear coordX gramXAX gramXBX
memoryMonitor = memory_release(memoryMonitor, 'coordX', 'gramXAX', 'gramXBX');
%Computing all residuals
if isempty(operatorB)
    %     if blockSize > 1
    % 
    %             blockVectorX*spdiags(lambda,0,blockSize,blockSize);
    %     else
    %         blockVectorR = blockVectorAX - blockVectorX*lambda;
    %     end
    blockVectorR = blockVectorAX - ...
        bsxfun(@times,blockVectorX,lambda');
else
    %     if blockSize > 1
    %         blockVectorR=blockVectorAX - ...
    %             blockVectorBX*spdiags(lambda,0,blockSize,blockSize);
    %     else
    %         blockVectorR = blockVectorAX - blockVectorBX*lambda;
    %     end
    blockVectorR = blockVectorAX - ...
        bsxfun(@times,blockVectorBX,lambda');
end
memoryMonitor = memory_track(memoryMonitor, 'blockVectorR', blockVectorR);
if hasConstraints
    for projPass = 1:2
        projCoeffR = mygather(blockVectorQC'*blockVectorR);
        if issparse(blockVectorR) && issparse(blockVectorQC) && isa(projCoeffR, 'double')
            blockVectorR = blockVectorR - blockVectorQC*sparse(projCoeffR);
        else
            blockVectorR = blockVectorR - blockVectorQC*projCoeffR;
        end
        memoryMonitor = memory_track(memoryMonitor, 'projCoeffR', projCoeffR);
        memoryMonitor = memory_track(memoryMonitor, 'blockVectorR', blockVectorR);
    end
    clear projCoeffR projPass
    memoryMonitor = memory_release(memoryMonitor, 'projCoeffR');
end
residualNorms=mygather(full(sqrt(sum(conj(blockVectorR).*blockVectorR)')));
%As SciPy warns then, the returned eigenpairs fail if any of their
%residual norms exceeds the tolerance (or is NaN), even if the iterations
%converged, or if the final Rayleigh-Ritz step is skipped
failureFlag = double(~finalRayleighRitz || ...
    ~all(residualNorms <= residualTolerance));
%The histories end with the final postprocessing step, as in SciPy
lambdaHistory(1:blockSize,iterationNumber+1) = mygather(lambda);
residualNormsHistory(1:blockSize,iterationNumber+1) = ...
    mygather(residualNorms);
if verbosityLevel
    fprintf('Final Eigenvalues lambda %17.16e \n',mygather(lambda));
    fprintf('Final Residual Norms %e \n',mygather(residualNorms'));
end
if verbosityLevel == 2
    whos
    %Existing figures are redrawn without being shown, so hidden ones stay
    %hidden, see select_figure
    select_figure(491);
    semilogy(1:iterationNumber+1,...
        abs(residualNormsHistory(1:blockSize,1:iterationNumber+1))');
    title('Residuals for Different Eigenpairs','fontsize',16);
    ylabel('Euclidean norm of residuals','fontsize',16);
    xlabel('Iteration number','fontsize',16);
    %axis tight;
    %axis([0 maxIterations+1 1e-15 1e3])
    set(gca,'FontSize',14);
    select_figure(492);
    semilogy(1:iterationNumber,abs((lambdaHistory(1:blockSize,1:iterationNumber)-...
        repmat(mygather(lambda),1,iterationNumber)))');
    title('Eigenvalue errors for Different Eigenpairs','fontsize',16);
    ylabel('Estimated eigenvalue errors','fontsize',16);
    xlabel('Iteration number','fontsize',16);
    %axis tight;
    %axis([0 maxIterations+1 1e-15 1e3])
    set(gca,'FontSize',14);
    drawnow;
end
%Only blockVectorX is returned, gh-27362
clear blockVectorR blockVectorAX blockVectorBX blockVectorQC blockVectorY coordBY
memoryMonitor = memory_release(memoryMonitor, 'blockVectorR', 'blockVectorAX', ...
    'blockVectorBX', 'blockVectorQC', 'blockVectorY', 'coordBY');
memory_close(memoryMonitor);
varargout(1)={failureFlag};
varargout(2)={lambdaHistory(1:blockSize,1:iterationNumber+1)};
varargout(3)={residualNormsHistory(1:blockSize,1:iterationNumber+1)};
end

function report_nonhermitian(M, name)
%REPORT_NONHERMITIAN Warn if M is not Hermitian within 10*eps in the 1-norm,
%as in SciPy's _report_nonhermitian. Skips non-finite entries so finite-value
%checks handle them cleanly.
if isempty(M) || ~all(isfinite(M(:)))
    return
end
M = full(M);
nmd = norm(M - M', 1);
tol = 10 * eps(class(M));
tol = max(tol, tol * norm(M, 1));
if nmd > tol
    warning('BLOPEX:lobpcg:NonHermitianGram', ...
        ['Matrix %s of class %s is not Hermitian: ', ...
         'norm(M - M'', 1) = %.3e exceeds %.3e.'], ...
        name, class(M), nmd, tol);
end
end

function [blockVectorX, lambda, failureFlag, lambdaHistory, ...
    residualNormsHistory, memoryMonitor] = solve_small_dense( ...
    blockVectorX, operatorA, operatorB, hasConstraints, ...
    blockVectorQC, sizeY, residualTolerance, verbosityLevel, ...
    mygather, memoryMonitor)
%SOLVE_SMALL_DENSE Dense fallback when n - sizeY < 5*blockSize, as in SciPy,
%supporting standard, generalized, and (non-)invariant constrained problems.
[n, blockSize] = size(blockVectorX);
warning('BLOPEX:lobpcg:SmallProblemDenseFallback', ...
    ['The problem size %d minus the constraints size %d is too small ', ...
     'relative to the block size %d. Using a dense eigensolver instead ', ...
     'of LOBPCG iterations.'], n, sizeY, blockSize);
probeEye = eye(n, class(blockVectorX));
if isnumeric(operatorA)
    if ndims(operatorA) ~= 2 || size(operatorA, 1) ~= n || ...
            size(operatorA, 2) ~= n
        error('BLOPEX:lobpcg:InvalidOperatorSize', ...
            'operatorA must have size [%d, %d], received [%d, %d].', ...
            n, n, size(operatorA, 1), size(operatorA, 2));
    end
    denseA = full(mygather(operatorA));
    if isa(blockVectorX, 'single') && isa(denseA, 'double')
        denseA = single(denseA);
    end
else
    denseA = full(mygather(feval(operatorA, probeEye)));
    check_output_size(denseA, [n, n], 'operatorA');
end
if isempty(operatorB)
    denseB = [];
else
    if isnumeric(operatorB)
        if ndims(operatorB) ~= 2 || size(operatorB, 1) ~= n || ...
                size(operatorB, 2) ~= n
            error('BLOPEX:lobpcg:InvalidOperatorSize', ...
                'operatorB must have size [%d, %d], received [%d, %d].', ...
                n, n, size(operatorB, 1), size(operatorB, 2));
        end
        denseB = full(mygather(operatorB));
        if isa(blockVectorX, 'single') && isa(denseB, 'double')
            denseB = single(denseB);
        end
    else
        denseB = full(mygather(feval(operatorB, probeEye)));
        check_output_size(denseB, [n, n], 'operatorB');
    end
    if isa(denseA, 'single') && isa(denseB, 'double')
        denseB = single(denseB);
    elseif isa(denseB, 'single') && isa(denseA, 'double')
        denseA = single(denseA);
    end
end
if verbosityLevel > 0
    report_nonhermitian(denseA, 'gramA');
    if ~isempty(denseB)
        report_nonhermitian(denseB, 'gramB');
    end
end
if ~all(isfinite(denseA(:))) || (~isempty(denseB) && ~all(isfinite(denseB(:))))
    error('BLOPEX:lobpcg:InitialGramNotFinite', ...
        'Dense operator matrix is not finite.');
end
denseA = (denseA + denseA') * 0.5;
if ~isempty(denseB)
    denseB = (denseB + denseB') * 0.5;
end
if hasConstraints
    [qFull, ~] = qr(double(full(blockVectorQC)));
    basisZ = qFull(:, sizeY + 1:n);
    if isa(denseA, 'single')
        basisZ = single(basisZ);
    end
    reducedA = basisZ' * denseA * basisZ;
    reducedA = (reducedA + reducedA') * 0.5;
    if isempty(denseB)
        [eigVecs, eigVals] = eig(reducedA);
        [lambda, order] = sort(real(diag(eigVals)));
        lambda = lambda(1:blockSize);
        vectors = basisZ * eigVecs(:, order(1:blockSize));
    else
        reducedB = basisZ' * denseB * basisZ;
        reducedB = (reducedB + reducedB') * 0.5;
        [cholBr, flagBr] = chol(reducedB);
        if flagBr ~= 0
            error('BLOPEX:lobpcg:InitialNotFullRank', ...
                'operatorB is not positive definite on the constrained subspace.');
        end
        scaledA = (cholBr' \ reducedA) / cholBr;
        scaledA = (scaledA + scaledA') * 0.5;
        [eigVecs, eigVals] = eig(scaledA);
        [lambda, order] = sort(real(diag(eigVals)));
        lambda = lambda(1:blockSize);
        vectors = basisZ * (cholBr \ eigVecs(:, order(1:blockSize)));
    end
else
    if isempty(denseB)
        [eigVecs, eigVals] = eig(denseA);
        [lambda, order] = sort(real(diag(eigVals)));
        lambda = lambda(1:blockSize);
        vectors = eigVecs(:, order(1:blockSize));
    else
        [cholB, flagB] = chol(denseB);
        if flagB ~= 0
            error('BLOPEX:lobpcg:InitialNotFullRank', ...
                'operatorB is not positive definite.');
        end
        scaledA = (cholB' \ denseA) / cholB;
        scaledA = (scaledA + scaledA') * 0.5;
        [eigVecs, eigVals] = eig(scaledA);
        [lambda, order] = sort(real(diag(eigVals)));
        lambda = lambda(1:blockSize);
        vectors = cholB \ eigVecs(:, order(1:blockSize));
    end
end
if isempty(denseB)
    res = denseA * vectors - bsxfun(@times, vectors, lambda');
else
    res = denseA * vectors - bsxfun(@times, denseB * vectors, lambda');
end
if hasConstraints
    qcFull = full(blockVectorQC);
    if isa(res, 'single') && isa(qcFull, 'double')
        qcFull = single(qcFull);
    end
    for projPass = 1:2
        res = res - qcFull * (qcFull' * res);
    end
end
residualNorms = full(sqrt(sum(conj(res) .* res, 1)'));
failureFlag = double(~all(isfinite(residualNorms)) || ...
    ~all(residualNorms <= residualTolerance));
if issparse(blockVectorX) && isa(vectors, 'double')
    blockVectorX = sparse(vectors);
else
    blockVectorX = vectors;
end
memoryMonitor = memory_track(memoryMonitor, 'blockVectorX', blockVectorX);
lambdaHistory = mygather(lambda);
residualNormsHistory = mygather(residualNorms);
if verbosityLevel
    fprintf('Final Eigenvalues lambda %17.16e \n', mygather(lambda));
    fprintf('Final Residual Norms %e \n', mygather(residualNorms'));
end
end

function [skewed, normGram] = is_skewed(gram)
%IS_SKEWED True if the Gram matrix gram of a Hermitian operator is not
%Hermitian beyond sqrt(eps), relative to the norm of its Hermitian part;
%also returns the norm of gram; both in the Frobenius norm, which does not
%overflow or underflow, unlike its square, gh-27325. As
%norm(gram+gram','fro')^2 equals
%4*norm(gram,'fro')^2-norm(gram-gram','fro')^2, this needs only one
%temporary and two norms, the cheapest test in MATLAB and Octave.
e = eps(class(gram));
normGram = norm(gram,'fro');
skewed = norm(gram-gram','fro')*sqrt(1+e) > 2*sqrt(e)*normGram;
end

function r = factor_rcond(cholFactor)
%FACTOR_RCOND Reciprocal 1-norm condition number by rcond of the Cholesky
%factor of a Gram matrix with its columns scaled to unit norm, i.e., of the
%factor of the Gram matrix with unit diagonal; 0 if it cannot be computed,
%gh-27325 (SciPy's _factor_rcond). The orthonormalization of a block by the
%factor is invariant to the scaling of its columns, and loses about eps/r^2
%of orthogonality. At r <= eps^(1/4), that is sqrt(eps) or more, too much
%for the implicit Gram matrices. At r <= eps^(1/3), that is eps^(1/3) or
%more, and the columns count as numerically dependent: Cholesky can pass on
%a numerically singular Gram matrix, and the triangular solve then turns
%rounding errors into new directions, as when the iterations run out of
%space. rcond factors the matrix again, O(m^3) for m columns, still little
%next to eig in rayleigh_ritz; normest1 would change the random number
%stream, and the second output of linsolve is no condition estimate.
cholFactor = full(cholFactor);
d = sqrt(sum(abs(cholFactor).^2, 1));
if ~all(isfinite(d)) || any(d == 0)
    r = 0;
else
    r = rcond(bsxfun(@rdivide, cholFactor, d));
end
end

function invU = invert_cholesky(U)
%INVERT_CHOLESKY Inverse of a well-conditioned upper-triangular Cholesky
%factor U, computed via its column-scaled factor U*D^-1 so diagonal scaling
%cannot trigger badly-scaled warnings; multiplying V*invU avoids the
%transposes of V/U and lowers temporary memory in MATLAB and GNU Octave,
%gh-27362.
U = full(U);
d = sqrt(sum(abs(U).^2, 1));
invU = bsxfun(@rdivide, ...
    bsxfun(@rdivide, U, d) \ eye(size(U), class(U)), d.');
end

function [V, BV, AV, monitor] = b_orthonormalize_reduce(gram, V, BV, AV, ...
    X, BX, QC, Y, coordBY, AY, checkHermitian, mygather, monitor)
%B_ORTHONORMALIZE_REDUCE B-orthonormalize the numerically independent part
%of V, whose B-orthonormalization by Cholesky failed, given gram = V'*B*V,
%gh-27325 (SciPy's _b_orthonormalize_reduce). With D the B-norms of the
%columns of V, and w and Q the eigenvalues and eigenvectors of
%D^-1*gram*D^-1, the columns of V*T, with T = D^-1*Q*w^(-1/2) for w above
%eps times the largest, are B-orthonormal up to rounding errors, which T
%amplifies by up to eps^(-1/2). A column of V*T that was mostly rounding
%errors is dropped too: one whose squared B-norm, times its w, is at most
%eps times the largest w. V*T is then projected onto the constraints, if
%QC is not empty (with Y and coordBY if operatorB is given), as T amplifies
%the rounding errors in their span too, B-orthogonalized against X, if not
%empty, and B-orthonormalized by Cholesky, checked as in the loop; if that
%fails, the reduction is repeated once. BV (empty without operatorB) and
%AV (if not empty, then with AY) are transformed alike. With
%checkHermitian, V is dropped if V'*B*V is not Hermitian after T, which
%amplifies the drift of a B*V updated by the recurrence. Returns V, BV and
%AV with fewer columns, or empty if no column is left. No QR. monitor
%reports the blocks made here, see memory_track, gh-27362.
hasB = ~isempty(BV);
e = eps(class(gram));
for attempt = 1:2
    %full, as the Gram matrix of a sparse V is sparse, and MATLAB's eig
    %gives no eigenvectors of a sparse matrix
    gram = full(gram + gram')*0.5;
    monitor = memory_track(monitor, 'reduction gram', gram);
    d = real(diag(gram));
    %positive B-norms only: a negative diagonal entry, from an indefinite
    %operatorB or a drifted B*V, gives no direction
    ok = isfinite(d) & d > 0;
    d(~ok) = 1;
    d = sqrt(d);
    gram = gram ./ (d*d');
    monitor = memory_track(monitor, 'reduction gram', gram);
    gram(~ok, :) = 0;
    gram(:, ~ok) = 0;
    if ~any(ok) || ~all(isfinite(gram(:)))
        break
    end
    [Q, w] = eig(gram); %gram is exactly Hermitian here
    [w, order] = sort(real(diag(w)));
    Q = Q(:, order);
    monitor = memory_track(monitor, 'reduction Q', Q);
    keep = w > e*w(end);
    if ~(w(end) > 0) || ~any(keep)
        break
    end
    T = bsxfun(@rdivide, bsxfun(@rdivide, Q(:, keep), sqrt(w(keep))'), d);
    monitor = memory_track(monitor, 'reduction T', T);
    V = V*T;
    if hasB
        BV = BV*T;
    end
    if ~isempty(AV)
        AV = AV*T;
    end
    monitor = memory_track(monitor, 'reduction V', V);
    monitor = memory_track(monitor, 'reduction B V', BV);
    monitor = memory_track(monitor, 'reduction A V', AV);
    if ~isempty(QC)
        if hasB
            alpha = coordBY'*mygather(full(QC'*V));
            V = V - Y*alpha;
            BV = BV - QC*(coordBY*alpha);
        else
            alpha = mygather(full(QC'*V));
            V = V - QC*alpha;
        end
        if ~isempty(AV)
            AV = AV - AY*alpha;
        end
        monitor = memory_track(monitor, 'reduction alpha', alpha);
        monitor = memory_track(monitor, 'reduction V', V);
        monitor = memory_track(monitor, 'reduction B V', BV);
        monitor = memory_track(monitor, 'reduction A V', AV);
    end
    if ~isempty(X)
        if hasB
            coef = mygather(full(BX'*V));
            V = V - X*coef;
            BV = BV - BX*coef;
            monitor = memory_track(monitor, 'reduction coef', coef);
        else
            V = V - X*mygather(full(X'*V));
        end
        monitor = memory_track(monitor, 'reduction V', V);
        monitor = memory_track(monitor, 'reduction B V', BV);
    end
    if hasB
        gram = mygather(full(V'*BV));
    else
        gram = mygather(full(V'*V));
    end
    monitor = memory_track(monitor, 'reduction gram', gram);
    if checkHermitian && is_skewed(gram)
        break
    end
    good = w(keep).*real(diag(gram)) > e*w(end);
    if ~any(good)
        break
    end
    if ~all(good)
        V = V(:, good);
        if hasB
            BV = BV(:, good);
        end
        if ~isempty(AV)
            AV = AV(:, good);
        end
        gram = gram(good, good);
        monitor = memory_track(monitor, 'reduction V', V);
        monitor = memory_track(monitor, 'reduction B V', BV);
        monitor = memory_track(monitor, 'reduction A V', AV);
        monitor = memory_track(monitor, 'reduction gram', gram);
    end
    [U, cholFlag] = chol((gram + gram')*0.5);
    monitor = memory_track(monitor, 'reduction U', U);
    if cholFlag == 0 && factor_rcond(U) > eps(class(U))^(1/3)
        U = invert_cholesky(U);
        V = V*U;
        if hasB
            BV = BV*U;
        end
        if ~isempty(AV)
            AV = AV*U;
        end
        %V, BV and AV are returned, and registered again by the caller
        monitor = memory_release(monitor, 'reduction gram', 'reduction Q', ...
            'reduction T', 'reduction V', 'reduction B V', 'reduction A V', ...
            'reduction alpha', 'reduction coef', 'reduction U');
        return
    end
    %repeat the reduction, with gram for the new V
end
V = V(:, []);
BV = BV(:, []);
AV = AV(:, []);
monitor = memory_release(monitor, 'reduction gram', 'reduction Q', ...
    'reduction T', 'reduction V', 'reduction B V', 'reduction A V', ...
    'reduction alpha', 'reduction coef', 'reduction U');
end

function [coord,lambda,monitor] = rayleigh_ritz(gramA,cholB,count,monitor,transformed)
%RAYLEIGH_RITZ The count smallest eigenpairs of gramA*coord =
%gramB*coord*diag(lambda) from the Cholesky factor cholB of gramB =
%cholB'*cholB, computed as LAPACK sygv does: lambda is ascending and
%coord'*gramB*coord = I. Not eig(gramA,gramB): it would factor gramB again,
%does not promise ascending eigenvalues, and if gramB is not positive
%definite it silently switches to QZ, even with the 'chol' flag. With
%transformed true, gramA is already (cholB'\gramA)/cholB, symmetrized, as
%the main loop computes it over its own gramA, so as not to hold the matrix
%twice during eig, gh-27362. monitor reports the blocks made here, see
%memory_track, gh-27362.
if nargin < 5 || ~transformed
    gramA = (cholB'\gramA)/cholB;
    gramA = (gramA+gramA')*0.5;
    monitor = memory_track(monitor, 'Rayleigh-Ritz matrix', gramA);
end
[coord,gramA] = eig(gramA);
monitor = memory_track(monitor, 'Rayleigh-Ritz eigenvectors', coord);
monitor = memory_track(monitor, 'Rayleigh-Ritz matrix', gramA);
[lambda,order] = sort(real(diag(gramA)));
lambda = lambda(1:count);
coord = cholB\coord(:,order(1:count));
%coord is returned, and registered by the caller
monitor = memory_release(monitor, 'Rayleigh-Ritz matrix', ...
    'Rayleigh-Ritz eigenvectors');
end

function V = like_block(V, template)
%LIKE_BLOCK V with the class, sparsity and complexity that an assignment into
%the columns of template gives it: lobpcg.m keeps only the active columns of
%R, A*R, B*R, P, A*P and B*P, as SciPy does, with the types of their former
%full-width blocks, gh-27362
if issparse(template)
    if ~issparse(V)
        V = sparse(double(V));
    end
else
    if issparse(V)
        V = full(V);
    end
    if isfloat(V) && isfloat(template) && ~strcmp(class(V), class(template))
        V = cast(V, class(template));
    end
end
if ~isreal(template) && isreal(V)
    if issparse(V)
        V = sparse(complex(full(V)));
    else
        V = complex(V);
    end
end
end

function W = active_columns(V, mask)
%ACTIVE_COLUMNS V(:,mask), or V itself, without a copy, if all its columns
%are active and V is not sparse, gh-27362
if all(mask) && ~issparse(V)
    W = V;
else
    W = V(:,mask);
end
end

function monitor = memory_track(monitor, name, value)
%MEMORY_TRACK With verbosityLevel = 2, register value, an n-by-blockSize or
%small block made by lobpcg, under name, and report it with the numbers and
%memory of the blocks still referenced, gh-27362 (as SciPy's
%_MemoryMonitor). A block registered under the same name is reported
%released, as value replaces it. MATLAB and GNU Octave have no finalizers,
%so lobpcg reports each release with memory_release where it clears an
%array: the counts are per variable, so arrays shared by copy-on-write
%count separately, and temporaries inside an expression are not reported.
%Vectors and scalars, other than n-by-1 blocks, are not counted. Without
%monitoring, monitor is empty, and this returns at once.
if isempty(monitor) || isempty(value) || ~(isnumeric(value) || islogical(value))
    return
end
[rows, cols] = size(value);
if rows ~= monitor.n && (rows < 2 || cols < 2)
    return
end
monitor = memory_release(monitor, name);
info = whos('value');
monitor.names{end + 1} = name;
monitor.sizes(end + 1, :) = [rows, cols];
monitor.bytes(end + 1, 1) = info.bytes;
memory_report(monitor, '+', name, rows, cols);
end

function monitor = memory_release(monitor, varargin)
%MEMORY_RELEASE Report the release of the blocks registered under the names
%given, gh-27362; names that are not registered are ignored.
if isempty(monitor)
    return
end
for i = 1:numel(varargin)
    index = find(strcmp(monitor.names, varargin{i}), 1);
    if ~isempty(index)
        rows = monitor.sizes(index, 1);
        cols = monitor.sizes(index, 2);
        monitor.names(index) = [];
        monitor.sizes(index, :) = [];
        monitor.bytes(index) = [];
        memory_report(monitor, '-', varargin{i}, rows, cols);
    end
end
end

function memory_report(monitor, sign, name, rows, cols)
%MEMORY_REPORT Print one line of the memory report, gh-27362.
multivector = monitor.sizes(:, 1) == monitor.n;
if rows == monitor.n
    kind = 'multivector';
else
    kind = 'block';
end
fprintf(['lobpcg memory, %s: %s %s (%s %i x %i); active: %i multivectors ', ...
    'with %i columns (%.4g MiB), %i blocks (%.4g KiB)\n'], monitor.stage, ...
    sign, name, kind, rows, cols, nnz(multivector), ...
    sum(monitor.sizes(multivector, 2)), sum(monitor.bytes(multivector))/2^20, ...
    nnz(~multivector), sum(monitor.bytes(~multivector))/2^10);
end

function memory_close(monitor)
%MEMORY_CLOSE Report the blocks still registered at the return of lobpcg,
%which it returns, gh-27362.
if isempty(monitor)
    return
end
if isempty(monitor.names)
    names = 'none';
else
    names = strjoin(monitor.names, ', ');
end
fprintf('lobpcg memory, %s: still referenced at return: %s\n', ...
    monitor.stage, names);
end

function check_output_size(output, inputSize, operatorName)
%CHECK_OUTPUT_SIZE Error unless an operator kept the size of its input.
if ndims(output) ~= 2 || size(output, 1) ~= inputSize(1) || ...
        size(output, 2) ~= inputSize(2)
    error('BLOPEX:lobpcg:OperatorOutputSize',...
        '%s returned a %i-by-%i array for a %i-by-%i input.',operatorName,...
        size(output,1),size(output,2),inputSize(1),inputSize(2));
end
end

function select_figure(figureNumber)
%SELECT_FIGURE Make figure figureNumber current, and create it if it does not
%exist. figure(figureNumber) would also show an existing figure and bring it
%to the front, so figures created hidden, e.g., after
%set(0,'DefaultFigureVisible','off'), would show from the second call on;
%ishghandle and the CurrentFigure property work in any post 2008 MATLAB and
%Octave
if ishghandle(figureNumber) && strcmp(get(figureNumber, 'Type'), 'figure')
    set(0, 'CurrentFigure', figureNumber);
else
    figure(figureNumber);
end
end
