# Netgen / NGSolve (`ngsolve.solvers.LOBPCG`)

*(Part of [`python/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`NGSolve/ngsolve`](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L129-L182) audited at commit [`b508c813`](https://github.com/NGSolve/ngsolve/commit/b508c813) (2026-12-18, `python/eigenvalues.py` lines 129–182) |
| **Authors / Maintainers** | Joachim Schöberl ([`@JSchoeberl`](https://github.com/JSchoeberl)) and NGSolve developers |
| **License** | LGPL-2.1 |
| **Primary Publication(s)** | J. Schöberl (2014), *C++11 Implementation of Finite Elements in NGSolve*, ASC Report 30/2014, TU Wien |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest or largest (`largest=False/True`) `num` eigenpairs of generalized Hermitian pencils $A x = \lambda M x$ ($M \succ 0$) with preconditioner `pre` in real/complex `double` ([L129–L130](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L129-L130)).
- **Trial Subspace & Operator Cost/Iter**: Explicitly stores **$[X^{(i)}, X^{(i-1)}, W^{(i)}]$** (`vecs[num:2*num] = vecs[0:num]`, [L169](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L169), [L177](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L177)) rather than $[X^{(i)}, W^{(i)}, P^{(i)}]$. **No $AX/MX$ reuse**: every iteration computes `mata * vecs[0:num]`, `matm * vecs[0:num]` for residuals ([L153](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L153)) AND `mata * vecs`, `matm * vecs` over all $3\cdot\text{num}$ columns ([L158–L159](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L158-L159)) — costing **2 block $A$-calls ($4\cdot\text{num}$ vector apps) and 2 block $M$-calls ($4\cdot\text{num}$ vector apps) per step**.
- **Preconditioning, Residual, Stopping & Locking**: Preconditions `vecs[2*num:3*num] = pre * uvecs` ([L154](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L154)), initializing `lams = ones(num)` before iteration 0 ([L150](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L150)). **No residual stopping check and no locking**: executes a fixed `for i in range(maxit):` loop ([L152](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L152)).
- **Orthogonalization & Basis Selection**: Jointly $M$-orthogonalizes all $3\cdot\text{num}$ columns of `vecs` via `vecs.Orthogonalize(matm)` ([L156](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L156)) every step (essential because $X^{(i)}$ and $X^{(i-1)}$ become collinear as iterates converge).
- **Gram Assembly & Rayleigh--Ritz**: Recomputes full explicit $3\cdot\text{num} \times 3\cdot\text{num}$ `asmall = InnerProduct(vecs, mata * vecs)` and `msmall = InnerProduct(vecs, matm * vecs)` solved via `scipy.linalg.eigh(a=asmall, b=msmall)` ([L158–L161](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L158-L161)).
- **Stabilization, Restarts & Failure Recovery**: **None** (no drop-$P$ recovery, no `LinAlgError` handling, no `condestG` monitor).
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no constraints $Y$; no final exact Rayleigh--Ritz).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Replace $[X^{(i)}, X^{(i-1)}, W^{(i)}]$ with $[X^{(i)}, W^{(i)}, P^{(i)}]$** (using explicit $P$-combination $P = W C_W + P C_P$ or Hetmaniuk--Lehoucq orthogonal $P$) to avoid collinearity between $X^{(i)}$ and $X^{(i-1)}$ ([L169](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L169), [L177](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L177)).
- **Cache recursive `AX, MX, AP, MP`** to reduce operator applications from $4m$ to $m$ per iteration, and perform initial Rayleigh--Ritz before iteration 0 instead of initializing `lams = 1` ([L150](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L150)).
- **Add `LinAlgError` drop-$P$ fallback** and **final exact Rayleigh--Ritz**.

### Missing Functionality
- Residual-norm stopping tolerance (`tol`) and early exit (currently fixed `maxit` loop).
- Soft or hard locking for converged eigenpairs.
- Standard ($M = I$) fast path, linear constraints $Y$, `float32` precision, and convergence diagnostics/flags.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python prototype**: Support abstract multivector/operator adapters cleanly so external C++ FEM `MultiVector` libraries (like NGSolve) can plug directly into Python `uLOBPCG` without duplicating solver logic.
- **Do not adopt**: Storing $[X^{(i)}, X^{(i-1)}, W^{(i)}]$ directly, fixed `maxit` loops without stopping checks, initializing $\lambda^{(0)} = 1$, or $4m$-matvec full-basis Gram recomputation.

## References & PDFs

- Upstream source: [`python/eigenvalues.py` (`b508c813`)](https://github.com/NGSolve/ngsolve/blob/b508c813/python/eigenvalues.py#L129-L182).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
