# NVIDIA AmgX (`amgx::LOBPCG_EigenSolver`)

*(Part of [`cuda/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`NVIDIA/AMGX`](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu) audited at commit [`91a8413e`](https://github.com/NVIDIA/AMGX/commit/91a8413e) (2026-07-09, 297 lines) |
| **Authors / Maintainers** | NVIDIA AmgX team (historical LOBPCG author Maxim Naumov; no verified active personal GitHub handle) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | M. Naumov et al. (2015), *SIAM J. Sci. Comput.* 37(5):S602–S626, DOI [`10.1137/140980260`](https://doi.org/10.1137/140980260) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: **Standard ($B = I$), single-vector ($m = 1$), largest eigenpair ONLY** (`m_subspace_size(1)` at [L72](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L72); `if (m_which != EIG_LARGEST) FatalError(...)` at [L75–L78](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L75-L78)); real `float`/`double`.
- **Trial Subspace & Operator Cost/Iter**: Three-vector subspace $[x, w, p]$ with recursive `AX`, `AP` updates. Costs **1 single-vector SpMV** (`A.apply(W, AW)`, [L199](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L199)) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: **Preconditioning is disabled at compile time** (`//#define AMGX_LOBPCG_USE_SOLVER 1` commented out at [L14](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L14), disabling [L193–L196](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L193-L196)). Stopping checks `residual_norm < m_tolerance * fabs(m_lambda)` ([L187](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L187)); no locking ($m = 1$).
- **Orthogonalization & Basis Selection**: Only scales single vectors `W` and `P` to unit 2-norm ([L198](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L198), [L204–L205](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L204-L205)); **omits** $w \perp x$.
- **Gram Assembly & Rayleigh--Ritz**: Hardcodes a $3 \times 3$ **implicit-diagonal** `gramA` (`gramA[0,0] = m_lambda`) and `gramB` (`diag = 1`) on host CPU ([L226–L251](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L226-L251)), solved via `Lapack::sygv` ([L253](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L253)), unconditionally extracting `Y[2]` (slot 2, [L260–L272](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L260-L272)). **Negative-spectrum bug on iteration 0**: still passes a $3 \times 3$ matrix with row/col 2 zeroed except `gramB[2,2] = 1` (producing a spurious eigenvalue $0$), so if all eigenvalues of $A$ are negative, slot 2 selects the spurious $0$ eigenvector!
- **Stabilization, Restarts & Failure Recovery**: **None** (no `explicitGramFlag`, no `condestG`, no drop-$p$ recovery, no `sygv` error check).
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (`solve_finalize()` is empty, [L288–L290](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L288-L290)).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix iteration-0 $2 \times 2$ Rayleigh--Ritz bug**: Solve a $2 \times 2$ pencil on iteration 0 instead of padding slot 2 with zeros ([L226–L272](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L226-L272)).
- **Enable runtime AMG preconditioning** (replacing commented-out `AMGX_LOBPCG_USE_SOLVER`, [L14](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L14)) and add $w \perp x$, sticky explicit diagonals, `sygv` failure drop-$p$ fallback, and final exact Rayleigh--Ritz in `solve_finalize()`.

### Missing Functionality
- Block formulation ($m > 1$) with soft/hard locking and smallest-eigenvalue support (`EIG_SMALLEST`, blocked at [L75](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu#L75)).
- Generalized pencils $B = B^* \succ 0$, complex Hermitian support, and linear constraints $Y$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Nothing from `lobpcg_eigensolver.cu`'s numerical code.
- **Do not adopt**: Single-vector-only hardcoded $3 \times 3$ Gram padding, compile-time-disabled preconditioning, or implicit diagonals without $w \perp x$ and drop-$p$ recovery.

## References & PDFs

- Upstream source: [`src/eigensolvers/lobpcg_eigensolver.cu` (`91a8413e`)](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
