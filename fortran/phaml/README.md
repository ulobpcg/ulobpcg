# PHAML (NIST Parallel Hierarchical Adaptive MultiLevel)

*(Part of [`fortran/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Audited directly from official NIST source archive [`phaml-1.20.0.tar.gz`](https://math.nist.gov/phaml/phaml-1.20.0.tar.gz) (`src/slepc_interf_real.F90`, 854 lines; `src/slepc_interf_cmplx.F90`; `src/phaml.f90`); archived portal [`math.nist.gov/phaml/`](https://math.nist.gov/phaml/) |
| **Authors / Maintainers** | William F. Mitchell (NIST; retired 2018, deceased 2019) |
| **License** | US Federal Government Public Domain |
| **Primary Publication(s)** | W. F. Mitchell (2006), *PHAML User's Guide*, NISTIR 7374 |

## LOBPCG Algorithmic Setup Implemented

*(Direct audit of `phaml-1.20.0/src/slepc_interf_real.F90` corrects earlier assumptions: PHAML does **not** wrap C BLOPEX directly — it invokes **SLEPc's `EPSBLOPEX`** interface over PETSc matrices.)*

- **Problem & Precision**: Smallest `nev` eigenpairs (`EPS_SMALLEST_REAL`, `slepc_interf_real.F90` L293) of generalized Hermitian pencils (`EPS_GHEP`, L237) in real or complex IEEE `double precision` (`slepc_interf_real.F90`, `slepc_interf_cmplx.F90`).
- **Trial Subspace & Operator Cost/Iter**: Sets `EPSSetType(eps, EPSBLOPEX)` (L405) with `EPSSetDimensions(eps, nev, ncv, PETSC_DECIDE)` (L270, `ncv = nev`) and executes `EPSSolve(eps)` (L567). Delegates the entire LOBPCG loop to SLEPc's `EPSBLOPEX` wrapper (see [`../../c/slepc/README.md`](../../c/slepc/README.md)) and 2007 BLOPEX C (1 block $A$-call, 1 block $B$-call of width $\le m$ per step).
- **Preconditioning, Residual, Stopping & Locking**: Uses PETSc/SLEPc `ST` preconditioner (or PHAML multigrid preconditioner callback) and 2007 BLOPEX soft locking via `EPSBLOPEX`.
- **Orthogonalization, Gram Assembly & Rayleigh--Ritz**: Delegated to 2007 BLOPEX C (`lobpcg_solve_double`/`complex`: single-pass $B$-CholeskyQR without $W_{\mathcal{I}} \perp_B X$; implicit diagonal Gram blocks + LAPACK `dsygv`/`zhegv`).
- **Stabilization, Restarts & Failure Recovery**: Warm-starts each adaptive mesh refinement (AMR) level from prolongated previous-mesh eigenvectors via `EPSSetInitialSpace(eps, init_space_dim, init_space)` (L549); inside the eigensolve, inherits 2007 BLOPEX C's lack of `explicitGramFlag`/`condestG` and `sizeP = 0` flaw.
- **Linear Constraints $Y$ & Final Postprocessing**: Sequential invariant deflation inside `EPSBLOPEX` only; **no** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- In any modernized fork of PHAML, upgrade the underlying SLEPc/BLOPEX solver backend (replacing unstabilized 2007 `EPSBLOPEX` with a modernized stabilized LOBPCG core implementing $W_{\mathcal{I}} \perp_B X$, sticky explicit Gram switching, `condestG` restarts, and final exact Rayleigh--Ritz).
- Fix the `sizeP = 0` bug in the linked BLOPEX C library before running tight-tolerance multi-eigenvalue AMR solves.

### Missing Functionality
- Single/mixed precision (`float32` coarse AMR levels $\to$ `float64` fine AMR levels).
- General non-$(A,B)$-invariant linear constraints $Y$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Include an **adaptive-refinement / coarse-to-fine prolongated warm-start benchmark** (testing near-exact initial spaces $X^{(0)}$ where initial residuals are small and $W_{\mathcal{I}} \perp_B X$ + sticky explicit Gram are critical from iteration 1!).
- **Do not adopt**: Delegating to unstabilized 2007 `EPSBLOPEX`.

## References & PDFs

- Source archive: [`phaml-1.20.0.tar.gz`](https://math.nist.gov/phaml/phaml-1.20.0.tar.gz) (`src/slepc_interf_real.F90` L199–L567).
- Local public-domain PDF: [`pdfs/mitchell2006_nistir7374_phaml.pdf`](pdfs/mitchell2006_nistir7374_phaml.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
