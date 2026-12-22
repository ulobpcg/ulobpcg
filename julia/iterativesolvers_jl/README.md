# `IterativeSolvers.jl` (`src/lobpcg.jl`)

*(Part of [`julia/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`JuliaLinearAlgebra/IterativeSolvers.jl`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl) audited at commit [`06269bd0`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/commit/06269bd0) (2019-01-15, 962 lines; verified byte-identical on `master`; [`test/lobpcg.jl`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/test/lobpcg.jl#L31-L43) lines 31–43) |
| **Authors / Maintainers** | Mohamed Tarek ([`@mohdibntarek`](https://github.com/mohdibntarek)), Lorenzo Stella ([`@lostella`](https://github.com/lostella)) |
| **License** | MIT |
| **Primary Publication(s)** | Historical `Float32`/`ComplexF32` test priority documented in Section 2 & Appendix B of *Toward Efficient and Stable LOBPCG* ([`../../docs/paper/main.pdf`](../../docs/paper/main.pdf)) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest or largest (`largest`) `nev` eigenpairs of standard ($B = I$) and generalized ($B = B^* \succ 0$) Hermitian pencils; generic Julia element types including `Float32`, `Float64`, `ComplexF32`, `ComplexF64` (earliest verified `Float32`/`ComplexF32` tests at [`test/lobpcg.jl` L31–L43](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/test/lobpcg.jl#L31-L43)). Exposes zero-allocation preallocated workspace `Blocks` ([L117](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L117)) and stateful `LOBPCGIterator` ([L395](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L395)).
- **Trial Subspace & Operator Cost/Iter**: Three-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ following the 2007 BLOPEX template with recursive $AX, BX, AP, BP$ updates. Costs **1 block $A$-call and 1 block $B$-call** ($\le \mathrm{nev}$ vectors) per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioner `RPreconditioner` applied via `ldiv!` ([L228–L240](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L228-L240)); out-of-order soft locking; Euclidean residual norm checked against `default_tolerance(T) = eps(real(T))^(3/10)` ([L751](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L751)).
- **Orthogonalization & Basis Selection**: Single-pass $B$-CholeskyQR using a **custom nested-loop `rdiv!(A, B::UpperTriangular)`** instead of BLAS `trsm` ([L345–L360](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L345-L360)); **omits** explicit $W_{\mathcal{I}} \perp_B X$ projection.
- **Gram Assembly & Rayleigh--Ritz**: Always uses **2007 BLOPEX implicit diagonal blocks** (`XAX!` is commented out at [L577](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L577), [L589](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L589); diagonal of `gramA` filled with `ritz_values`, diagonal blocks of `gramB` set to $I$ at [L581–L602](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L581-L602)). **Mixed off-diagonal Gram convention**: `XAP! = X' * AP` and `XAR! = X' * AR` paired with `RAP! = (AR)' * P` ([L260–L268](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L260-L268)). Solves generalized RR via `eigen!(Hermitian(gramAview), Hermitian(gramBview))` ([L610–L620](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L610-L620)).
- **Stabilization, Restarts & Failure Recovery**: **None** (no sticky explicit-Gram switch despite accepting `Float32`/`ComplexF32`, no `condestG` monitor, no drop-$P$ recovery on `PosDefException`, no operator refresh).
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant linear constraints $Y$ via `Constraint` struct caching $BY$ and `cholesky(Y^*BY)` ([L144–L225](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L144-L225)); **bug in `update!(c::Constraint, X, BX)` ([L188–L208](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L188-L208))**: widens the `gram_chol` matrix view without refactorizing or updating the new rows/columns! **No** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Add all seven post-2007 stabilization mechanisms**: explicit $W_{\mathcal{I}} \perp_B X$, sticky scale-aware explicit-Gram switching (critical for `Float32`/`ComplexF32`!), consistent off-diagonal Gram assembly (`AX'*W`, `AX'*P`, `(AW)'*P`, fixing [L260–L268](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L260-L268)), precision-scaled capped `condestG` with drop-$P$ recovery, graceful exit, and final exact Rayleigh--Ritz.
- **Replace custom `rdiv!` ([L345–L360](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L345-L360))** with BLAS `LinearAlgebra.rdiv!` (`trsm`) and **fix `Constraint` `update!` ([L188–L208](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl#L188-L208))** to actually update/refactorize the appended Cholesky block.

### Missing Functionality
- Unified non-$(A,B)$-invariant linear constraints $Y$.
- `bestblockVectorX` tracking, rank-revealing orthogonalization fallback, and windowed block-size decoupling.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt `IterativeSolvers.jl`'s **preallocated workspace (`Blocks`) + stateful iterator (`LOBPCGIterator`) API** and **precomputed `Constraint` object** (extended to cache $Y, Q_C, AY, TQ_C$ for unified non-invariant constraints across repeated calls).
- **Do not adopt**: Always-implicit Gram blocks (especially under `Float32`/`ComplexF32`), omitting $W_{\mathcal{I}} \perp_B X$, mixed off-diagonal Gram conventions, custom scalar-loop `rdiv!`, or skipping Cholesky updates in `Constraint`.

## References & PDFs

- Upstream source: [`src/lobpcg.jl` (`06269bd0`)](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl) and [`test/lobpcg.jl`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/test/lobpcg.jl#L31-L43).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
