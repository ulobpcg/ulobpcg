# Julia Documentation (`julia/docs/`)

Direct source-code audits of `LOBPCGEigensolver.jl` and `IterativeSolvers.jl` plus Julia `uLOBPCG` API design notes.

## Key Audit Highlights

- **Historical FP32 priority (`IterativeSolvers.jl`, `06269bd0`, 2019-01-15)**: `test/lobpcg.jl:31–43` already tested `Float32`/`ComplexF32` LOBPCG via Julia's generic typing five months prior to `lobpcg.m` Rev. 4.17 (2019-06-13), though over an unstabilized 2007 implicit-diagonal core.
- **Polar SVD caveat (`LOBPCGEigensolver.jl`, `2f5d34c7`, lines 220–225, 302–309)**: On rank-deficient blocks, polar $UV^*$ maps near-zero singular values to $1$ and can introduce arbitrary directions outside the original column space; `uLOBPCG` replaces this with rank-revealing SVD or pivoted-QR truncation.
- **Stateful iterator & `precondprep!`**: Documents combining `LOBPCGIterator`/`lobpcg!` zero-allocation workspace reuse with `normest(invR)`, `get_new_P_duersch`, `precondprep!`, automatic $AX/BX$ drift refreshes, and final exact Rayleigh--Ritz.
