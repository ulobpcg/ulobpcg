# Julia Sources (`julia/src/`)

Pure-Julia generic CPU/GPU `uLOBPCG` package sources combining `LOBPCGEigensolver.jl`'s modern HL orthogonalization with `IterativeSolvers.jl`'s stateful workspace iterator and `lobpcg.m` Rev. 4.19's stabilization & non-invariant constraints.

## Audited Upstream Julia Codebases

- **`LOBPCGEigensolver.jl` (`DFTK.jl`)**: [`JuliaMolSim/LOBPCGEigensolver.jl`](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl) (commit `2f5d34c7`, 2026-10-28, lines 184–617).
- **`IterativeSolvers.jl`**: [`JuliaLinearAlgebra/IterativeSolvers.jl`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl) (commit `06269bd0`, 2019-01-15, `src/lobpcg.jl` & `test/lobpcg.jl:31–43`).
