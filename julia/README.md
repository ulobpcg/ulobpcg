# Julia LOBPCG Implementations (`julia/`)

Pure-Julia generic CPU and GPU implementations, test suites, benchmarks, and direct source-code audits for **LOBPCG**.

## Directory Structure

```text
julia/
├── README.md               # This overview, 3-codebase Julia comparison matrix, and adoption roadmap
├── src/                    # Unified uLOBPCG Julia reference modules and iterator interfaces
├── tests/                  # Unified uLOBPCG Float32/Float64/Complex/GPU/constraint tests
├── benchmarks/             # Julia CPU & GPU (`CuArray`/`ROCArray`) benchmark suites
├── docs/                   # Direct source-code audits across all 3 Julia codebases
├── papers/                 # Papers connected to Julia LOBPCG (Nottoli et al. 2023 / DFTK.jl)
├── pdfs/                   # Language-level open-access PDFs & git-ignored local_pdfs/
├── lobpcgeigensolver_jl/   # `JuliaMolSim/LOBPCGEigensolver.jl` (used by `DFTK.jl`)
├── iterativesolvers_jl/    # `JuliaLinearAlgebra/IterativeSolvers.jl` (`src/lobpcg.jl`)
└── antoine_levitt_lobpcg/  # `antoine-levitt/LOBPCG` (`lobpcg.jl`, precursor to DFTK/LOBPCGEigensolver.jl)
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Audited Open-Source Implementations

| Implementation | Audited Commit & Date | Key Authors / Maintainers | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**`LOBPCGEigensolver.jl`**](lobpcgeigensolver_jl/README.md) | `JuliaMolSim/LOBPCGEigensolver.jl` [`2f5d34c7`](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/commit/2f5d34c7) (2026-10-28; [PDF](lobpcgeigensolver_jl/pdfs/nottoli2023_tca_oa_ccby4.pdf)) | `@antoine-levitt`, `@mfherbst`, `@abussy`, `@tnottoli`, `@i-gianni`, `@filippolipparini` | 1 $A$, 1 $B$ ($\le m$ each) | HL shifted CholeskyQR2 + `normest(invR)` + Duersch $P$ + **polar SVD `U*V'` caveat** | Explicit $V^* A V$ + `eigen`; `precondprep!` hook; drift abort $> \sqrt{\varepsilon}$; generic CPU/GPU | None / No |
| [**`IterativeSolvers.jl`**](iterativesolvers_jl/README.md) | `JuliaLinearAlgebra/IterativeSolvers.jl` [`06269bd0`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/commit/06269bd0) (2019-01-15, unchanged on `master`) | `@mohdibntarek`, `@lostella` | 1 $A$, 1 $B$ ($\le m$ each) | 2007 1-pass $B$-CholeskyQR (custom loop `rdiv!`); no $W \perp_B X$ | 2007 implicit diag. + mixed off-diag. Gram; earliest `Float32`/`ComplexF32` tests; stateful `LOBPCGIterator` | Invariant `Constraint` (`update!` skips Chol.) / No |
| [**`antoine-levitt/LOBPCG`**](antoine_levitt_lobpcg/README.md) | `antoine-levitt/LOBPCG` [`a8d6a053`](https://github.com/antoine-levitt/LOBPCG/commit/a8d6a053) (2021-06-06, `lobpcg.jl`) | `@antoine-levitt` | 1 $A$, 1 $B$ ($\le m$ each) | HL shifted iterated CholeskyQR + `normest(invR)` + `drop!` random replace (1-pass gen. $B$) | Explicit `eigen(Hermitian(X'AX))`; `cP = ortho(cX - e, cX, cX)`; generic real/complex | None / No |

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Combine Julia's best architectural primitives with `lobpcg.m` Rev. 4.19's seven safeguards**:
   - Adopt `IterativeSolvers.jl`'s **zero-allocation `LOBPCGIterator` / `lobpcg!` / `Blocks` workspace API** (caching $Q_C, Y, AY, TQ_C$ for non-invariant constraints).
   - Adopt `LOBPCGEigensolver.jl`'s **cheap `normest(invR)` orthogonality estimator**, **Duersch coefficient-space $P$-update**, and **per-step `precondprep!` hook**, plus `antoine-levitt/LOBPCG`'s **`drop!` column replacement** on rank collapse.
   - **Replace polar $U V^*$** with **rank-revealing SVD or pivoted-QR truncation** and **replace the hard drift abort** with automatic $AX/BX$ refresh + sticky scale-aware explicit Gram switching for `Float32`/`ComplexF32` + unified non-invariant constraints $Y$ + final exact Rayleigh--Ritz.
