# Julia LOBPCG Implementations (`julia/`)

Pure-Julia generic CPU and GPU implementations, test suites, benchmarks, and source-code audits for **LOBPCG**.

## Directory Structure

```text
julia/
├── README.md        # This overview, 2-codebase Julia audit, and adoption roadmap
├── src/             # Julia reference / uLOBPCG modules and iterator interfaces
├── tests/           # Float32/Float64/Complex/GPU/constraint unit and regression tests
├── benchmarks/      # Julia CPU & GPU (CuArray/ROCArray) benchmark suites
├── docs/            # Direct source-code audits (LOBPCGEigensolver.jl, IterativeSolvers.jl)
├── papers/          # Papers connected to Julia LOBPCG (Nottoli et al. 2023 / DFTK.jl)
└── pdfs/            # Open-access manuscripts & git-ignored local_pdfs/
```

## Audited Open-Source Implementations

### 1. `LOBPCGEigensolver.jl` (used by `DFTK.jl`)
- **Repository**: [`JuliaMolSim/LOBPCGEigensolver.jl`](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl) (audited at commit `2f5d34c7`, 2026-10-28, lines 184–352, 488–617).
- **Key Authors / Maintainers**: Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), Michael F. Herbst ([`@mfherbst`](https://github.com/mfherbst)), Augustin Bussy ([`@abussy`](https://github.com/abussy)); paper co-authors Tommaso Nottoli ([`@tnottoli`](https://github.com/tnottoli)), Ivan Giannì ([`@i-gianni`](https://github.com/i-gianni)), Filippo Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)).
- **Publication Heritage**: Evolves the Julia implementation of Nottoli, Giannì, Levitt, & Lipparini (2023), *Theor. Chem. Acc.* 142(8):69, DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y).
- **Architecture**: **1 block $A$-call, 1 block $B$-call ($\le m$ vecs each)** across generic real/complex CPU and GPU array types (`Array`, `CuArray`, `ROCArray`); Hetmaniuk–Lehoucq shifted CholeskyQR2 paired with cheap *a posteriori* growth-factor error bounds (`normest(invR)`, `estimated_error = eps * condR^2`, lines 206–254, 299–300); polar SVD fallback (`U * V'`, lines 220–225, 302–309); Duersch et al.'s orthogonal $P$-update in coefficient space (`get_new_P_duersch`, lines 347–352); per-iteration preconditioner refresh hook (`precondprep!`, line 568); in-order soft locking (lines 489–505).
- **Limitations & Critical Caveat**:
  - **Polar SVD fallback (`U * V'`) on rank-deficient blocks**: Replacing near-zero singular values with $1$ via $U V^*$ amplifies numerical noise and can inject arbitrary directions outside the original column space; rank-revealing SVD or pivoted-QR truncation (dropping or explicitly replacing deficient directions) should be used instead.
  - Omits linear constraints $Y$, sticky explicit-Gram generalized fallback, drop-$P$ restarts, and final exact Rayleigh--Ritz, instead throwing an error at lines 575–578 if vector normalization drifts beyond $\sqrt{\varepsilon}$.

### 2. `IterativeSolvers.jl` (`src/lobpcg.jl`)
- **Repository**: [`JuliaLinearAlgebra/IterativeSolvers.jl`](https://github.com/JuliaLinearAlgebra/IterativeSolvers.jl/blob/06269bd0/src/lobpcg.jl) (audited at commit `06269bd0`, 2019-01-15, lines 31, 117–175, 365–749; `test/lobpcg.jl` lines 31–43).
- **Key Authors / Maintainers**: Mohamed Tarek ([`@mohdibntarek`](https://github.com/mohdibntarek), primary author of `src/lobpcg.jl`), Lorenzo Stella ([`@lostella`](https://github.com/lostella)).
- **Historical Priority Note**: Through Julia's generic type system, `test/lobpcg.jl` lines 31–43 already exercised `Float32` and `ComplexF32` LOBPCG test cases by **2019-01-15**—five months prior to `lobpcg.m` Revision 4.17 (2019-06-13) and SciPy 1.4.0 (2019-08-09)—albeit over an unstabilized 2007-style implicit-diagonal core without `float32`-specific explicit-Gram stabilization.
- **Architecture**: **1 block $A$-call, 1 block $B$-call ($\le m$ vecs each)**; numerically follows the 2007 BLOPEX implicit-diagonal template (single-pass $B$-CholeskyQR, no $W \perp_B X$, no explicit-Gram switch, no drop-$P$ recovery, no final exact RR); supports invariant $Y$ via a `Constraint` wrapper accepting precomputed $BY$ (lines 144–175).
- **Software Design Highlight**: Exposes a clean zero-allocation stateful iterator and preallocated workspace API (`LOBPCGIterator`, in-place `lobpcg!`, `Blocks` workspace, lines 31, 117–143).

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

1. **Combine the best of both Julia designs with `lobpcg.m` Rev. 4.19 safeguards**:
   - Adopt `IterativeSolvers.jl`'s **preallocated workspace and stateful iterator API** (`LOBPCGIterator` / `lobpcg!`, reusing precomputed constraint products $BY, AY, TQ_C$) for zero-allocation SCF and continuation loops.
   - Adopt `LOBPCGEigensolver.jl`'s **cheap `normest(invR)` orthogonality estimator**, **Duersch coefficient-space $P$-update** (`get_new_P_duersch`), and **per-step `precondprep!` hook**.
   - **Replace polar $U V^*$** with **rank-revealing SVD or pivoted-QR truncation** that explicitly detects rank deficiency and drops or replaces deficient columns safely.
   - **Replace the hard normalization-drift abort** (`lines 575–578`) with an automatic $AX/BX$ refresh plus final exact Rayleigh--Ritz postprocessing, and add sticky scale-aware explicit Gram switching for `Float32`/`ComplexF32` plus unified non-invariant linear constraints $Y$.
