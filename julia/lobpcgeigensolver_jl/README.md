# `LOBPCGEigensolver.jl` (used by `DFTK.jl`)

> Generic CPU/GPU Julia LOBPCG library evolving Nottoli et al. (2023) with shifted CholeskyQR2, cheap `normest(invR)` orthogonality estimation, Duersch coefficient-space $P$-updates, `precondprep!` hooks, and a polar SVD fallback (`U * V'`).

*(Part of [`julia/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`JuliaMolSim/LOBPCGEigensolver.jl`](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl) |
| **Audited Revision / Reference** | Audited at commit [`2f5d34c7`](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/commit/2f5d34c7) (2026-10-28, lines 184–352, 488–617) |
| **Key Authors / Maintainers** | Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), Michael F. Herbst ([`@mfherbst`](https://github.com/mfherbst)), Augustin Bussy ([`@abussy`](https://github.com/abussy)); paper co-authors Tommaso Nottoli ([`@tnottoli`](https://github.com/tnottoli)), Ivan Giannì ([`@i-gianni`](https://github.com/i-gianni)), Filippo Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)) |
| **License** | MIT |
| **Primary Publication(s)** | T. Nottoli, I. Giannì, A. Levitt, & F. Lipparini, *Theor. Chem. Acc.* 142(8):69 (2023), DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y); M. F. Herbst, A. Levitt, & E. Cancès, *DFTK: A Julian Approach for Simulating Electrons in Solids*, *Proc. JuliaCon Conf.* 3(26):69 (2021), DOI [`10.21105/jcon.00069`](https://doi.org/10.21105/jcon.00069) |

## Directory Structure

```text
lobpcgeigensolver_jl/
├── README.md        # This architectural audit, comparative assessment, and adoption guide
├── src/             # Source pointers, audited excerpts, patches, or adapters
├── tests/           # Parity, precision, and regression tests
├── benchmarks/      # Reproducible accuracy and timing harnesses
├── docs/            # Line-by-line audit notes and issue tracking
├── papers/          # TeX notes and BibTeX references
└── pdfs/            # Open-access PDFs and git-ignored local_pdfs/
```

## Architecture & Algorithmic Profile

| Dimension | Audited Behavior |
| :--- | :--- |
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); generic Julia `eltype` (`Float32`/`Float64`/`ComplexF32`/`ComplexF64`) on `Array`, `CuArray`, `ROCArray`. |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector apps each). |
| **Basis & Orthogonalization** | Hetmaniuk--Lehoucq shifted CholeskyQR2 paired with cheap *a posteriori* growth-factor error bounds (`normest(invR)`, `estimated_error = eps * condR^2`, lines 206–254, 299–300), **polar SVD fallback (`U * V'`, lines 220–225, 302–309)**, and Duersch coefficient-space $P$-update (`get_new_P_duersch`, lines 347–352). |
| **Gram Assembly & Rayleigh--Ritz** | Explicit $V^* A V$ solved via standard dense `eigen`. |
| **Locking & Stopping** | In-order soft locking (lines 489–505); residual norm stopping. |
| **Failure Recovery & Restarts** | Polar SVD fallback on CholeskyQR failure; **throws hard error at lines 575–578** if vector normalization drifts beyond $\sqrt{\varepsilon}$ (no operator refresh or drop-$P$ restart). |
| **Constraints $Y$ & Final Exact RR** | **None** (no linear constraints $Y$); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Generic Julia CPU/GPU array dispatch (`CUDA.jl`, `AMDGPU.jl`, MPI via `DFTK.jl`), per-iteration preconditioner refresh hook (`precondprep!`, line 568). |

## Verified Findings & Notable Limitations

- **Critical polar SVD caveat** (lines 220–225, 302–309): replacing near-zero singular values with $1$ via $U V^*$ amplifies numerical noise and can inject arbitrary directions outside the original column space; rank-revealing SVD or pivoted-QR truncation should be used instead.
- Hard abort on normalization drift $> \sqrt{\varepsilon}$ (lines 575–578) prevents graceful recovery where an automatic $AX/BX$ refresh plus final exact Rayleigh--Ritz would succeed.
- Omits linear constraints $Y$, sticky explicit-Gram generalized fallback, drop-$P$ restarts, and final exact Rayleigh--Ritz.

## Comparative Assessment

Offers the richest modern Hetmaniuk--Lehoucq orthogonalization stack among all audited open-source codes (shifted CholeskyQR2, `normest(invR)`, Duersch $P$-update, `precondprep!`, generic GPU types) at 1 block call/iter, but lags `lobpcg.m` Rev. 4.19 on safe rank-deficiency handling (polar $UV^*$ caveat), drift refreshes, linear constraints $Y$, and final exact Rayleigh--Ritz.

## Adoption Recommendations for `uLOBPCG`

Adopt `LOBPCGEigensolver.jl`'s **cheap `normest(invR)` orthogonality estimator**, **Duersch coefficient-space $P$-update**, and **per-step `precondprep!` hook**, while **replacing polar $U V^*$** with rank-revealing SVD/pivoted-QR truncation (dropping or cleanly replacing deficient columns) and **replacing the drift abort** with automatic $AX/BX$ refresh + final exact RR.

## References & PDFs

- Upstream source: [`src/lobpcg_impl.jl`](https://github.com/JuliaMolSim/LOBPCGEigensolver.jl/blob/2f5d34c7/src/lobpcg_impl.jl).
- Local open-access PDF (Springer CC-BY 4.0): [`pdfs/nottoli2023_tca_oa_ccby4.pdf`](pdfs/nottoli2023_tca_oa_ccby4.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
