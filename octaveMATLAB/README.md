# MATLAB & GNU Octave LOBPCG (`octaveMATLAB/`)

Reference MATLAB and GNU Octave implementations, tests, benchmarks, documentation, and manuscripts for **LOBPCG**.

## Directory Structure

```text
octaveMATLAB/
├── README.md        # This overview, implementation audit, and adoption roadmap
├── src/             # Solver sources (lobpcg.m Rev. 4.19+, historical archives, MEX wrappers)
├── tests/           # Unit tests (test_lobpcg.m, test_lobpcg_input_formats.m)
├── benchmarks/      # 3-D Laplacian, attainable accuracy, non-invariant constraints, cross-solver suites
├── docs/            # Algorithm design notes, SciPy synchronization tracker, API docs
├── papers/          # TeX sources for MATLAB/Octave-anchored manuscripts
└── pdfs/            # Open-access manuscripts & git-ignored local_pdfs/
```

## Surveyed Implementations

### 1. BLOPEX `lobpcg.m` (Revisions 4.13–4.19, MATLAB & GNU Octave)
- **Repository**: [`lobpcg/blopex`](https://github.com/lobpcg/blopex) (`blopex_tools/matlab/lobpcg/lobpcg.m`)
- **Primary Author / Maintainer**: Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg))
- **Key Commits & Dates**:
  - Rev. 4.13 (dated 2011-10-16, archived 2019-06-10, [`6563c5c`](https://github.com/lobpcg/blopex/commit/6563c5cb0353a4fa671061e1cba7f79aadcf6fcc)): $W_{\mathcal{I}} \perp_B X$ projection, non-sticky `explicitGramFlag` (credited to Garrett Moran), `condestG` moving-average monitor.
  - 2019-06-11 ([`6083b1b`](https://github.com/lobpcg/blopex/commit/6083b1b8c75b646b3ad7e5b26d635176a2cf144f)): One-time steepest-descent restart dropping $P_{\mathcal{I}}$ on linearly dependent directions.
  - Rev. 4.17 (2019-06-13, [`bba92da`](https://github.com/lobpcg/blopex/commit/bba92da1112930a06396a2f38fa2fa486e6c7930)): Native `single` (real & complex) support and $\varepsilon_{\mathrm{eff}} = 1$ explicit-Gram trigger.
  - Rev. 4.19 (2026-12-16, [`e590ec1`](https://github.com/lobpcg/blopex/commit/e590ec1ff5b6ca4a74731df056cc5dbf083eb06f), [`f1c6afd`](https://github.com/lobpcg/blopex/commit/f1c6afda5e135c710ee9d32835d180ce24477e4d), [`5edda1d`](https://github.com/lobpcg/blopex/commit/5edda1d3b1a14d88db944eb6a1708595c6e40d4f), plus audited post-`5edda1d` working-tree snapshot SHA-256 `060014fb91d250db`):
    - Explicit Cholesky Rayleigh--Ritz helper (`rayleigh_ritz`) preventing MATLAB/Octave's silent QZ fallback.
    - Sticky eigenvalue-scale-aware explicit-Gram switch: $\max_j \|r_j\|_2 \le \max(1, \max_j |\lambda_j|)\,\varepsilon_{\mathrm{eff}}^{0.6}$.
    - Precision-scaled, capped `condestG` ceiling $\gamma_i = \min(\log_{10}(\operatorname{cond}_2(\widehat{G}_B)), -\log_{10}(\varepsilon_{\mathrm{mach}})) + 1$ with steepest-descent restart and graceful exit.
    - Consistent off-diagonal Gram assembly ($\widehat{AX}^* W_{\mathcal{I}}$, $\widehat{AX}^* P_{\mathcal{I}}$, $(AW_{\mathcal{I}})^* P_{\mathcal{I}}$), avoiding the mixed-assembly spurious Ritz instability proved in Proposition A.2 of *Toward Efficient and Stable LOBPCG*.
    - Final exact Rayleigh--Ritz postprocessing on the last iterate with truthful `failureFlag`.
    - **Unified non-$(A,B)$-invariant linear constraints $Y^* B x = 0$**: dual residual projection $P_C = I - Q_C Q_C^*$, symmetric Schur-complement projected preconditioning $P_T T P_T^*$, CholeskyQR2 bases for $Y$ and $Q_C$, and zero-matvec constraint-drift stabilization.
- **Verified Runtime Coverage**: MATLAB R2026b (including Parallel Computing Toolbox `codistributed` arrays: **74/74 + 36/36 tests passing**) and GNU Octave 10.2.0 (**74/74 + 30/30 tests passing, 6 MATLAB-only cases skipped**).
- **Operator Cost / Iter**: 1 block $A$-call, 1 block $B$-call ($\le m$ single-vector applications each).

### 2. BLOPEX MATLAB MEX Interface (`blopex_matlab`)
- **Repository**: [`lobpcg/blopex`](https://github.com/lobpcg/blopex) (`blopex_matlab/`)
- **Authors**: Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), Merico E. Argentati, Ilya Lashuk, Evgueni E. Ovtchinnikov ([`@evgueni-ovtchinnikov`](https://github.com/evgueni-ovtchinnikov)).
- **Overview**: Historical MEX gateway binding MATLAB to the 2007 BLOPEX C library (`blopex_abstract/krylov/lobpcg.c`). Retained for historical provenance; superseded for pure MATLAB/Octave workflows by `lobpcg.m` Revision 4.19.

### 3. Zhou & Neymeyr (2026) Single-Vector Augmented Eigensolvers (`LOPCGa` / `TPCGa`)
- **Reference**: M. Zhou & K. Neymeyr (University of Rostock; no verified public personal GitHub handles), *Toward Genuine Efficiency and Cluster Robustness of Preconditioned CG-like Eigensolvers*, *Numer. Linear Algebra Appl.* 33(2):e70078 (2026), DOI [`10.1002/nla.70078`](https://doi.org/10.1002/nla.70078) (`arXiv:2601.04429v1`).
- **Overview**: MATLAB-benchmarked single-vector ($m = 1$) generalized eigensolvers mitigating staircase delays on clustered spectra under weak incomplete-Cholesky preconditioners via temporal augmentation with either a distant iterate $a$ (`LOPCGa`, Alg. 2.3) or the historical minimum-residual iterate $\check{x}$ after residual peaks (`TPCGa`, Alg. 4.2). Confirmed empirically that `lobpcg.m`'s `condestG`-triggered drop-$p$ restart escaped the `boneS01` stall where unstabilized and full-orthogonalized LOPCG stalled.

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

- **Strengths of `lobpcg.m` Rev. 4.19**: Serves as the reference production blueprint for `uLOBPCG`—the only audited codebase combining one-block-call efficiency, all seven post-2007 stability safeguards, verified uniform `single` stability across 1,000 forced iterations at $\tau = 0$, final exact Rayleigh--Ritz with truthful convergence flags, and general non-$(A,B)$-invariant linear constraints $Y$.
- **Noted Limitations**: Single-pass $B$-CholeskyQR on $W_{\mathcal{I}}$ can lose rank at large block sizes ($m \ge 100$) or severe $\kappa_2(B) \gg 10^4$; out-of-order soft locking can leave small postprocessed residual drift slightly above $\tau$ on degenerate spectra (e.g., $50^3$ Laplacian at $\tau = 10^{-8}$); lacks automatic dense fallback for tiny $n - s < 5m$ and non-Hermitian Gram warnings (present in SciPy).
- **Adoption Targets in `octaveMATLAB/`**:
  1. Keep `lobpcg.m` Rev. 4.19 as the canonical reference implementation while adding an on-demand rank-revealing fallback (`svqbDrop` / shifted CholeskyQR2 / rank-revealing QR/SVD) triggered only when single-pass $B$-CholeskyQR fails.
  2. Add optional tighter locking margin ($0.1\tau$, inspired by Anasazi), in-order locking with guard vectors, and scale-invariant stopping (Duersch et al., 2018).
  3. Add periodic or condition-triggered operator refreshes ($AX, BX, AP, BP$) that preserve $P_{\mathcal{I}}$, plus optional `TPCGa`-style temporal augmentation for $m = 1$ clustered spectra.
