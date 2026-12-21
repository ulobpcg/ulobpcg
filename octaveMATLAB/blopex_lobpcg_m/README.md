# BLOPEX `lobpcg.m` (Revisions 4.13–4.19, MATLAB & GNU Octave)

> Canonical reference MATLAB and GNU Octave production implementation of stabilized LOBPCG, pairing one-block-call efficiency with all seven post-2007 stabilization safeguards, verified uniform `single` and mixed-precision execution, and unified non-$(A,B)$-invariant linear constraints.

*(Part of [`octaveMATLAB/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`lobpcg/blopex`](https://github.com/lobpcg/blopex) (`blopex_tools/matlab/lobpcg/lobpcg.m`) |
| **Audited Revision / Reference** | Rev. 4.13 ([`6563c5c`](https://github.com/lobpcg/blopex/commit/6563c5cb0353a4fa671061e1cba7f79aadcf6fcc), 2011-10-16 / 2019-06-10) → Rev. 4.17 ([`bba92da`](https://github.com/lobpcg/blopex/commit/bba92da1112930a06396a2f38fa2fa486e6c7930), 2019-06-13) → Rev. 4.19 ([`e590ec1`](https://github.com/lobpcg/blopex/commit/e590ec1ff5b6ca4a74731df056cc5dbf083eb06f), [`f1c6afd`](https://github.com/lobpcg/blopex/commit/f1c6afda5e135c710ee9d32835d180ce24477e4d), [`5edda1d`](https://github.com/lobpcg/blopex/commit/5edda1d3b1a14d88db944eb6a1708595c6e40d4f), 2026-12-16; paper-audited working-tree snapshot SHA-256 `060014fb91d250db`; active development continues on `lobpcg/blopex`) |
| **Key Authors / Maintainers** | Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)); early explicit-Gram credit to Garrett Moran (Rev. 4.13) |
| **License** | MIT / BSD-style (see `lobpcg/blopex`) |
| **Primary Publication(s)** | A. V. Knyazev (2026), *Toward Efficient and Stable LOBPCG* ([`../../docs/paper/main.pdf`](../../docs/paper/main.pdf)); A. V. Knyazev (2026), *Non-Invariant Linear Constraints in LOBPCG* (in `lobpcg/blopex`) |

## Directory Structure

```text
blopex_lobpcg_m/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); real and complex `double` (FP64), `single` (FP32), and mixed-precision operators/preconditioners; MATLAB `codistributed` arrays. |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ single-vector applications each) via recursive $\widehat{AX}, \widehat{BX}$ updates. |
| **Basis & Orthogonalization** | Explicit $W_{\mathcal{I}} \perp_B X$ projection followed by single-pass $B$-CholeskyQR on $W_{\mathcal{I}}$ and $P_{\mathcal{I}}$ (two-pass CholeskyQR2 + DGKS for constraint bases $Y, Q_C$). |
| **Gram Assembly & Rayleigh--Ritz** | Sticky eigenvalue-scale-aware explicit-Gram switch ($\max_j \|r_j\|_2 \le \max(1, \max_j |\lambda_j|)\,\varepsilon_{\mathrm{eff}}^{0.6}$ with $\varepsilon_{\mathrm{eff}}=1$ in real/complex `single`); consistent off-diagonal Gram assembly ($\widehat{AX}^* W_{\mathcal{I}}, \widehat{AX}^* P_{\mathcal{I}}, (AW_{\mathcal{I}})^* P_{\mathcal{I}}$); explicit Cholesky Rayleigh--Ritz helper (`rayleigh_ritz`) avoiding silent QZ fallback. |
| **Locking & Stopping** | Out-of-order soft locking via Euclidean (or dual-projected) residual norm $\|r_j\|_2 \le \tau$; supports $\tau \le 0$ for forced-iteration attainable-accuracy studies. |
| **Failure Recovery & Restarts** | Precision-scaled capped `condestG` moving-average monitor ($\gamma_i = \min(\log_{10}(\kappa_2(\widehat{G}_B)), -\log_{10}(\varepsilon_{\mathrm{mach}})) + 1$) triggering steepest-descent drop-$P$ restarts; graceful exit on non-PD/non-finite Gram matrices. |
| **Constraints $Y$ & Final Exact RR** | **Unified non-$(A,B)$-invariant linear constraints $Y^* B x = 0$** (dual projection $P_C$, symmetric Schur-complement preconditioner $P_T T P_T^*$, zero-matvec drift control); **Yes** — final exact Rayleigh--Ritz postprocessing with truthful `failureFlag`. |
| **Parallelism & API** | MATLAB R2026b (incl. Parallel Computing Toolbox `codistributed`, multithreaded MKL) and GNU Octave 10.2.0 (OpenBLAS); accepts dense/sparse matrices, function handles, and character names. |

## Verified Findings & Notable Limitations

- Verified 1,000-iteration uniform `single` stability at $\tau = 0$ on $125{,}000$-DOF 3-D Laplacians (including multiplicity-6 clusters) using standard FP32 BLAS.
- Consistent off-diagonal Gram assembly ($\widehat{AX}^* W_{\mathcal{I}}$ paired with $\widehat{AX}^* P_{\mathcal{I}}$) avoids the mixed-assembly spurious Ritz-value instability analyzed in Proposition A.2 of *Toward Efficient and Stable LOBPCG*.
- Single-pass $B$-CholeskyQR on $W_{\mathcal{I}}$ can still lose rank at very large block sizes ($m \ge 100$) or severe $\kappa_2(B) \gg 10^4$, and out-of-order soft locking can leave tiny postprocessed drift slightly above $\tau$ on degenerate spectra (e.g., $50^3$ Laplacian at $\tau = 10^{-8}$).
- Lacks SciPy's automatic dense `eig` fallback for tiny $n - s < 5m$ and explicit non-Hermitian Gram warnings.

## Comparative Assessment

Serves as the canonical production reference alongside SciPy. Compared with all 16 directly audited competing open-source implementations, `lobpcg.m` Rev. 4.19 is currently the only codebase combining one-block-call operator cost, all seven post-2007 stabilization mechanisms, verified real/complex `single` stability, explicit Cholesky Rayleigh--Ritz (no silent QZ fallback), final exact Rayleigh--Ritz with truthful convergence flagging, and general non-$(A,B)$-invariant linear constraints $Y$.

## Adoption Recommendations for `uLOBPCG`

Retain `lobpcg.m` Rev. 4.19 as the core blueprint for `uLOBPCG`, while augmenting it with: (1) an on-demand rank-revealing fallback (`svqbDrop` or shifted CholeskyQR2 + MGS / rank-revealing SVD) triggered only when single-pass $B$-CholeskyQR fails; (2) optional tighter locking margin ($0.1\tau$, Anasazi), in-order locking with guard vectors (Duersch/SLEPc), and scale-invariant stopping; and (3) condition-triggered operator refreshes ($AX, BX, AP, BP$) that preserve $P_{\mathcal{I}}$ rather than dropping conjugate directions.

## References & PDFs

- Andrew V. Knyazev (2026), *Toward Efficient and Stable LOBPCG* ([`../../docs/paper/main.pdf`](../../docs/paper/main.pdf)).
- Upstream source: [`lobpcg/blopex`](https://github.com/lobpcg/blopex/blob/master/blopex_tools/matlab/lobpcg/lobpcg.m) (MATLAB sources remain in `lobpcg/blopex` while external edits continue).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
