# Python Documentation (`python/docs/`)

Direct source-code audits, architectural comparisons, and upstream issue notes for Python LOBPCG implementations.

## Documented Findings (from *Toward Efficient and Stable LOBPCG*)

- **SciPy Gram-drift analysis**: Exact derivation of $\Delta G_A^{\mathrm{scipy}}$ (including `gramRAP = W^* \widehat{AP}` at `lobpcg.py:853`) and generalized $\Delta G_B^{\mathrm{scipy}}$ (`gramRBP` at line 856), plus analysis of `eigh(..., lower=True)` triangle sensitivity.
- **OpenBLAS Windows multi-threading note**: Historical race condition in OpenBLAS 0.3.27 (bundled in NumPy 2.0.0 / SciPy 1.13.1; resolved in OpenBLAS 0.3.28+, verified clean in NumPy 2.5.5 / SciPy 1.18.1) and disclosure of `OPENBLAS_NUM_THREADS=1` in subprocess benchmarks.
- **Operator-cost accounting**: SciPy and CuPy make 1 block $A$-call ($\le m$ vecs) per iteration, whereas PyTorch (`A @ S`, `A @ X`) and JAX (`A(XPR)`, `A(X)`) make 2 block $A$-calls totaling up to $4m$ single-vector applications.
- **CuPy gap audit**: Missing SciPy 1.8–1.10 graceful exit, `restartControl`, final exact RR, triangular solves (`trsm` vs. `linalg.inv`), and missing conjugation in `linalg.inv(VBV.T)` at line 136.
