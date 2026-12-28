# Cross-Language Documentation (`docs/`)

Repository-wide manuscripts, architectural specifications, terminology standards, comparative feature matrices, and benchmark protocols for **`uLOBPCG`**.

## Umbrella Manuscript (`docs/paper/`)

- **[`paper/`](paper/README.md)** ([`paper/main.pdf`](paper/main.pdf); [`paper/main.tex`](paper/main.tex)): **Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Toward Efficient and Stable LOBPCG* (SIAM SISC style). Housed directly in top-level `docs/paper/` because it documents and compares the entire cross-language LOBPCG ecosystem represented in `ulobpcg/`—covering the seven post-2007 stabilization mechanisms in SciPy and `lobpcg.m`, six recent research papers, direct source-code audits of **20 competing open-source implementations** with two-part split recommendations (specific-code architectural/numerical improvements vs.\ missing functionality, and `uLOBPCG` Python and Octave/MATLAB prototypes), formal finite-precision proofs (Appendix A), reproducible benchmarks and matched-iterate histories ([`paper/experiments/`](paper/experiments/run_paper_benchmarks.m)), and source/SHA-256 provenance (Appendix B).
- `paper_constraints/` (local only, git-ignored): *Non-Invariant Linear Constraints in LOBPCG*, the companion manuscript, kept in local clones until publication.

## Planned & Active Architecture Documents

1. **Ultimate LOBPCG (`uLOBPCG`) Specification** — Consolidated design blueprint combining:
   - The seven post-2007 stabilization mechanisms of SciPy and `lobpcg.m` Revision 4.19 (Section 2 of *Toward Efficient and Stable LOBPCG*).
   - Unified primal–dual non-$`(A,B)`$-invariant linear constraints $Y^* B x = 0$ (*Non-Invariant Linear Constraints in LOBPCG*).
   - Selective rank-revealing orthogonalization (`svqbDrop`, shifted CholeskyQR2, modified Gram--Schmidt, rank-revealing SVD/pivoted-QR truncation) behind a pluggable `OrthoManager` interface.
   - Backward-stable scale-invariant stopping, soft locking that iterates a column again once its residual norm exceeds $\tau$, block-windowed hard locking with guard vectors, and optional temporal augmentation.
   - Portable mixed precision (FP32 warm starts, FP32/BF16 preconditioners, optional `FP32xFP32->FP64` Gram accumulation), preallocated stateful iterators, static-shape JIT/GPU execution, and adjoint differentiation hooks.
2. **Unified Operator-Cost Accounting Standard** — All cross-codebase comparisons report *both* block operator calls per iteration and maximum equivalent single-vector applications (for example, `1 A, 1 B (<= m vecs each)` vs. `2 A (<= 4m vecs)` in JAX/PyTorch/SLEPc).
3. **Cross-Language Benchmark Protocol** — Deterministic seed definitions, exact reference eigenspace rules ($e_{\mathrm{sub}}(X, Q_{\mathrm{ref}}) = m^{-1/2}\lVert X - Q_{\mathrm{ref}}(Q_{\mathrm{ref}}^* X) \rVert_F$ with full degenerate eigenspace $d_{\mathrm{ref}}$), matched-iterate recursive vs. true residual tracing, repeated-run timing spreads, and BLAS/thread disclosure rules.
4. **Synchronization Tracker (`lobpcg.m` ↔ SciPy ↔ uLOBPCG)** — Tracking parity across MATLAB/Octave, SciPy (including `scipy#27264`–`scipy#27272`, fixed by `scipy#27283`, and `scipy#27325` / `scipy#27345`), C/C++, Julia, Fortran, and Rust ports.

## Related Directories

- Language-specific design notes and source-code audits live inside each `<language>/docs/` folder.
- Mathematical proofs, perturbation identities, and language-agnostic literature reviews live in [`../agnostic/`](../agnostic/README.md).
