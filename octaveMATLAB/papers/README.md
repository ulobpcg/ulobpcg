# MATLAB & GNU Octave Papers (`octaveMATLAB/papers/`)

Publications and LaTeX manuscript notes anchored directly in MATLAB/Octave LOBPCG implementations.

## Primary References

- **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Toward Efficient and Stable LOBPCG* (SIAM SISC style, 50 pages) — housed at the top-level [`../../docs/paper/`](../../docs/paper/README.md) ([PDF](../../docs/paper/main.pdf)); documents `lobpcg.m` Revisions 4.13–4.19 alongside SciPy and 20 competing open-source codebases.
- **A. V. Knyazev (2026)**, *Non-Invariant Linear Constraints in LOBPCG* (SIAM SISC style, 15 pages) — formal theory and 18-case MATLAB/Octave benchmarks for `lobpcg.m` Revision 4.19; kept locally in `docs/paper_constraints/` (git-ignored) until publication.
- **M. Zhou & K. Neymeyr (2026)**, *Toward Genuine Efficiency and Cluster Robustness of Preconditioned CG-like Eigensolvers*, *Numer. Linear Algebra Appl.* 33(2):e70078, DOI [`10.1002/nla.70078`](https://doi.org/10.1002/nla.70078) (`arXiv:2601.04429v1`) — MATLAB single-vector `LOPCGa`/`TPCGa` experiments comparing against `lobpcg.m`.
