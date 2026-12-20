# Contributing to uLOBPCG

Contributions of reference implementations, bug fixes, stability tests, reproducible benchmarks, documentation audits, and open-access manuscripts across any programming language are welcome.

## Directory & Naming Conventions

Every language directory (`octaveMATLAB/`, `python/`, `c/`, `cpp/`, `cuda/`, `fortran/`, `julia/`, `rust/`, `java/`) follows a consistent GitHub layout:

- `src/` — Implementation source code, patches, or minimal reproducible adapters.
- `tests/` — Deterministic unit, precision, constraint, and regression tests.
- `benchmarks/` — Reproducible accuracy and timing drivers with JSON outputs and metadata.
- `docs/` — Design notes, source-code audits, API references, and comparative assessments.
- `papers/` — Author TeX sources, BibTeX entries, and errata specific to that language.
- `pdfs/` — Open-access author manuscripts/preprints only (see Copyright Policy below).

Language-unspecified theory, pseudocode, benchmark definitions, and papers without publicly released source code belong under [`agnostic/`](agnostic/README.md).

## Reproducible Benchmarking Standards

All benchmark submissions should adhere to the experimental standards established in *Toward Efficient and Stable LOBPCG* (Appendix B):

1. **Deterministic initialization**: Use integer-exact or explicitly seeded initial vectors so results are reproducible across runtimes.
2. **Repeated timings**: Report warm-up discards plus repeated-run spreads (`median [min, max]`) rather than single isolated runs, saving raw timings to JSON.
3. **Full provenance**: Record CPU/GPU model, OS, compiler/runtime version, BLAS/LAPACK library, thread count (`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `maxNumCompThreads`), exact commit hash or SHA-256 digest of tested files, and exact preconditioner arithmetic precision.
4. **Truthful accuracy & convergence reporting**: Report both convergence flags (`failureFlag`) and accuracy gates separately, evaluate matched-iterate recursive vs. true residuals when studying drift, and verify final exact Rayleigh--Ritz residuals.

## PDF & Copyright Policy

- **Do commit**: Author-owned manuscripts, CC-licensed preprints, and open-access reports with clear redistribution rights (e.g., author arXiv PDFs when license permits).
- **Do NOT commit**: Publisher-copyrighted journal PDFs (SIAM, Elsevier, Springer, Wiley, ACM, etc.). Place those strictly inside `<dir>/pdfs/local_pdfs/`, which is excluded globally by [`.gitignore`](.gitignore), and cite them by DOI/URL in `README.md` and BibTeX.

## Keeping READMEs Synchronized

Whenever adding, moving, or modifying files in any subdirectory, update both that subdirectory's `README.md`, its parent language `README.md`, and the top-level [`README.md`](README.md) if the cross-language feature matrix changes.
