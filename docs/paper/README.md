# Toward Efficient and Stable LOBPCG (SIAM SISC Manuscript)

LaTeX source, BibTeX bibliography, vector `pgfplots`/`tikz` figures, reproducible benchmark driver/data, and compiled PDF for the SIAM *Journal on Scientific Computing* (SISC) style manuscript:

> **Toward Efficient and Stable LOBPCG**  
> Andrew V. Knyazev

This paper provides an implementation-oriented synthesis, historical priority accounting, and finite-precision analysis of seven post-2007 stabilization and single/mixed-precision mechanisms in `scipy.sparse.linalg.lobpcg` (including native `float32` support introduced in SciPy 1.4.0, commits dated 2019-08-09–2019-09-30, released 2019-12-16; audited at `769c3277` on 2026-09-19 and benchmarked with **SciPy 1.18.1**, **NumPy 2.5.5**, and **CPython 3.15.3**) and MATLAB/Octave `lobpcg.m` (Revisions 4.13–4.19, commits `6563c5c` through `f1c6afd`/`5edda1d` plus the audited post-`5edda1d` working-tree snapshot checksummed in Table B.2). Because it surveys the entire cross-language LOBPCG landscape underlying `github.com/ulobpcg/ulobpcg`, it is housed at the top-level [`docs/paper/`](../README.md) directory. It is organized by section number without "Part" divisions: Section 1 introduces the problem, notation, and roadmap; Section 2 reviews the 2007 BLOPEX C baseline (`blopex_abstract/krylov/lobpcg.c`) and documents all seven stabilization mechanisms with explicit literature priority and novelty checks; Section 3 compares production codes against six recent research contributions—Duersch et al. (2018), Kressner, Ma, & Shao (2023), Nottoli, Giannì, Levitt, & Lipparini (2023), Ma, Sun, Zheng, & Chen (2025), the preprint of Fattebert & Prokopenko (2026), and Zhou & Neymeyr (2026, *Numer. Linear Algebra Appl.*)—alongside a direct source-code audit of nine competing open-source LOBPCG implementations (SLEPc/PETSc, Trilinos/Anasazi, PRIMME, PyTorch, CuPy, JAX, `diaglib`, `LOBPCGEigensolver.jl`/DFTK.jl, and `IterativeSolvers.jl`), concluding every surveyed paper and every audited codebase with a **Comparative assessment** and **Adoption recommendations** for a unified next-generation LOBPCG solver; Section 4 presents reproducible benchmarks driven by `experiments/run_paper_benchmarks.m` (including matched-iterate recursive vs. true residual histories, repeated-run timing spreads, convergence flags, and a genuine-FP32 triangular-solve companion check on `MikotaPair`); Section 5 gives a trade-off matrix and future work (including porting general non-$(A,B)$-invariant linear constraints); Appendix A proves the finite-precision analytical properties (constructive implicit-Gram tightness under single-pass $B$-CholeskyQR and exact 2-/3-block $A$- and $B$-Gram drift identities for both `lobpcg.m` and SciPy); and Appendix B tabulates complete chronological source provenance for BLOPEX, SciPy, and all nine audited competing repositories (Table B.1) plus hardware, BLAS thread disclosure, and exact SHA-256 source digests (Table B.2).

General non-$(A,B)$-invariant linear constraints (supported among the surveyed codes only in `lobpcg.m` Revision 4.19) are analyzed separately in the companion manuscript `paper_constraints/` in [`lobpcg/blopex`](https://github.com/lobpcg/blopex) (currently staged at [`../../../paper_constraints/README.md`](../../../paper_constraints/README.md)).

## Directory Structure

```text
docs/paper/
├── main.tex                              Master SIAM SISC manuscript driver
├── main.pdf                              Compiled PDF (41 pages)
├── siam_sisc_preamble.tex                Standalone SIAM SISC typography & macros (5.125in x 8.25in)
├── references.bib                        Primary-verified in-scope BibTeX bibliography with commit URL entries (34 entries)
├── Makefile                              Build targets (pdf, clean, distclean)
├── .gitignore                            Excludes local_pdfs/ and temporary LaTeX/BibTeX artifacts from Git
├── local_pdfs/                           Local-only reference PDF archive (git-ignored; not synced to GitHub)
├── README.md                             This file
├── experiments/
│   ├── run_paper_benchmarks.m            Standalone MATLAB driver reproducing all Section 4 tables, matched-iterate traces, and SHA-256 digests
│   └── paper_benchmark_results.json      Archived raw per-repeat timings, 401-point matched-iterate histories, FP32-solve checks, and source SHA-256 checksums
└── sections/
    ├── 01_introduction.tex               Section 1: Context, organization, and notation
    ├── 02_production_mechanisms.tex      Section 2: 2007 BLOPEX C baseline, 7 mechanisms, priority & novelty
    ├── 03_literature_comparison.tex      Section 3: 6 recent papers & 9 audited codes (each w/ assessment & adoption recommendations), tables & TikZ taxonomy
    ├── 04_numerical_experiments.tex      Section 4: Matched-iterate attainable accuracy, 3-D Laplacian, and solver benchmarks
    ├── 05_conclusions.tex                Section 5: Trade-off matrix and future work (incl. non-invariant constraints)
    ├── A_analytical_properties.tex       Appendix A: Constructive implicit-Gram sensitivity, 2-/3-block A & B Gram drift, residual floors
    └── B_provenance_reproducibility.tex  Appendix B: Source provenance incl. 9 competing repos (Table B.1) & reproducibility/SHA-256 metadata (Table B.2)
```

## Reproducing the Benchmarks

All raw timings, matched-iterate residual histories, `dpbtrs`/`spbtrs` probes, and source SHA-256 checksums used in Section 4 and Appendix B are archived in [`experiments/paper_benchmark_results.json`](experiments/paper_benchmark_results.json) and can be regenerated with:

```powershell
& 'C:\Program Files\MATLAB\R2026b\bin\matlab.exe' `
  -sd 'C:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\ulobpcg\docs\paper\experiments' `
  -batch 'run_paper_benchmarks'
```

*(If running from a standalone `ulobpcg` checkout outside `blopex`, set `BLOPEX_LOBPCG_DIR` or pass the path to `lobpcg.m`'s directory as the third argument to `run_paper_benchmarks`.)*

## Building the PDF

Tested with **TeX Live 2023** (`pdfTeX 3.141592653-2.6-1.40.25`, `BibTeX 0.99d`), compiling cleanly with zero LaTeX, hyperref, or BibTeX warnings and zero overfull `\hbox` warnings.

**Windows PowerShell:**
```powershell
Set-Location 'c:\Users\uurun\Documents\GitHub\blopex\blopex_tools\matlab\lobpcg\ulobpcg\docs\paper'
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

**GNU Make (POSIX / MSYS2 / WSL):**
```bash
make pdf
make clean
```

## Submitting with Official `siamart` Class Files

Because SIAM's proprietary `siamart251216.cls` and `siamplain.bst` are distributed directly by SIAM rather than bundled in TeX Live, `siam_sisc_preamble.tex` provides a self-contained SIAM SISC layout matching SIAM's text block (`5.125in x 8.25in`), small-caps running headers, indented abstract/keywords/MSC block, theorem environments, and `siam.bst` citations. To compile directly against SIAM's official submission macros once placed in this directory:

1. Replace `\documentclass[10pt,twoside]{article}` and `\input{siam_sisc_preamble}` in `main.tex` with `\documentclass[review,onefignum,onetabnum]{siamart251216}` (retaining the math macros and `booktabs`/`pgfplots`/`algorithmicx` packages).
2. Switch `\bibliographystyle{siam}` to `\bibliographystyle{siamplain}`.
