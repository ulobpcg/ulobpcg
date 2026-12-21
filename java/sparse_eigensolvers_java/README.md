# `sparse-eigensolvers-java` (`Lobpcg.java`)

> Historical pure-Java JVM port of the 2007 BLOPEX LOBPCG algorithm led by Merico E. Argentati at the University of Colorado Denver, providing object-oriented matrix-free sparse operator and preconditioner abstractions without native JNI dependencies.

*(Part of [`java/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Archived Google Code repository: [`code.google.com/archive/p/sparse-eigensolvers-java/`](https://code.google.com/archive/p/sparse-eigensolvers-java/) |
| **Audited Revision / Reference** | Historical Google Code archive (circa 2008–2012, `Lobpcg.java`; unmaintained) |
| **Key Authors / Maintainers** | Merico E. Argentati (University of Colorado Denver; no verified public personal GitHub handle) and collaborators |
| **License** | Open source (historical Google Code archive) |
| **Primary Publication(s)** | Algorithmic specification: A. V. Knyazev, M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov (2007), *SIAM J. Sci. Comput.* 29(5):2224–2239, DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) |

## Directory Structure

```text
sparse_eigensolvers_java/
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
| **Pencil & Precision** | Standard ($B = I$) and generalized ($B = B^* \succ 0$); real IEEE `double` (FP64) on the JVM. |
| **Operator Cost / Iter** | **1 block $A$-call, 1 block $B$-call** ($\le m$ vector apps each) via Java operator interfaces. |
| **Basis & Orthogonalization** | 2007 BLOPEX-style block orthogonalization (`Lobpcg.java`); predates explicit $W_{\mathcal{I}} \perp_B X$ safeguard. |
| **Gram Assembly & Rayleigh--Ritz** | Small $3m \times 3m$ generalized symmetric Rayleigh--Ritz on the JVM. |
| **Locking & Stopping** | 2007 BLOPEX soft locking; Euclidean residual norm stopping. |
| **Failure Recovery & Restarts** | Predates all post-2007 safeguards (no sticky explicit-Gram switch, no `condestG`, no steepest-descent drop-$P$ recovery, no operator refresh). |
| **Constraints $Y$ & Final Exact RR** | Invariant deflation constraints $Y$ only; **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | Pure-Java object-oriented sparse/matrix-free operator and preconditioner interfaces (portable across JVMs without JNI). |

## Verified Findings & Notable Limitations

- Archived and unmaintained since the Google Code era; predates every post-2007 finite-precision refinement in `lobpcg.m` and SciPy.
- Pure-JVM dense/sparse inner loops lack native BLAS-3/LAPACK throughput compared with Java 22+ Foreign Function & Memory (FFM) bindings to a C `uLOBPCG` library.

## Comparative Assessment

Historically valuable as the sole pure-Java LOBPCG port following the 2007 BLOPEX design, but unmaintained and missing all seven post-2007 stability safeguards, FP32/complex support, and non-invariant constraints $Y$.

## Adoption Recommendations for `uLOBPCG`

Preserve historical provenance here, and deliver modern JVM support via **Java 22+ Foreign Function & Memory (FFM) API bindings** calling the modernized C `uLOBPCG` core (in [`../../c/`](../../c/README.md)), optionally paired with a clean educational pure-Java reference implementing Algorithm 2.3 and unified non-invariant constraints $Y$.

## References & PDFs

- Archive: [`code.google.com/archive/p/sparse-eigensolvers-java/`](https://code.google.com/archive/p/sparse-eigensolvers-java/).
- BLOPEX 2007 paper PDF: [`../../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf`](../../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
