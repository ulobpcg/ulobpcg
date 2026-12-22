# Java / JVM LOBPCG Implementations (`java/`)

Native Java implementations and JVM Foreign Function & Memory (FFM) / JNI native wrappers for **LOBPCG**.

## Directory Structure

```text
java/
├── README.md                 # This overview, historical Java audit, and JVM roadmap
├── src/                      # Unified uLOBPCG Java FFM bindings and reference sources
├── tests/                    # JUnit accuracy, precision, and constraint regression tests
├── benchmarks/               # JMH / JVM sparse eigensolver benchmark harnesses
├── docs/                     # Audit of sparse-eigensolvers-java and Java 22+ FFM notes
├── papers/                   # Technical notes and historical Java LOBPCG reports
├── pdfs/                     # Open-access documents & git-ignored local_pdfs/
└── sparse_eigensolvers_java/ # Historical Google Code pure-Java 2007 BLOPEX port (`Lobpcg.java`)
```

*(Every implementation subdirectory uses the uniform layout `src/`, `tests/`, `benchmarks/`, `docs/`, `papers/`, `pdfs/`.)*

## Audited Open-Source Implementation

| Implementation | Audited Source / Archive | Key Author | Op. Cost / Iter (calls / vecs) | Basis Ortho. | Gram / RR & Precision | Constraints $Y$ / Final Exact RR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [**`sparse-eigensolvers-java`**](sparse_eigensolvers_java/README.md) | [Google Code SVN Archive](https://storage.googleapis.com/google-code-archive-source/v2/code.google.com/sparse-eigensolvers-java/source-archive.zip) (`Lobpcg.java`, `01.1`, 882 lines, 2012) | Merico E. Argentati (CU Denver) | 1 $A$, 1 $B$ ($\le m$ each) | **$W \perp_B X$** (L519–530) + 1-pass `setOrthCholesky` | Implicit diag. + **`null` `gramXBR`** + mixed Gram + MTJ/netlib-java `DSYGV` (dead `restartFlag`, ignores `info`, `Math.pow` & `System.exit` bugs) | Invariant $Y$ / No |

## Comparative Assessment & Adoption Roadmap for `uLOBPCG`

1. **Preserve historical provenance** for `sparse-eigensolvers-java`, which predates all seven post-2007 stabilization mechanisms, `float32`/complex support, and non-invariant constraints $Y$.
2. **Deliver modern JVM performance via Java 22+ FFM API (`java.lang.foreign`)** binding cleanly to the modernized C `uLOBPCG` core (in [`../c/`](../c/README.md)), avoiding pure-JVM BLAS overhead while retaining an optional pure-Java educational reference implementing Algorithm 2.3 and unified non-invariant constraints $Y$.
