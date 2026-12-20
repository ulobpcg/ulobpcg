# Java / JVM LOBPCG Implementations (`java/`)

Native Java implementations and JVM/FFM/JNI native wrappers for **LOBPCG**.

## Directory Structure

```text
java/
├── README.md        # This overview, historical Java port audit, and JVM roadmap
├── src/             # Java reference / uLOBPCG sources or Foreign Function & Memory (FFM) bindings
├── tests/           # JUnit accuracy, precision, and constraint regression tests
├── benchmarks/      # JMH / JVM sparse eigensolver benchmark harnesses
├── docs/            # Audit of sparse-eigensolvers-java and JVM native-interoperability notes
├── papers/          # Technical notes and historical Java LOBPCG reports
└── pdfs/            # Open-access documents & git-ignored local_pdfs/
```

## Surveyed Implementations

### 1. `sparse-eigensolvers-java` (`Lobpcg.java`)
- **Archive**: [Google Code Archive — `sparse-eigensolvers-java`](https://code.google.com/archive/p/sparse-eigensolvers-java/) (led by M. E. Argentati and collaborators, University of Colorado Denver).
- **Key Author**: Merico E. Argentati (University of Colorado Denver; no verified public personal GitHub handle).
- **Overview**: Historical pure-Java port of the 2007 BLOPEX LOBPCG algorithm (`Lobpcg.java`) for sparse symmetric generalized eigenproblems on the JVM, following the original BLOPEX one-block-call formulation with `double` precision and invariant deflation.

### 2. JVM Native Bridges (JNI / Java 22+ FFM API)
- Modern high-performance JVM scientific workloads (Java, Scala, Kotlin) commonly interface with C/C++ BLAS/LAPACK or BLOPEX/PRIMME/SLEPc via JNI or Java's Foreign Function & Memory (FFM) API (`java.lang.foreign`), avoiding pure-JVM dense/sparse overhead on large problems.

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

- **Historical Status**: `sparse-eigensolvers-java` is archived and predates all post-2007 stabilization mechanisms (no $W \perp_B X$ safeguard, no sticky explicit-Gram switching, no single-precision support, no steepest-descent drop-$P$ recovery, no final exact Rayleigh--Ritz, and no non-invariant constraints $Y$).
- **Adoption Targets in `java/`**:
  1. Preserve historical documentation and migration notes for `sparse-eigensolvers-java`.
  2. Provide thin, idiomatic **Java FFM API bindings** to the modernized C `uLOBPCG` core (in [`../c/`](../c/README.md)) alongside an optional pure-Java educational reference implementation adhering to Algorithm 2.3 and unified non-invariant constraints $Y$.
