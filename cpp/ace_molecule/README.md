# ACE-Molecule (Real-Space Quantum Chemistry / Trilinos Anasazi + GPU LOBPCG)

> Open-source C++ real-space Lagrange-sinc Kohn--Sham DFT package developed at KAIST that pairs distributed Trilinos `Epetra`/`Anasazi` LOBPCG with custom GPU acceleration for large molecular Hamiltonians.

*(Part of [`cpp/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Institutional GitLab (`aceteam.kaist.ac.kr`, GPL; not mirrored on GitHub) |
| **Audited Revision / Reference** | Documented from Kang et al., *J. Chem. Phys.* 152:124110 (2020), DOI [`10.1063/5.0002959`](https://doi.org/10.1063/5.0002959) |
| **Key Authors / Maintainers** | Sungwoo Kang, Jeheon Woo, Jaewook Kim, Hyeonsu Kim, Yongjun Kim, Jaechang Lim, Sunghwan Choi, Woo Youn Kim (KAIST) |
| **License** | GPL |
| **Primary Publication(s)** | S. Kang et al., *ACE-Molecule: An Open-Source Real-Space Quantum Chemistry Package*, *J. Chem. Phys.* 152(12):124110 (2020), DOI [`10.1063/5.0002959`](https://doi.org/10.1063/5.0002959) |

## Directory Structure

```text
ace_molecule/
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
| **Pencil & Precision** | Standard real symmetric Kohn--Sham Hamiltonian ($B = I$ on orthogonal Lagrange-sinc grids); IEEE `double` (FP64). |
| **Operator Cost / Iter** | **1 block $A$-call** ($\le m$ orbitals) via sparse/separable kinetic + nonlocal pseudopotential operator application. |
| **Basis & Orthogonalization** | Delegates CPU distributed orthogonalization to Trilinos/Anasazi `LOBPCG` (Hetmaniuk--Lehoucq full ortho SVQB/DGKS) with custom GPU-offloaded kernels for dominant matvec/ortho bottlenecks. |
| **Gram Assembly & Rayleigh--Ritz** | Explicit Rayleigh--Ritz via Anasazi (`KK, MM`) / LAPACK. |
| **Locking & Stopping** | Anasazi `LOBPCGSolMgr` hard locking tailored to SCF orbital tolerances (progressively tightened across outer SCF steps). |
| **Failure Recovery & Restarts** | Inherits Anasazi's `LOBPCG` recovery behavior (see [`../trilinos_anasazi/`](../trilinos_anasazi/README.md)). |
| **Constraints $Y$ & Final Exact RR** | Invariant deflation via Anasazi `auxVecs_` (core/occupied orbitals); no final exact RR. |
| **Parallelism & API** | C++ with MPI (`Trilinos/Epetra`), OpenMP, and CUDA GPU offload. |

## Verified Findings & Notable Limitations

- Illustrates a real-world scientific application where LOBPCG is the primary SCF computational bottleneck and where separable 3-D Lagrange-sinc operators benefit strongly from 1-block-call SpMM and GPU offloading.
- Dynamic SCF tolerance tightening makes stateful workspace reuse and warm-starting from previous SCF orbitals essential.

## Comparative Assessment

Demonstrates production adoption of Trilinos/Anasazi LOBPCG in real-space quantum chemistry, inheriting Anasazi's strengths (1-block-call HL orthogonalization) and limitations (no FP32/mixed-precision SCF warm starts, no recovery under `Full Ortho = true`, no final exact RR).

## Adoption Recommendations for `uLOBPCG`

Ensure C++ `uLOBPCG` provides clean **warm-started SCF continuation interfaces** (reusing preallocated multivectors and dynamically tightening tolerances across outer SCF iterations, plus optional FP32 early-SCF → FP64 final-SCF mixed precision).

## References & PDFs

- S. Kang et al. (2020), *J. Chem. Phys.* 152:124110, DOI [`10.1063/5.0002959`](https://doi.org/10.1063/5.0002959).
- See also [`../trilinos_anasazi/README.md`](../trilinos_anasazi/README.md) for the underlying Anasazi solver audit.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
