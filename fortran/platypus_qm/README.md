# Platypus-QM (Massively Parallel QM/MM Fortran LOBPCG)

> Fortran/MPI massively parallel QM/MM molecular-dynamics engine utilizing LOBPCG for large-scale CASCI and electronic-structure Hamiltonian diagonalization on leadership supercomputers (e.g., the K computer).

*(Part of [`fortran/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Academic/supercomputing distribution (not publicly mirrored on GitHub) |
| **Audited Revision / Reference** | Documented from Y. Takano, K. Nakata, Y. Yonezawa, & H. Nakamura, *J. Comput. Chem.* 37(12):1125–1132 (2016), DOI [`10.1002/jcc.24318`](https://doi.org/10.1002/jcc.24318) (PMC4825406) |
| **Key Authors / Maintainers** | Yu Takano, Kensuke Nakata, Yohsuke Yonezawa, Haruki Nakamura |
| **License** | Open-access article (PMC4825406); software distributed separately |
| **Primary Publication(s)** | Y. Takano, K. Nakata, Y. Yonezawa, & H. Nakamura, *Development of Massive Multilevel Molecular Dynamics Simulation Program, Platypus*, *J. Comput. Chem.* 37(12):1125–1132 (2016), DOI [`10.1002/jcc.24318`](https://doi.org/10.1002/jcc.24318) |

## Directory Structure

```text
platypus_qm/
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
| **Pencil & Precision** | Standard real symmetric electronic-structure / CASCI Hamiltonians ($B = I$); IEEE `double precision` (FP64). |
| **Operator Cost / Iter** | **1 block $A$-call** ($\le m$ states) per step with diagonal Hamiltonian preconditioning. |
| **Basis & Orthogonalization** | Block orthogonalization over distributed MPI state/determinant partitions. |
| **Gram Assembly & Rayleigh--Ritz** | Small $3m \times 3m$ dense Rayleigh--Ritz per step (keeping fixed $3m$ vector memory footprint vs. growing Davidson subspaces). |
| **Locking & Stopping** | Eigenpair residual convergence tailored to QM/MM Born--Oppenheimer MD steps (reusing prior MD step eigenstates as warm starts). |
| **Failure Recovery & Restarts** | Domain-specific MD warm-start loop; detailed post-2007 stabilization mechanisms are not publicly documented. |
| **Constraints $Y$ & Final Exact RR** | No general non-invariant constraints $Y$ or final exact RR documented. |
| **Parallelism & API** | Fortran + MPI+OpenMP massively parallel QM/MM engine scaled on the RIKEN K computer. |

## Verified Findings & Notable Limitations

- Confirms LOBPCG's fixed $3m$-vector memory advantage over Davidson for large CASCI/QM-MM trajectories where prior-step wavefunctions provide accurate warm starts.
- Source code is not publicly inspectable, so numerical stability details (orthogonalizer, explicit Gram switching, drop-$P$ recovery) cannot be independently verified.

## Comparative Assessment

Historically notable early adoption of LOBPCG in massively parallel biomolecular QM/MM (preceding `diaglib` 2023), but lacks open-source availability and documented post-2007 finite-precision safeguards.

## Adoption Recommendations for `uLOBPCG`

Use `diaglib` ([`../diaglib/`](../diaglib/README.md)) and `uLOBPCG` as the open, audited Fortran quantum-chemistry standard, incorporating Platypus-QM's **MD-trajectory warm-start reuse** in benchmark workflows.

## References & PDFs

- Y. Takano et al. (2016), *J. Comput. Chem.* 37(12):1125–1132, DOI [`10.1002/jcc.24318`](https://doi.org/10.1002/jcc.24318), PMC [`PMC4825406`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4825406/).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
