# MFDn (Many-Fermion Dynamics — Nuclear Structure LOBPCG)

> Large-scale Fortran/MPI+OpenMP nuclear configuration-interaction code replacing single-vector Lanczos with block LOBPCG over symmetric Compressed Sparse Blocks (CSB) SpMM and diagonal/block-diagonal preconditioners.

*(Part of [`fortran/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Collaboration-distributed nuclear physics codebase (not publicly mirrored on GitHub) |
| **Audited Revision / Reference** | Audited from M. Shao, H. M. Aktulga, C. Yang, E. G. Ng, P. Maris, & J. P. Vary, `arXiv:1609.01689v3` (*Comput. Phys. Commun.* 222:1–13, 2018) |
| **Key Authors / Maintainers** | Meiyue Shao ([`@myshao`](https://github.com/myshao)), H. Metin Aktulga, Chao Yang ([`@chaolbl`](https://github.com/chaolbl)), Esmond G. Ng, Pieter Maris, James P. Vary |
| **License** | Collaboration software; arXiv non-exclusive PDF in git-ignored `pdfs/local_pdfs/` |
| **Primary Publication(s)** | M. Shao, H. M. Aktulga, C. Yang, E. G. Ng, P. Maris, & J. P. Vary, *Accelerating Nuclear Configuration Interaction Calculations through a Preconditioned Block Iterative Eigensolver*, *Comput. Phys. Commun.* 222:1–13 (2018), DOI [`10.1016/j.cpc.2017.09.004`](https://doi.org/10.1016/j.cpc.2017.09.004) (`arXiv:1609.01689`) |

## Directory Structure

```text
mfdn/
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
| **Pencil & Precision** | **Standard ($B = I$) real symmetric** giant sparse CI Hamiltonians ($n$ up to $10^9\text{--}10^{10}$); IEEE `double` (FP64) vectors with optional `float32` matrix storage. |
| **Operator Cost / Iter** | **1 block $A$-call** ($\le m$ vecs) exploiting symmetric **Compressed Sparse Blocks (CSB)** SpMM (halving matrix memory bandwidth vs. single-vector SpMV in Lanczos). |
| **Basis & Orthogonalization** | Hetmaniuk--Lehoucq / Duersch-style block orthogonalization (`svqb`/CholeskyQR) over 2-D MPI processor grids. |
| **Gram Assembly & Rayleigh--Ritz** | Explicit small $3m \times 3m$ Rayleigh--Ritz via LAPACK/ScaLAPACK. |
| **Locking & Stopping** | Soft locking with guard vectors for clustered nuclear ground/excited states. |
| **Failure Recovery & Restarts** | Rank-revealing orthogonalization safeguards (precursor to Duersch et al. 2018); omits sticky FP32 explicit-Gram switching. |
| **Constraints $Y$ & Final Exact RR** | No general non-invariant linear constraints $Y$; no final exact Rayleigh--Ritz documented. |
| **Parallelism & API** | Hybrid MPI (2-D matrix topology) + OpenMP Fortran 90/2003, achieving **$2\text{--}3\times$ speedup over Lanczos** on Cray XC30 with diagonal/block-diagonal preconditioners. |

## Verified Findings & Notable Limitations

- Demonstrates that block SpMM arithmetic intensity (CSB format) + lightweight diagonal/block-diagonal preconditioning lets LOBPCG beat Lanczos by $2\text{--}3\times$ even on memory-bandwidth-bound extreme-scale nuclear CI Hamiltonians.
- Highlights the benefit of storing massive sparse matrices in `float32` while maintaining FP64 vectors and Gram arithmetic.

## Comparative Assessment

Strong domain validation of LOBPCG's BLAS-3 SpMM advantage over Lanczos at leadership-class MPI+OpenMP scale, predating and motivating Duersch et al. (2018), though specialized to standard real CI Hamiltonians ($B = I$) and not publicly released.

## Adoption Recommendations for `uLOBPCG`

Adopt MFDn's **symmetric block-SpMM (CSB/BCSR) memory-bandwidth optimization** and **optional FP32 sparse-matrix storage with FP64 multivectors** in large-scale `uLOBPCG` benchmarks and HPC backends.

## References & PDFs

- M. Shao et al. (2018), *Comput. Phys. Commun.* 222:1–13, DOI [`10.1016/j.cpc.2017.09.004`](https://doi.org/10.1016/j.cpc.2017.09.004), `arXiv:1609.01689`.
- Local reference PDF (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/shao2018_mfdn_lobpcg_arxiv_1609.01689.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
