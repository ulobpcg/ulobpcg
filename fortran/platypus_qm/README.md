# Platypus-QM (Massively Parallel QM/MM Fortran LOBPCG)

*(Part of [`fortran/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Source code not publicly available; audited from Y. Takano, K. Nakata, Y. Yonezawa, & H. Nakamura (2016), *J. Comput. Chem.* 37(12):1125–1132, DOI [`10.1002/jcc.24318`](https://doi.org/10.1002/jcc.24318) (PMC4825406, Sect. "Diagonalization") |
| **Authors / Maintainers** | Yu Takano, Kensuke Nakata, Yohsuke Yonezawa, Haruki Nakamura |
| **License** | Open-access article (PMC4825406); software unavailable publicly |
| **Primary Publication(s)** | Y. Takano et al. (2016), *J. Comput. Chem.* 37(12):1125–1132, DOI [`10.1002/jcc.24318`](https://doi.org/10.1002/jcc.24318) |

## LOBPCG Algorithmic Setup Implemented

*(Code unavailable publicly, and PMC4825406 does not publish explicit LOBPCG pseudocode or equations; only verified published algorithmic facts are reported below without speculation.)*

- **Problem & Precision**: Smallest $m$ eigenpairs of **standard ($B = I$) real symmetric** CASCI / electronic-structure Hamiltonians in IEEE `double precision` (FP64), paired with dense `eigen_sx` (EigenExa) when subproblems are small (Takano et al., 2016, PMC4825406).
- **Trial Subspace & Operator Cost/Iter**: Standard three-block $[X, W, P]$ LOBPCG chosen specifically for its fixed $3m$-vector memory footprint relative to growing Davidson subspaces, with diagonal Hamiltonian preconditioning and MD-step warm starts from prior Born--Oppenheimer trajectory eigenvectors.
- **Orthogonalization, Gram Assembly, Stabilization, Constraints & Postprocessing**: **Not documented in PMC4825406 and source code is not publicly accessible** — exact choices of orthogonalizer, explicit-Gram switching, locking, restart recovery, and final Rayleigh--Ritz cannot be independently verified.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- Publish the LOBPCG source or document its orthogonalization, Gram assembly, locking, and restart safeguards so finite-precision stability can be audited.
- Ensure explicit $W_{\mathcal{I}} \perp X$, rank-revealing/shifted CholeskyQR2 fallback, drop-$P$ recovery, and final exact Rayleigh--Ritz are present (critical for tight MD warm starts where initial residuals are small).

### Missing Functionality
- Open-source availability, generalized pencils $B \succ 0$, single/mixed precision, and linear constraints $Y$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Include **trajectory / continuation warm-start tests** (tightly correlated sequential eigenproblems where $X^{(0)}$ is already close to $X^\star$) to stress-test explicit-Gram activation on iteration 1.
- **Do not adopt**: Unaudited black-box eigensolver implementations.

## References & PDFs

- Y. Takano et al. (2016), DOI [`10.1002/jcc.24318`](https://doi.org/10.1002/jcc.24318), PMC [`PMC4825406`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4825406/).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
