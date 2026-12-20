# Fortran LOBPCG Implementations (`fortran/`)

Modern Fortran (90/95/2003/2008) implementations, quantum-chemistry and electronic-structure drivers, benchmarks, and audits for **LOBPCG**.

## Directory Structure

```text
fortran/
├── README.md        # This overview, Fortran codebase audits, and adoption roadmap
├── src/             # Fortran 95/2008 reference / uLOBPCG modules and BLAS/LAPACK interfaces
├── tests/           # Fortran unit, generalized-pencil, and tight-tolerance regression tests
├── benchmarks/      # Quantum chemistry, DFT, and sparse PDE Fortran benchmark drivers
├── docs/            # Source-code audits (diaglib, ABINIT, Octopus, PHAML) & Fortran API notes
├── papers/          # Papers anchored in Fortran LOBPCG implementations
└── pdfs/            # Open-access manuscripts & git-ignored local_pdfs/
```

## Audited & Surveyed Open-Source Implementations

### 1. `diaglib` (Fortran 95, interfaced with CFOUR)
- **Repository**: [`Molecolab-Pisa/diaglib`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90) (`lobpcg_driver.f90` and `dgl_orthogonalizations.f90`; audited at commit `81bf1c29`, 2026-09-18, lines 10–19, 279–280, 311–464).
- **Key Authors / Maintainers**: Tommaso Nottoli ([`@tnottoli`](https://github.com/tnottoli)), Ivan Giannì ([`@i-gianni`](https://github.com/i-gianni), primary committer), Antoine Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), Filippo Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)), Felix Broecker ([`@FelixBroecker`](https://github.com/FelixBroecker)).
- **Publication**: T. Nottoli, I. Giannì, A. Levitt, & F. Lipparini, *A Robust, Open-Source Implementation of the Locally Optimal Block Preconditioned Conjugate Gradient for Large Eigenvalue Problems in Quantum Chemistry*, *Theor. Chem. Acc.* 142(8):69 (2023), DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y) (`arXiv:2305.06668v1`).
- **Architecture**: **1 block $A$-call, 1 block $B$-call ($\le m$ vecs each)**; Hetmaniuk–Lehoucq mutually orthogonal basis $V = [X, W, P]$ with single tolerance $\tau_{\mathrm{ortho}} = 2\varepsilon_{\mathrm{mach}}$; shifted iterated CholeskyQR2 ($\alpha = 100\varepsilon_{\mathrm{mach}}$, multiplied by 10 on retry, up to 4 passes) with automatic **modified Gram--Schmidt fallback** whenever Cholesky growth exceeds `max_growth_cd = 1e10` or 3 passes; standard dense RR (`dsyev`, line 337); dual RMS and max-entry residual checks with in-order soft locking; explicit finiteness checks (`dgl_check_finite`, line 334); eigenvalue-shift injection (`precnd_shift`, line 450). Cut Full-CI water memory from 356 GB (Davidson) to 55 GB ($n = 1.84 \times 10^7, m = 50$).
- **Limitations**: Real `float64` only; single-pass $B$-CholeskyQR in generalized branch (`b_ortho`, line 318); no linear constraints $Y$; no drop-$P$ recovery; no final exact RR.

### 2. ABINIT (`abinit/abinit`)
- **Repository**: [`abinit/abinit`](https://github.com/abinit/abinit) (`lobpcgwf`, `xg_lobpcg`, Fortran 90/2003 with MPI + OpenMP/GPU acceleration).
- **Key Authors / Maintainers**: Marc Torrent ([`@mtorrent`](https://github.com/mtorrent)), Lucas Baguet ([`@lbaguet`](https://github.com/lbaguet)), Marc Sarraute ([`@marcsrt`](https://github.com/marcsrt)); 2008 paper co-author Andrew V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)); François Bottin, Stéphane Leroux, Gilles Zérah, Xavier Gonze, and Jordan Bieder develop primarily on institutional GitLab (no verified public personal GitHub handles).
- **Key Publication**: F. Bottin, S. Leroux, A. Knyazev, & G. Zérah, *Large Scale Ab Initio Calculations Based on Three Levels of Parallelization*, *Comput. Mater. Sci.* 42(2):329–336 (2008), DOI [`10.1016/j.commatsci.2007.07.019`](https://doi.org/10.1016/j.commatsci.2007.07.019).
- **Overview**: Pioneered three-level MPI parallelization (k-points, bands/blocks, FFT/plane-waves) of LOBPCG for plane-wave and PAW Kohn--Sham DFT, later modernized with GPU/ROCm support and block-orthogonalized `xg_lobpcg`.

### 3. Octopus (`octopus-code/octopus`)
- **Repository**: [`octopus-code/octopus`](https://gitlab.com/octopus-code/octopus) (`eigensolver_lobpcg`, Fortran 90/2003 with MPI/OpenMP/GPU).
- **Key Authors / Maintainers**: Xavier Andrade ([`@xavierandrade`](https://github.com/xavierandrade)), Nicolas Tancogne-Dejean ([`@nicolastd`](https://github.com/nicolastd)).
- **Overview**: Real-space grid DFT and TDDFT code deploying LOBPCG as a primary Kohn--Sham ground-state eigensolver.

### 4. Additional Fortran Codes Using LOBPCG
- **PHAML** (NIST — Parallel Hierarchical Adaptive MultiLevel software, W. F. Mitchell — no verified public personal GitHub handle): Fortran adaptive FEM package interfacing with BLOPEX LOBPCG for elliptic PDE eigenproblems.
- **MFDn** (Many-Fermion Dynamics — nuclear structure): Large-scale Fortran/MPI configuration-interaction nuclear physics code using LOBPCG / block Lanczos for extreme eigenstates.
- **Platypus-QM**: Fortran quantum-mechanics code utilizing LOBPCG for large Hamiltonian diagonalization.

## Comparative Assessment & Adoption Recommendations for `uLOBPCG`

1. **Adopt `diaglib`'s shifted CholeskyQR2 + growth-monitored Gram--Schmidt fallback**: Eliminates the $O(u\,\kappa^2)$ orthogonality ceiling of single-pass CholeskyQR while staying BLAS-3 fast on well-conditioned iterations (scaling `max_growth_cd` appropriately for `real32` / `single` precision).
2. **Adopt `diaglib`'s eigenvalue-shift injection (`precnd_shift`) and explicit finiteness checks (`dgl_check_finite`)**: Passing $-\lambda_j$ into the preconditioner callback supports Davidson-style shifted diagonal/block-Jacobi preconditioners cleanly, while pre-LAPACK finiteness checks prevent silent NaN/Inf crashes.
3. **Strengthen the generalized & single-precision Fortran path**: Pair `diaglib`'s clean Fortran 95/2008 module structure with `lobpcg.m` Rev. 4.19's sticky explicit-Gram generalized fallback, `real32`/`real64`/`complex` generic interfaces, unified non-invariant constraints $Y$, and final exact Rayleigh--Ritz postprocessing.
