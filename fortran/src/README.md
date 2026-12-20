# Fortran Sources (`fortran/src/`)

Modern Fortran 95/2003/2008 `uLOBPCG` modules, BLAS/LAPACK interfaces, and shifted CholeskyQR2 + Gram--Schmidt fallback routines.

## Audited & Tracked Upstream Fortran Codebases

- **`diaglib` (CFOUR)**: [`Molecolab-Pisa/diaglib`](https://github.com/Molecolab-Pisa/diaglib/blob/81bf1c29/src/fortran/lobpcg_driver.f90) (`lobpcg_driver.f90`, `dgl_orthogonalizations.f90`; commit `81bf1c29`, 2026-09-18).
- **ABINIT**: [`abinit/abinit`](https://github.com/abinit/abinit) (`lobpcgwf`, `xg_lobpcg` with 3-level MPI + GPU offload).
- **Octopus**: [`octopus-code/octopus`](https://gitlab.com/octopus-code/octopus) (`eigensolver_lobpcg`).
- **Additional Fortran packages**: `PHAML` (NIST adaptive FEM), `MFDn` (nuclear structure), `Platypus-QM`.
