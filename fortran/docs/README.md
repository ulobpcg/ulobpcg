# Fortran Documentation (`fortran/docs/`)

Direct source-code audits (`diaglib`, `ABINIT`, `Octopus`) and Fortran module design specifications.

## Key Audit Highlights (`diaglib`, `81bf1c29`)

- Shifted iterated CholeskyQR2 ($\alpha = 100\varepsilon_{\mathrm{mach}}$, $10\times$ retry scaling, up to 4 passes) + modified Gram--Schmidt fallback when Cholesky growth $> 10^{10}$ or $> 3$ passes (`dgl_orthogonalizations.f90:10–19`).
- Explicit finiteness check (`dgl_check_finite`, line 334), dual RMS/max residual convergence checks with in-order soft locking (`lines 279–280, 369–384`), and eigenvalue-shift injection (`precnd_shift`, line 450).
- Identified gaps to address in Fortran `uLOBPCG`: add `real32`/complex generics, generalized explicit-Gram fallback (`b_ortho`), drop-$P$ recovery, non-invariant constraints $Y$, and final exact Rayleigh--Ritz.
