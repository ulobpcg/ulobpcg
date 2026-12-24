# MATLAB & GNU Octave Documentation (`octaveMATLAB/docs/`)

Design specifications, historical revision changelog, and synchronization documentation for MATLAB/Octave `lobpcg.m`. For BLOPEX `lobpcg.m`, they are in [`../blopex_lobpcg_m/README.md`](../blopex_lobpcg_m/README.md) (sections *Algorithm Improvements* and *Synchronization with SciPy*), in the help text of [`lobpcg.m`](../blopex_lobpcg_m/src/lobpcg.m), and in its [audit](../blopex_lobpcg_m/docs/audit_rev_4_19_f1c6afd.md).

## Key Documentation Topics

- **Unified Non-Invariant Constraints Design**: Removal of legacy `CONVENTIONAL_CONSTRAINTS` / dormant `SYMMETRIC_CONSTRAINTS` branches in favor of CholeskyQR2 $Y$/$`Q_C`$ bases, dual residual projection $P_C$, Schur-complement preconditioner $P_T T P_T^\ast$, and zero-matvec basis-drift stabilization.
- **`lobpcg.m` ↔ SciPy Synchronization Matrix**: Tracking exact algorithmic parity, intentional language differences, and SciPy issues (`scipy#27264`–`scipy#27272`, fixed by `scipy#27283`; `scipy#27325`, in `scipy#27345`).
- **MATLAB vs. GNU Octave Portability Notes**: Bit-identical integer-exact congruential seeding, sparse/`single` promotion rules, silent QZ avoidance via explicit Cholesky `rayleigh_ritz`, and sub-epsilon JSON serialization in Octave.
