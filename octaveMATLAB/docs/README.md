# MATLAB & GNU Octave Documentation (`octaveMATLAB/docs/`)

Design specifications, historical revision changelog, and synchronization documentation for MATLAB/Octave `lobpcg.m`.

## Key Documentation Topics

- **Unified Non-Invariant Constraints Design**: Removal of legacy `CONVENTIONAL_CONSTRAINTS` / dormant `SYMMETRIC_CONSTRAINTS` branches in favor of CholeskyQR2 $Y$/$Q_C$ bases, dual residual projection $P_C$, Schur-complement preconditioner $P_T T P_T^*$, and zero-matvec basis-drift stabilization.
- **`lobpcg.m` ↔ SciPy Synchronization Matrix**: Tracking exact algorithmic parity, intentional language differences, and open upstream SciPy issues (`scipy#27264`–`scipy#27272`).
- **MATLAB vs. GNU Octave Portability Notes**: Bit-identical integer-exact congruential seeding, sparse/`single` promotion rules, silent QZ avoidance via explicit Cholesky `rayleigh_ritz`, and sub-epsilon JSON serialization in Octave.
