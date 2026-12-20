# MATLAB & GNU Octave Tests (`octaveMATLAB/tests/`)

Deterministic unit, numerical-stability, and input-format consistency test suites verified on **MATLAB R2026b** and **GNU Octave 10.2.0**.

## Reference Test Suites (from `lobpcg/blopex`)

- **`test_lobpcg.m`** (74 tests passing in both MATLAB R2026b and GNU Octave 10.2.0): Covers standard/generalized pencils, real/complex `double` and `single`, invariant and non-invariant constraints (including ill-conditioned $Y$ and forced-iteration stability), residual histories, convergence flags, steepest-descent restarts, and invalid-input error paths.
- **`test_lobpcg_input_formats.m`** (36 passed in MATLAB R2026b; 30 passed, 6 MATLAB-only `codistributed`/format cases skipped in GNU Octave 10.2.0): Verifies numerical consistency across full, sparse, function-handle, char-name, mixed-precision, constrained, and `codistributed` inputs.

## Planned `uLOBPCG` Test Additions

- Rank-revealing fallback tests ($m \ge 100$, $\kappa_2(B) \ge 10^6$).
- Tighter soft-locking margin ($0.1\tau$) regression tests on degenerate $50^3$ 3-D Laplacians.
- Condition-triggered operator-refresh parity tests preserving $P_{\mathcal{I}}$.
