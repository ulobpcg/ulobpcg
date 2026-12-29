# MATLAB & GNU Octave Tests (`octaveMATLAB/tests/`)

Deterministic unit, numerical-stability, and input-format consistency test suites verified on **MATLAB R2026b** and **GNU Octave 10.2.0**.

## Reference Test Suites ([`../blopex_lobpcg_m/tests/`](../blopex_lobpcg_m/tests/README.md))

- **`test_lobpcg.m`** (87 tests passing in both MATLAB R2026b and GNU Octave 10.2.0): Covers standard/generalized pencils, real/complex `double` and `single`, small-$n$ dense fallback ($n - s < 5k$, standard/generalized/constrained), optional non-Hermitian Gram warnings (`verbosityLevel > 0`), invariant and non-invariant constraints (including ill-conditioned $Y$ and forced-iteration stability), running out of space (1-D Laplacian, perturbed projectors), going on past convergence with a large norm of $A$, the attainable accuracy for a scaled $A$ and for nearly dependent initial vectors, converged vectors that iterate again (double eigenvalues), residual histories, the memory report of `verbosityLevel` 2, convergence flags, steepest-descent restarts, and invalid-input error paths.
- **`test_lobpcg_input_formats.m`** (36 passed in MATLAB R2026b; 30 passed, 6 MATLAB-only `codistributed`/format cases skipped in GNU Octave 10.2.0): Verifies numerical consistency across full, sparse, function-handle, char-name, mixed-precision, constrained, and `codistributed` inputs.

## Planned `uLOBPCG` Test Additions

- Rank-revealing fallback tests ($m \ge 100$, $\kappa_2(B) \ge 10^6$).
- Soft-locking regression tests on degenerate $50^3$ 3-D Laplacians: a column of a multiple eigenvalue iterates again once its residual norm exceeds $\tau$, as in `test_converged_vectors_iterate_again`.
- Condition-triggered operator-refresh parity tests preserving $P_{\mathcal{I}}$.
