# C++ Documentation (`cpp/docs/`)

Direct source-code audits (Trilinos/Anasazi, MFEM, Kokkos) and modern C++ `uLOBPCG` API specifications.

## Key Audit Highlights

- **Trilinos/Anasazi (`7af7f4c8`)**: Highlights the modularity of `OrthoManager` and tighter `0.1 * tol` locking tolerances with `Locking Quorum`, while documenting why `LOBPCGRitzFailure` recovery should stay enabled even when `Full Ortho = true` and why final exact Rayleigh--Ritz should be added.
- **Kokkos reduced-precision design**: Documents `bfloat16` vs. IEEE `float16` underflow threshold ($x_{\min} \approx 6.1 \times 10^{-5}$), $\operatorname{cond}_2(M)$-triggered refreshes preserving $P_{\mathcal{I}}$, and needed extensions for $B \neq I$, $W \perp_B X$, complex arithmetic, and fallback restarts.
