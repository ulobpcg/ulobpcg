# Ma, Sun, Zheng, & Chen (2025) — Oblique-Projection Inner-PCG Recycling in LOBPCG

*(Part of [`agnostic/algorithms/`](README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | PETSc/SLEPc 3.20.1 modification not publicly released; audited directly from *Int. J. Appl. Math. Comput. Sci.* 35(2):281–292 (2025), DOI [`10.61822/amcs-2025-0020`](https://doi.org/10.61822/amcs-2025-0020) (Sect. 2–4, Algs. 1–2, eqs. (1)–(25), pp. 281–291) |
| **Authors / Maintainers** | Tailai Ma, Shuli Sun, Fangyi Zheng, & Pu Chen (no verified public personal GitHub handles) |
| **License** | Open-access article (AMCS CC-BY-NC-ND 4.0); code unavailable |
| **Primary Publication(s)** | T. Ma, S. Sun, F. Zheng, & P. Chen (2025), *A Projection Strategy for Improving the Preconditioner in the LOBPCG*, *AMCS* 35(2):281–292 |

## LOBPCG Algorithmic Setup Specified

*(Code unavailable publicly; setup cited directly to AMCS 35(2):281–292 Algorithms 1–2 and Equations (1)–(25).)*

- **Problem & Precision**: Smallest $nev$ eigenpairs of standard ($A x = \lambda x$) and generalized ($A x = \lambda B x$, $B \succ 0$) real symmetric pencils in IEEE `double` (FP64, evaluated at loose relative tolerance $10^{-3}$ in PETSc/SLEPc 3.20.1, Sect. 4, Tables 2–5, pp. 286–291).
- **Trial Subspace & Operator Cost/Iter**: Outer solver is SLEPc's native `EPSLOBPCG` (Alg. 1, Sect. 2; see [`../../c/slepc/README.md`](../../c/slepc/README.md)). Modifies ONLY the **inner-outer preconditioner solve** $A w \approx q$ via an $m$-step truncated PCG solve (e.g., $m = 10$ iterations of ILU(1)-PCG or SPAI(1)-PCG warm-started from the previous $W$) augmented at **zero additional SpMVs**.
- **Preconditioning & Recycling Mechanism (Alg. 2, Sect. 3.1, eq. (19), p. 285)**:
  - Stores the $m$ inner-PCG search directions $V_{\mathrm{prev}} = [g_0, \dots, g_{m-1}]$ and their already-computed matrix products $U_{\mathrm{prev}} = A V_{\mathrm{prev}}$ from the previous outer step.
  - After running $m$ truncated PCG steps yielding iterate $w_m$ with inner residual $r_m = q - A w_m$, applies an **oblique minimum-2-norm-residual correction**:
    $$\tilde{w} = w_m + V_{\mathrm{prev}}\bigl(U_{\mathrm{prev}}^T U_{\mathrm{prev}}\bigr)^{\dagger} U_{\mathrm{prev}}^T r_m$$
    at an overhead of $m(m+3)/2$ inner products and $m$ vector updates per preconditioned residual (Sect. 3.1, p. 285).
- **Orthogonalization, Gram Assembly, Stabilization, Locking, Constraints & Postprocessing**: Inherited unchanged from SLEPc `EPSLOBPCG` (full `BVMatProject` Gram assembly, block-windowed hard locking, no $W \perp_B X$, no drop-$P$ recovery, no final exact Rayleigh--Ritz). Note: recycling turns the effective preconditioner into a **nonsymmetric, iteration-varying operator** with no convergence proof yet established (Sect. 5, p. 291).

## Recommendations for This Specific Algorithm

### Architectural and Numerical Improvements
- **Use QR or rank-revealing SVD of $U_{\mathrm{prev}}$** rather than normal equations $(U_{\mathrm{prev}}^T U_{\mathrm{prev}})^\dagger$ (eq. (19)) to avoid squaring $\kappa_2(U_{\mathrm{prev}})$ when inner-PCG directions become nearly dependent at tight tolerances ($\tau \le 10^{-8}$).
- **Pair with a 1-block-call stabilized outer LOBPCG** (explicit $W_{\mathcal{I}} \perp_B X$, sticky explicit Gram, drop-$P$ recovery, final exact RR) instead of SLEPc's $4\times$-matvec `BVMatProject` loop, and disable SLEPc's `checkprecond` hard abort (since the recycled preconditioner is nonsymmetric).
- **Test tight tolerances ($\tau = 10^{-8}\text{--}10^{-12}$) and generalized SPD convergence** (3 of 4 generalized `bcsstk`/`bcsstm` ILU(1)-PCG tests in Table 3 p. 288 still did not converge in $20{,}000$ steps).

### Missing Functionality
- Theoretical convergence guarantees for the nonsymmetric recycled preconditioner, complex Hermitian / FP32 evaluation, and open-source code release.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Provide eq. (19) (implemented stably via thin QR of $U_{\mathrm{prev}}$ rather than normal equations) strictly as an **opt-in preconditioner wrapper** for inner-outer truncated-PCG workloads where outer $A$-matvecs dominate and zero-SpMV direction reuse rescues stalled inner solves.
- **Do not adopt**: Baking oblique inner-PCG recycling into the core LOBPCG loop by default, forming normal equations $U_{\mathrm{prev}}^T U_{\mathrm{prev}}$, or relying on it without outer drop-$P$ and explicit-Gram safeguards.

## References & PDFs

- T. Ma, S. Sun, F. Zheng, & P. Chen (2025), DOI [`10.61822/amcs-2025-0020`](https://doi.org/10.61822/amcs-2025-0020).
- Local open-access PDF (CC-BY-NC-ND 4.0): [`../../c/slepc/pdfs/ma2025_amcs_projection_lobpcg_oa.pdf`](../../c/slepc/pdfs/ma2025_amcs_projection_lobpcg_oa.pdf).
