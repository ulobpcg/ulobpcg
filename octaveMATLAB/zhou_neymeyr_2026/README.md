# Zhou & Neymeyr (2026) — `LOPCGa` and `TPCGa` (MATLAB)

*(Part of [`octaveMATLAB/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Standalone MATLAB research scripts not publicly released; audited directly from *Numer. Linear Algebra Appl.* 33(2):e70078 (2026) / `arXiv:2601.04429v1` (Sect. 2–4, Algs. 2.1–2.3, 4.1–4.2, eqs. (2.1)–(2.10), (4.1)–(4.6), Appendix A) |
| **Authors / Maintainers** | Ming Zhou & Klaus Neymeyr (University of Rostock; no verified public personal GitHub handles) |
| **License** | Paper open access (Wiley OA / arXiv CC-BY-NC-ND 4.0); code unavailable |
| **Primary Publication(s)** | M. Zhou & K. Neymeyr (2026), *Toward Genuine Efficiency and Cluster Robustness of Preconditioned CG-like Eigensolvers*, *Numer. Linear Algebra Appl.* 33(2):e70078, DOI [`10.1002/nla.70078`](https://doi.org/10.1002/nla.70078) (`arXiv:2601.04429v1`) |

## LOBPCG Algorithmic Setup Implemented

*(Code unavailable publicly; setup cited directly to `arXiv:2601.04429v1` algorithms and equations.)*

- **Problem & Precision**: Smallest single eigenpair ($m = 1$) of real symmetric generalized pencils $A x = \lambda M x$ ($M = M^T \succ 0$) in IEEE `double` (FP64) (Sect. 1–2, eq. (1.1)).
- **Trial Subspace & Operator Cost/Iter**:
  - **`LOPCGa`** (Alg. 2.3, Sect. 2.3): Four-dimensional subspace $\operatorname{span}\{x^{(i)}, w^{(i)}, p^{(i)}, a\}$ augmenting standard LOPCG ($x^{(i)}, w^{(i)} = T r^{(i)}, p^{(i)}$) with a single historical "distant" iterate $a$ (updated via $a \gets x^{(i)}$ whenever $|\cos\angle_M(a, x^{(i)})| < 0.7$, Alg. 2.3 step 14).
  - **`TPCGa`** (Alg. 4.2, Sect. 4.2): Two-term shifted-Jacobi PCG (Alg. 4.1, eqs. (4.1)–(4.4), using lower bound $\sigma < \lambda_1$) dynamically augmented to 3-D $\operatorname{span}\{x^{(i)}, w^{(i)}, \check{x}\}$ with the historical minimum-residual iterate $\check{x}$ when a residual peak is detected.
  - Both cost **1 single-vector $A$-matvec, 1 $M$-matvec, and 1 preconditioner solve $T r$** per iteration using recursive $A$- and $M$-product updates.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioner $T \approx A^{-1}$ (or shifted $(A - \sigma M)^{-1}$); stopping on relative residual norm $\nu^{(i)} = \|A x^{(i)} - \lambda^{(i)} M x^{(i)}\|_2 / (\|A x^{(i)}\|_2 + |\lambda^{(i)}|\|M x^{(i)}\|_2)$ (Sect. 5). Single-vector ($m = 1$) only — no locking.
- **Orthogonalization & Basis Selection**: Normalization-free $M$-orthogonalization of the 3- or 4-vector basis (Alg. 2.2 eqs. (2.4)–(2.7), Alg. 2.3 steps 5–9, Appendix A), dropping direction $p$ or $a$ when its $M$-orthogonalized denominator falls below the fixed FP64 threshold $\|u\|_M^2 < \gamma^{-1}\|v\|_M^2$ with $\gamma = 10^{26}$ (Alg. 2.2–2.3).
- **Gram Assembly & Rayleigh--Ritz**: Explicit $2\times 2$, $3\times 3$, or $4\times 4$ projected $A$- and $M$-Gram matrices solved directly via dense Rayleigh--Ritz (Alg. 2.3 step 10; Alg. 4.2 step 11); explicit scalar normalization of $x^{(i+1)}$ without block Cholesky.
- **Stabilization, Restarts & Failure Recovery**: `TPCGa` triggers temporary augmentation with $\check{x}$ upon detecting a relative-residual peak ($\nu^{(i)} > 1.5\,\nu_{\min}$ followed by 1- or 3-step decrease, Alg. 4.2 steps 5–10, eqs. (4.5)–(4.6)). Drops nearly collinear $p$ or $a$ via the $\gamma = 10^{26}$ check; no operator-drift refresh.
- **Linear Constraints $Y$ & Final Postprocessing**: **None** (no constraints $Y$; no final exact Rayleigh--Ritz recomputation of $A x, M x$).

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- Replace the hardcoded FP64 collinearity drop constant $\gamma = 10^{26}$ (Alg. 2.2–2.3) with a precision-scaled threshold (e.g., $O(\varepsilon_{\mathrm{mach}}^{-1.6})$ or $\kappa_2(G_M)$-based criterion) so the algorithm generalizes safely to `float32`.
- Eliminate `TPCGa`'s reliance on a user-supplied spectral lower bound $\sigma < \lambda_1$ (eq. (4.1)) via adaptive Ritz-value shift estimation or automatic fallback to 3-D LOBPCG.
- Add final exact Rayleigh--Ritz verification (fresh $A x, M x$) to guard against recursive residual drift at tight tolerances ($\nu \le 10^{-12}$).

### Missing Functionality
- Block formulation ($m > 1$) with soft/hard locking (needed whenever cluster size $c > 1$ or multiple eigenpairs are sought).
- Complex Hermitian pencils and `single` (FP32) / mixed precision.
- Linear constraints $Y$ (invariant and non-invariant).
- Publicly released, packaged MATLAB/Octave or Python reference code with reproducible tests.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Add an optional **low-memory temporal augmentation slot** storing a historical minimum-residual iterate $\check{X}$ (or distant iterate $A_{\mathrm{hist}}$) activated on residual-peak stagnation specifically when $m = 1$ or small-block $m < c$ under weak preconditioning, using precision-scaled drop thresholds.
- **Do not adopt**: Requiring an external lower spectral bound $\sigma < \lambda_1$, hardcoding $\gamma = 10^{26}$, or replacing block 3-term $[X, W, P]$ subspaces when $m \ge c$.

## References & PDFs

- M. Zhou & K. Neymeyr (2026), DOI [`10.1002/nla.70078`](https://doi.org/10.1002/nla.70078), `arXiv:2601.04429v1`.
- Local open-access PDF: [`pdfs/zhou2026_cluster_lobpcg_arxiv_2601.04429.pdf`](pdfs/zhou2026_cluster_lobpcg_arxiv_2601.04429.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
