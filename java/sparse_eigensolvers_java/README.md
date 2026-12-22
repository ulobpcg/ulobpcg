# `sparse-eigensolvers-java` (`Lobpcg.java`)

*(Part of [`java/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | Audited directly from archived Google Code SVN snapshot [`source-archive.zip`](https://storage.googleapis.com/google-code-archive-source/v2/code.google.com/sparse-eigensolvers-java/source-archive.zip) ([project archive](https://code.google.com/archive/p/sparse-eigensolvers-java/)), `branches/sparse-eig-01.1/src/main/java/sparse/eigenvolvers/java/Lobpcg.java` (882 lines, copyright 2012) |
| **Authors / Maintainers** | Merico E. Argentati (University of Colorado Denver; no verified public personal GitHub handle) and collaborators |
| **License** | Open source (Google Code archive) |
| **Primary Publication(s)** | Algorithmic specification: A. V. Knyazev, M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov (2007), *SIAM J. Sci. Comput.* 29(5):2224–2239, DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) |

## LOBPCG Algorithmic Setup Implemented

*(Direct source audit of `Lobpcg.java` corrects earlier descriptions: it uses `MTJ`/`netlib-java` LAPACK `DSYGV` rather than pure-Java eigensolvers, and **does** perform explicit $W_{\mathcal{I}} \perp_B X$ orthogonalization.)*

- **Problem & Precision**: Smallest `blockSize` eigenpairs of standard ($B = I$) and generalized ($B = B^T \succ 0$) real symmetric pencils in IEEE `double` (FP64) via `MTJ` `DenseMatrix` (`Lobpcg.java` L109–L882).
- **Trial Subspace & Operator Cost/Iter**: Three-block $[X, W_{\mathcal{I}}, P_{\mathcal{I}}]$ with recursive $X, AX, BX, P, AP, BP$ updates (L649–L707). Costs **1 block $A$-call** (L553) and **1 block $B$-call** (L537) of width `currentBlockSize` $\le m$ per iteration.
- **Preconditioning, Residual, Stopping & Locking**: Preconditioner `operT` applied to active residuals (L498–L499); out-of-order soft locking (`activeMask`, L456–L471, L714–L724) via Frobenius/Euclidean column residual norms.
- **Orthogonalization & Basis Selection**: Performs **explicit $W_{\mathcal{I}} \perp_B X$** (L519–L530) followed by single-pass $B$-CholeskyQR (`Utilities.setOrthCholesky`) on $W_{\mathcal{I}}$ (L547–L551) and $P_{\mathcal{I}}$ (L564–L569).
- **Gram Assembly & Rayleigh--Ritz**:
  - Always uses **implicit diagonal blocks** (`EIG` in `gramA`, $I$ in `gramB`), **hardcodes the `(1,2)` block of `gramB` to `null` (zero)** assuming exact $X^T B R = 0$ (L601–L604), and sets `gramB = I` on iteration 1 (L620).
  - **Mixed off-diagonal Gram conventions**: computes `gramXAR = AX'*R`, `gramXAP = AX'*P`, paired with `gramRAP = R'*AP` (L572–L584).
  - Solves generalized RR via `Utilities.eig(gramA, gramB, eigenvalues)` (`netlib-java` LAPACK `DSYGV`, L638–L640) and **ignores non-zero error codes** (prints a message and continues updating $X$ with corrupted outputs!).
- **Stabilization, Restarts & Failure Recovery**:
  - **Dead restart logic**: declares `boolean restartFlag = false; // Not used now` (L316) and computes `conditionG` and `conditionGMean` moving averages (L627–L631), but **never triggers a restart**!
  - **History bug**: records `Math.pow(conditionGHistory[i]-1, 10)` (L767–L768) — inverted base/exponent ($x^{10}$ instead of $10^x$)!
  - **Hostile error handling**: calls `System.exit(0)` on invalid inputs (L162, L179, L226, L273, L290).
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant linear constraints $Y$ only via single-pass `setOrthCholesky` applied to $Y, X^{(0)}, R, W_{\mathcal{I}}$ (L387–L388, L480–L513); **no** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Fix all five verified bugs**: (1) actually trigger steepest-descent `restartFlag = true` when `conditionG` exceeds moving-average thresholds or `DSYGV` fails ([L316, L627–L640]); (2) populate the `(1,2)` `gramXBR` block of `gramB` rather than hardcoding `null` (L601–L604) and add sticky explicit-Gram switching; (3) unify off-diagonal Gram assembly (`gramRAP = AR'*P`, L578); (4) fix `Math.pow(10, conditionGHistory[i] - 1)` (L768); (5) throw `IllegalArgumentException` instead of `System.exit(0)` (L162–L290).
- **Add final exact Rayleigh--Ritz** and graceful exit on non-PD Cholesky/`DSYGV` breakdown.

### Missing Functionality
- Single precision (`float`), complex Hermitian support, `largest` eigenvalue selection, and unified non-$(A,B)$-invariant linear constraints $Y$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Nothing beyond noting its early historical inclusion of $W_{\mathcal{I}} \perp_B X$ alongside 2007 BLOPEX.
- **Do not adopt**: Hardcoding `gramXBR = 0`, mixing `AX'*R` with `R'*AP`, ignoring LAPACK `info != 0`, computing `conditionG` without acting on it, or terminating the host process on invalid inputs.

## References & PDFs

- Archived source archive: [`source-archive.zip`](https://storage.googleapis.com/google-code-archive-source/v2/code.google.com/sparse-eigensolvers-java/source-archive.zip) (`branches/sparse-eig-01.1/src/main/java/sparse/eigenvolvers/java/Lobpcg.java`).
- BLOPEX 2007 PDF: [`../../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf`](../../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
