# ACE-Molecule (`Anasazi::modifiedLOBPCG` & `modifiedSVQBOrthoManager`)

*(Part of [`cpp/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`aceteam.kaist/ACE-Molecule`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp) audited at HEAD [`ab80aeea`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/commit/ab80aeea) (2020-07-31; `AnasazimodifiedLOBPCG.hpp` 2,469 lines, [`AnasazimodifiedLOBPCGSolMgr.hpp`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCGSolMgr.hpp) 1,824 lines, [`AnasazimodifiedSVQBOrthoManager.hpp`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedSVQBOrthoManager.hpp) 916 lines, [`Pure_Diagonalize.cpp`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/Pure_Diagonalize.cpp) 933 lines) |
| **Authors / Maintainers** | Sungwoo Kang, Jeheon Woo, Jaewook Kim, Hyeonsu Kim, Yongjun Kim, Jaechang Lim, Sunghwan Choi, Woo Youn Kim (KAIST; forked from Trilinos 12 Anasazi) |
| **License** | GPL |
| **Primary Publication(s)** | S. Kang et al. (2020), *J. Chem. Phys.* 152(12):124110, DOI [`10.1063/5.0002959`](https://doi.org/10.1063/5.0002959) |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $m$ eigenpairs of standard ($B = I$) real symmetric (`double`) Hamiltonians, invoking forked Trilinos 12 `Anasazi::modifiedLOBPCGSolMgr<double, MV, OP>` on CPU `Epetra_MultiVector` or custom GPU `CUDA::MultiVec<double>` ([`Pure_Diagonalize.cpp` L188](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/Pure_Diagonalize.cpp#L188), [L392–L427](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/Pure_Diagonalize.cpp#L392-L427)).
- **Trial Subspace & Operator Cost/Iter**: Forks Trilinos Anasazi `LOBPCG` (`[X, H, P]`, recursive $K X, K P$ updates, **1 block $A$-call** of width $\le \text{blockSize}$ per step), adding OpenMP pragmas around multivector loops ([`AnasazimodifiedLOBPCG.hpp` L1432](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp#L1432), [L1589–L1605](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp#L1589-L1605)).
- **Preconditioning, Residual, Stopping & Locking**: Optional `ML_Epetra::MultiLevelPreconditioner` or diagonal/ISI preconditioning ([`Pure_Diagonalize.cpp` L764–L791](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/Pure_Diagonalize.cpp#L764-L791)); configurable `Full Ortho`, `Use Locking`, and `Locking Tolerance` forwarded to `modifiedLOBPCGSolMgr` ([`Pure_Diagonalize.cpp` L908–L923](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/Pure_Diagonalize.cpp#L908-L923)).
- **Orthogonalization & Basis Selection**: Retains Hetmaniuk--Lehoucq full orthogonalization (`fullOrtho_ = true`, `POTRF('U')` + `TRSM` for $P$, [`AnasazimodifiedLOBPCG.hpp` L686](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp#L686), [L1831–L1850](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp#L1831-L1850)), paired with a custom `modifiedSVQBOrthoManager` that loosens the SVQB eigenvalue collapse cutoff from $\varepsilon^2 \lambda_{\max}$ to **`lambda[i] <= 10 * eps_ * maxLambda`** (replacing collapsed directions with random vectors, [`AnasazimodifiedSVQBOrthoManager.hpp` L769–L788](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedSVQBOrthoManager.hpp#L769-L788), [L860–L885](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedSVQBOrthoManager.hpp#L860-L885)) and triggers explicit `Op*X` recomputation when `maxLambda >= tolerance * minLambda` ([L820–L831](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedSVQBOrthoManager.hpp#L820-L831)).
- **Gram Assembly & Rayleigh--Ritz**: Explicit `KK, MM` Gram assembly + `Utils::directSolver` identical to upstream Trilinos 12 Anasazi ([`AnasazimodifiedLOBPCG.hpp` L1680–L1735](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp#L1680-L1735)).
- **Stabilization, Restarts & Failure Recovery**: Inherits Anasazi's `LOBPCGRitzFailure` behavior (recovery inactive under `Full Ortho = true`, unrecovered `POTRF` failure at [L1831–L1850](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp#L1831-L1850)); gains stricter SVQB rank-collapse detection (`10*eps_*maxLambda`) and `Op*X` refresh inside `modifiedSVQBOrthoManager`.
- **Linear Constraints $Y$ & Final Postprocessing**: Invariant deflation via Anasazi `auxVecs_`; **no** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Enable drop-$P$ recovery under `Full Ortho = true`** when `POTRF` ([L1831](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp#L1831)) or `directSolver` ([L1730](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp#L1730)) fails, rather than throwing unrecovered exceptions.
- **Add final exact Rayleigh--Ritz** and re-sync the 2020 Trilinos 12 fork (or migrate to an external modern LOBPCG backend) to eliminate fork maintenance debt.

### Missing Functionality
- Single/mixed precision (`float` warm-start SCF -> `double` final SCF) and complex Hermitian support.
- Generalized pencils $B \neq I$ in `Pure_Diagonalize` and unified non-$(A,B)$-invariant constraints $Y$.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in both Python and Octave/MATLAB prototypes**: Adopt `modifiedSVQBOrthoManager`'s practical **`10 * eps * maxLambda` SVQB rank-collapse threshold** (tighter and safer than $\varepsilon^2 \lambda_{\max}$ in standard SVQB, with clean column drop/randomization and conditional `B*X` refresh) whenever SVQB is invoked as an on-demand fallback orthogonalizer.
- **Do not adopt**: Maintaining a vendored monolithic fork of Trilinos 12 headers or leaving `Full Ortho = true` without drop-$P$ recovery.

## References & PDFs

- Upstream source: [`AnasazimodifiedLOBPCG.hpp`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedLOBPCG.hpp), [`AnasazimodifiedSVQBOrthoManager.hpp`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/AnasazimodifiedSVQBOrthoManager.hpp), [`Pure_Diagonalize.cpp`](https://gitlab.com/aceteam.kaist/ACE-Molecule/-/blob/ab80aeea/source/Core/Diagonalize/Pure_Diagonalize.cpp).
- S. Kang et al. (2020), DOI [`10.1063/5.0002959`](https://doi.org/10.1063/5.0002959).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
