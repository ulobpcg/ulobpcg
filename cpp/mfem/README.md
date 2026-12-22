# MFEM (`mfem::HypreLOBPCG` & `mfem::HypreAME`)

*(Part of [`cpp/`](../README.md) in [`uLOBPCG`](../../README.md).)*

## Provenance

| Field | Details |
| :--- | :--- |
| **Source / Revision** | [`mfem/mfem`](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6638-L6990) audited at commit [`d7092697`](https://github.com/mfem/mfem/commit/d7092697) (2026-12-18; [`linalg/hypre.hpp`](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.hpp#L2163-L2366) lines 2163–2366, `linalg/hypre.cpp` lines 6638–6990) |
| **Authors / Maintainers** | Tzanio Kolev ([`@tzanio`](https://github.com/tzanio)), Veselin Dobrev ([`@v-dobrev`](https://github.com/v-dobrev)), Mark Stowell ([`@mlstowell`](https://github.com/mlstowell)) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | R. Anderson et al. (2021), *Comput. Math. Appl.* 81:42–74, `arXiv:1911.09220`; J. Andrej et al. (2024), *IJHPCA*, `arXiv:2402.15940` |

## LOBPCG Algorithmic Setup Implemented

- **Problem & Precision**: Smallest $m$ eigenpairs of standard ($B = I$) and generalized ($A x = \lambda M x$, $M \succ 0$) real symmetric pencils in `HYPRE_Real` (`double` or `float` matching `hypre` build).
- **Trial Subspace & Operator Cost/Iter**: Thin C++ wrapper delegating the entire LOBPCG algorithm to `hypre`'s `HYPRE_LOBPCGSolve` ([L6713–L6753](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6713-L6753); `HypreAME::Solve` delegates to `HYPRE_AMESolve`, [L6939–L6985](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6939-L6985)). Routes **1 block $A$-call and 1 block $M$-call** ($\le m$ vector apps) through `HypreLOBPCG::OperatorMatvec` to arbitrary matrix-free `mfem::Operator::Mult` ([L6638–L6651](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6638-L6651), [L6766–L6791](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6766-L6791)).
- **Preconditioning, Residual, Stopping & Locking**: Inherited from `hypre` (2007 BLOPEX out-of-order soft locking, absolute/relative Euclidean tolerances; see [`../../c/hypre/README.md`](../../c/hypre/README.md)).
- **Orthogonalization, Gram Assembly & Rayleigh--Ritz**: Inherited from `hypre` (single-pass $B$-CholeskyQR without $W_{\mathcal{I}} \perp_B X$; always-implicit diagonal Gram blocks + `hypre_dsygv`).
- **Stabilization, Restarts & Failure Recovery**: Inherits `hypre`'s 2007 BLOPEX core including the unpatched `sizeP = 0` indexing bug and lack of `explicitGramFlag` / `condestG`.
- **Linear Constraints $Y$ & Final Postprocessing**: **Hardcodes `NULL` for `hypre`'s constraint multivector argument** (`HYPRE_LOBPCGSolve(lobpcg_solver, NULL, *multi_vec, eigenvalues)`, [L6751](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6751)). Provides `SetSubSpaceProjector` applied once to initial vectors via a cyclic-shift copy ([L6695–L6743](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6695-L6743)), while `HypreAME` maintains discrete divergence-free vectors via `hypre`'s inner PCG-AMG gradient projector. **No** final exact Rayleigh--Ritz.

## Recommendations for This Specific Code

### Architectural and Numerical Improvements
- **Upgrade the linked `hypre` LOBPCG core** (fixing `sizeP = 0` and adding $W \perp_B X$, sticky explicit Gram switching, `condestG` restarts, and final exact RR) so all `HypreLOBPCG`/`HypreAME` users inherit modern stability automatically.
- **Add optional final exact Rayleigh--Ritz verification** inside `HypreLOBPCG::Solve()` immediately after `HYPRE_LOBPCGSolve` returns.

### Missing Functionality
- **Expose explicit constraint multivectors `Y`** in `HypreLOBPCG` instead of hardcoding `NULL` at [L6751](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6751) (and support unified non-$(A,B)$-invariant constraints once available in `hypre`/`uLOBPCG`).
- `largest` eigenvalue selection and complex Hermitian support.

## Recommendations for `uLOBPCG` (Python and Octave/MATLAB Prototypes)

- **Adopt in Python & Octave/MATLAB prototypes**: Support arbitrary matrix-free callable/operator interfaces (`Operator::Mult`) and optional user-supplied `SubSpaceProjector` hooks alongside explicit $Y$-constraint blocks so FEM users can enforce either explicit low-rank $Y$ constraints or operator-defined nullspace projectors cleanly.
- **Do not adopt**: Hardcoding `NULL` for constraint blocks or delegating to an unstabilized 2007 implicit-Gram backend.

## References & PDFs

- Upstream source: [`linalg/hypre.hpp`](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.hpp#L2163-L2366) and [`linalg/hypre.cpp`](https://github.com/mfem/mfem/blob/d7092697/linalg/hypre.cpp#L6638-L6990).
- Local reference PDFs (git-ignored arXiv non-exclusive): `pdfs/local_pdfs/anderson2020_mfem_arxiv_1911.09220.pdf`, `pdfs/local_pdfs/andrej2024_mfem_hpc_arxiv_2402.15940.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
