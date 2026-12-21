# Zhou & Neymeyr (2026) — `LOPCGa` and `TPCGa` (MATLAB)

> Single-vector ($m = 1$) generalized preconditioned CG-like eigensolvers introducing low-memory temporal augmentation (`LOPCGa`, Alg. 2.3; peak-triggered `TPCGa`, Alg. 4.2) to overcome clustered-spectrum staircase delays under weak incomplete-Cholesky preconditioners.

*(Part of [`octaveMATLAB/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Standalone research scripts not packaged as a public library (MATLAB-benchmarked in *NLAA* 2026 / `arXiv:2601.04429v1`) |
| **Audited Revision / Reference** | Verified against *Numer. Linear Algebra Appl.* 33(2):e70078 (2026) and `arXiv:2601.04429v1` (Sect. 2.2–2.3, Sect. 4, Algs. 2.2, 2.3, 4.2) |
| **Key Authors / Maintainers** | Ming Zhou & Klaus Neymeyr (University of Rostock; no verified public personal GitHub handles) |
| **License** | Paper open access (CC-BY-NC-ND 4.0 on arXiv; Wiley Open Access); code not publicly packaged |
| **Primary Publication(s)** | M. Zhou & K. Neymeyr, *Toward Genuine Efficiency and Cluster Robustness of Preconditioned CG-like Eigensolvers*, *Numer. Linear Algebra Appl.* 33(2):e70078 (2026), DOI [`10.1002/nla.70078`](https://doi.org/10.1002/nla.70078) (`arXiv:2601.04429v1`) |

## Directory Structure

```text
zhou_neymeyr_2026/
├── README.md        # This architectural audit, comparative assessment, and adoption guide
├── src/             # Source pointers, audited excerpts, patches, or adapters
├── tests/           # Parity, precision, and regression tests
├── benchmarks/      # Reproducible accuracy and timing harnesses
├── docs/            # Line-by-line audit notes and issue tracking
├── papers/          # TeX notes and BibTeX references
└── pdfs/            # Open-access PDFs and git-ignored local_pdfs/
```

## Architecture & Algorithmic Profile

| Dimension | Audited Behavior |
| :--- | :--- |
| **Pencil & Precision** | Generalized Hermitian ($Ax = \lambda Mx$, $M \succ 0$); real IEEE `double` (FP64) only. |
| **Operator Cost / Iter** | **1 $A$-matvec, 1 $M$-matvec** (single vector, $m = 1$) per step; per-step wall cost $1.06\times\text{--}1.39\times$ heuristic PCG (vs. $1.18\times\text{--}2.31\times$ for block `lobpcg.m` invoked at $m = 1$). |
| **Basis & Orthogonalization** | `LOPCGa`: 4-D subspace $\operatorname{span}\{x^{(i)}, w, p^{(i)}, a\}$ with distant iterate $a$ (reset when $|\cos\angle_M(a,x^{(i)})|<0.7$) and normalization-free $M$-orthogonalization (drop threshold $\gamma = 10^{26}$). `TPCGa`: shifted Jacobi two-term PCG dynamically augmented to 3-D with historical minimum-residual iterate $\check{x}$. |
| **Gram Assembly & Rayleigh--Ritz** | Tiny 2-D to 4-D explicit weighted Rayleigh--Ritz problems; avoids block Cholesky overhead. |
| **Locking & Stopping** | Single-vector ($m = 1$) only — no block locking; relative residual norm stopping. |
| **Failure Recovery & Restarts** | `TPCGa` detects relative-residual peaks ($\nu^{(i)} > 1.5\nu_{\min}$ followed by 1- or 3-step decrease) and augments with $\check{x}$. Empirically confirmed `lobpcg.m` Rev. 4.13's `condestG` drop-$p$ restart escaped the `boneS01` stall at step 40. |
| **Constraints $Y$ & Final Exact RR** | No linear constraints $Y$ formulation; no final exact Rayleigh--Ritz postprocessing. |
| **Parallelism & API** | MATLAB prototype scripts evaluated on sparse SuiteSparse and 2-D slit FEM eigenproblems with weak `ichol` preconditioners. |

## Verified Findings & Notable Limitations

- On tightly clustered 2-D slit FEM problems (`droptol = 1e-3`), `TPCGa` reached $\nu < 10^{-12}$ before iteration 160 vs. 225 for `LOPCGa`.
- Relies on an externally supplied lower spectral bound $\sigma < \lambda_1$ for shifted Jacobi steps and FP64-specific drop constants ($\gamma = 10^{26}$).
- Provides independent empirical confirmation that `lobpcg.m`'s `condestG`-triggered drop-$p$ restart rescues weakly preconditioned stalls (`boneS01`) where both unstabilized and full-$M$-orthogonalized LOPCG stalled.

## Comparative Assessment

Targets an orthogonal regime to block `lobpcg.m` / SciPy: when a cluster of size $c$ exceeds the block size $m$ (especially $m = 1$), three-term LOBPCG experiences staircase delays that `TPCGa`'s historical minimum-residual augmentation mitigates in 3-D memory. However, whenever $m \ge c$, block LOBPCG resolves clusters simultaneously via BLAS-3 SpMM without needing $\sigma < \lambda_1$.

## Adoption Recommendations for `uLOBPCG`

Adopt an optional **low-memory temporal augmentation slot** storing the historical minimum-residual iterate $\check{x}$ (with precision-scaled drop thresholds replacing $\gamma = 10^{26}$) for small-block regimes ($m = 1$ or $m \ll c$) when residual-peak stagnation is detected. Do **not** require user-supplied spectral bounds $\sigma < \lambda_1$ or abandon three-term block subspaces when $m \ge c$.

## References & PDFs

- M. Zhou & K. Neymeyr (2026), DOI [`10.1002/nla.70078`](https://doi.org/10.1002/nla.70078), `arXiv:2601.04429v1`.
- Local open-access PDF (CC-BY-NC-ND 4.0): [`pdfs/zhou2026_cluster_lobpcg_arxiv_2601.04429.pdf`](pdfs/zhou2026_cluster_lobpcg_arxiv_2601.04429.pdf).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
