# NVIDIA `nvGRAPH` / Legacy RAPIDS `cuGraph` Spectral LOBPCG

> GPU spectral graph partitioning LOBPCG solver originally shipped in CUDA `nvGRAPH` and early RAPIDS `cuGraph`/`RAFT`, pairing explicit Cholesky-reduced Rayleigh--Ritz and `lobpcg.m` Rev. 4.13-style `condestG` restarts with no-locking contiguous `cuBLAS` multivectors (later retired from current `cugraph`/`raft` `main`).

*(Part of [`cuda/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | Archived/retired from current [`rapidsai/cugraph`](https://github.com/rapidsai/cugraph) (verified absent on `main` commit `d8df1030`, 2026-12-14) and [`rapidsai/raft`](https://github.com/rapidsai/raft) (verified absent on `main` commit `25f76a8e`, 2026-12-18); legacy CUDA Toolkit `libnvgraph` deprecated |
| **Audited Revision / Reference** | Audited from primary algorithm specification: M. Naumov & T. Moon, NVIDIA Technical Report NVR-2016-001 (March 2016, Algorithm 2, pp. 11–14) and A. Fender Ph.D. Thesis (2017) |
| **Key Authors / Maintainers** | Maxim Naumov (no verified active personal GitHub handle), Timothy Moon, Alex Fender ([`@afender`](https://github.com/afender), NVIDIA) |
| **License** | Apache-2.0 (`cuGraph`/`RAFT`); proprietary (`nvGRAPH`); technical report archived in git-ignored `pdfs/local_pdfs/` |
| **Primary Publication(s)** | M. Naumov & T. Moon, *Parallel Spectral Graph Partitioning*, NVIDIA Tech. Report NVR-2016-001 (2016); A. Fender, *Parallel Solutions for Large-Scale Eigenvalue Problems Arising in Graph Analytics*, Ph.D. Thesis, Univ. Paris-Saclay (2017) |

## Directory Structure

```text
nvgraph_cugraph/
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
| **Pencil & Precision** | Standard ($L x = \lambda x$) and diagonal-mass generalized ($L x = \lambda D x$, normalized cut) graph Laplacians; real `float32`/`float64` on CUDA GPUs. |
| **Operator Cost / Iter** | **1 block $L$-SpMM** ($p \le 32$ vectors) via `cuSPARSE` (`csrmm`) + optional diagonal/ILU0 GPU preconditioning. |
| **Basis & Orthogonalization** | Orthonormalizes $W$ and $P$ individually (`cuSOLVER` / Cholesky); **omits** explicit $W \perp_B X$ projection. |
| **Gram Assembly & Rayleigh--Ritz** | Always assembles explicit $G = Y^T B Y$ and $H = Y^T A Y$, reduces via explicit Cholesky $G = S^T S$ (`Ȳ = Y S^{-1}`, `H̄ = Ȳ^T A Ȳ`, Alg. 2 lines 27–29), and solves standard dense RR via `cuSOLVER`/LAPACK. |
| **Locking & Stopping** | **Intentionally omits locking** (p. 13) so all $p$ columns stay contiguous in GPU memory for high-throughput `cuBLAS` GEMMs; relative residual norm stopping. |
| **Failure Recovery & Restarts** | Explicitly adopts `lobpcg.m` Rev. 4.13's `condestG` moving-average steepest-descent restart ($\bar{\kappa}_{j+1} = \log_{10}(\kappa(G)) + 1$, restarting if $\bar{\kappa} > 8$ or $\bar{\kappa}/\gamma > 2 \land \bar{\kappa} > 2$, Alg. 2 lines 18–26). |
| **Constraints $Y$ & Final Exact RR** | Graph-Laplacian nullspace handled via deflation/shifting (no general non-invariant $Y$); **No** final exact Rayleigh--Ritz. |
| **Parallelism & API** | CUDA `cuBLAS`/`cuSPARSE`/`cuSOLVER` targeting single- and multi-GPU spectral clustering. |

## Verified Findings & Notable Limitations

- Source verification confirms `lobpcg` has been removed from current `rapidsai/cugraph` (`d8df1030`) and `rapidsai/raft` (`25f76a8e`) `main` branches.
- Explicitly demonstrates why omitting column compaction/locking can improve GPU `cuBLAS` throughput at small block sizes ($p \le 32$), at the cost of extra SpMM work on already-converged columns.
- Early independent GPU adoption of both explicit Cholesky RR reduction and `lobpcg.m`'s `condestG` moving-average restart.

## Comparative Assessment

Stronger mathematically than NVIDIA AmgX (supports multi-vector $p \le 32$, diagonal $B$, explicit Cholesky RR, and `condestG` restarts), but retired from active RAPIDS maintenance and lacks $W \perp_B X$, sticky explicit-Gram controls, general constraints $Y$, and final exact RR.

## Adoption Recommendations for `uLOBPCG`

Adopt the **contiguous-memory no-compaction GPU option** (masked/padded updates for small $m \le 32$, complementing JAX's static-shape design) and **explicit Cholesky RR reduction (`potrf` + `trsm`)** on device, paired with full $W \perp_B X$ and all seven `lobpcg.m` Rev. 4.19 safeguards.

## References & PDFs

- M. Naumov & T. Moon (2016), NVIDIA Technical Report NVR-2016-001 (Algorithm 2, pp. 11–14).
- Local reference PDF (git-ignored technical report): `pdfs/local_pdfs/naumov2016_nvgraph_spectral_nvr2016001.pdf`.
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
