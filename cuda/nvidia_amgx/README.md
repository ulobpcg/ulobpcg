# NVIDIA AmgX (`amgx::LOBPCG_EigenSolver`)

> GPU/MPI C++/CUDA eigensolver module in NVIDIA AmgX; direct source audit reveals it is strictly a single-vector ($m = 1$) largest-eigenpair solver with preconditioning disabled by default at compile time.

*(Part of [`cuda/`](../README.md) in the [`uLOBPCG`](../../README.md) cross-language hub.)*

## Provenance & Metadata

| Field | Details |
| :--- | :--- |
| **Upstream Repository / Source** | [`NVIDIA/AMGX`](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu) (`src/eigensolvers/lobpcg_eigensolver.cu`, `include/eigensolvers/lobpcg_eigensolver.h`) |
| **Audited Revision / Reference** | Audited at commit [`91a8413e`](https://github.com/NVIDIA/AMGX/commit/91a8413e) (2026-07-09, `lobpcg_eigensolver.cu` lines 1–297) |
| **Key Authors / Maintainers** | NVIDIA AmgX team (org [`NVIDIA`](https://github.com/NVIDIA); historical LOBPCG contributor Maxim Naumov — no verified active personal GitHub handle) |
| **License** | BSD-3-Clause |
| **Primary Publication(s)** | M. Naumov et al., *AmgX: A Library for GPU Accelerated Algebraic Multigrid and Preconditioned Iterative Methods*, *SIAM J. Sci. Comput.* 37(5):S602–S626 (2015), DOI [`10.1137/140980260`](https://doi.org/10.1137/140980260) |

## Directory Structure

```text
nvidia_amgx/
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
| **Pencil & Precision** | **Standard ($B = I$), single-vector ($m = 1$), LARGEST eigenpair only** (`m_subspace_size(1)` at line 71; `if (m_which != EIG_LARGEST) FatalError(...)` at lines 74–77); real `float`/`double` via `AMGX_FORALL_BUILDS`. |
| **Operator Cost / Iter** | **1 single-vector SpMV** (`A.apply(W, AW)`, line 194) per iteration. |
| **Basis & Orthogonalization** | Only scales single vectors `W` and `P` to unit 2-norm (`scal(..., 1/norm)`, lines 193–201); **no** $W \perp X$ projection. |
| **Gram Assembly & Rayleigh--Ritz** | Hardcodes a **$3 \times 3$ implicit-diagonal** `gramA` (`gramA[0,0] = m_lambda`) and `gramB` (`diag = 1`) on host CPU (lines 222–242), solved via host `Lapack::sygv` (line 244), always picking `Y[2]` (largest eigenvalue). |
| **Locking & Stopping** | Not applicable ($m = 1$); relative residual check `residual_norm < tolerance * fabs(m_lambda)` (line 181). |
| **Failure Recovery & Restarts** | **None** (no drop-$P$ recovery, no `explicitGramFlag`, no `condestG`, no check of `sygv` failure). |
| **Constraints $Y$ & Final Exact RR** | **None** (no linear constraints $Y$); **No** final exact Rayleigh--Ritz (`solve_finalize()` is empty, lines 287–289). |
| **Parallelism & API** | MPI + CUDA distributed AmgX `Operator`/`VVector`; AMG/linear-solver preconditioning is **commented out at compile time** (`//#define AMGX_LOBPCG_USE_SOLVER 1`, line 14). |

## Verified Findings & Notable Limitations

- Direct source audit corrects common ecosystem assumptions: despite living inside NVIDIA's flagship AMG library, `LOBPCG_EigenSolver` supports **only $m = 1$, largest eigenvalue, $B = I$**, and has `#define AMGX_LOBPCG_USE_SOLVER 1` **commented out** at line 14 (comment at line 73 notes: *"LOBPCG can also compute smallest eigenvalue but convergence seems terrible"* — a predictable consequence of running unpreconditioned $m = 1$ LOBPCG!).
- On iteration `k = 0`, it still passes a $3 \times 3$ matrix (with row/col 2 zeroed except `gramB[2,2] = 1`) to `Lapack::sygv` and assumes `Y[2]` is always the largest eigenvalue (which fails if all eigenvalues of $A$ are negative so the spurious zero eigenvalue in slot 2 becomes `Y[2]`!).

## Comparative Assessment

Severely restricted compared with `lobpcg.m`, SciPy, or MAGMA-Sparse: single-vector only, largest eigenpair only, unpreconditioned by default, implicit $3 \times 3$ diagonals without $W \perp X$ or drop-$P$ recovery, and vulnerable to negative spectra on iteration 0.

## Adoption Recommendations for `uLOBPCG`

Do **not** adopt AmgX's `lobpcg_eigensolver.cu` numerical implementation; only leverage **AmgX's GPU AMG preconditioner** as an external preconditioner backend (`T`) plugged into a full multi-vector stabilized CUDA `uLOBPCG` solver.

## References & PDFs

- Upstream source: [`src/eigensolvers/lobpcg_eigensolver.cu`](https://github.com/NVIDIA/AMGX/blob/91a8413e/src/eigensolvers/lobpcg_eigensolver.cu) and [`include/eigensolvers/lobpcg_eigensolver.h`](https://github.com/NVIDIA/AMGX/blob/91a8413e/include/eigensolvers/lobpcg_eigensolver.h).
- Local PDF directory index: [`pdfs/README.md`](pdfs/README.md)
