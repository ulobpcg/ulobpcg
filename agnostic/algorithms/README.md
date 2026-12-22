# Language-Agnostic Algorithms (`agnostic/algorithms/`)

Complete index of all cited **LOBPCG** algorithmic architectures — both standalone paper specifications (below) and code-unavailable/reference implementations indexed in language subdirectories. Every profile states **only the LOBPCG algorithmic setup** (with exact paper Algorithm/Equation/Section citations or pinned source `#L...` links) and splits recommendations into (1) **specific-code/algorithm improvements** (separating architectural/numerical fixes from missing functionality) and (2) **`uLOBPCG` Python & Octave/MATLAB prototype guidance**.

## Dedicated Algorithm Architecture Profiles (in this directory)

| Algorithm Specification | Focus / Regime | Profile |
| :--- | :--- | :--- |
| **Knyazev (2001)** (*SISC*, Algs. 4.1, 5.1, 5.2) | Foundational 3-block $[X, W, P]$ LOBPCG & 1-block-call recursion | [`knyazev_2001.md`](knyazev_2001.md) |
| **Hetmaniuk & Lehoucq (2006)** (*JCP*, Alg. 2) | Full mutual $B$-orthogonalization $W \perp_B [X, P]$ & $O(m^3)$ coeff.\ $P$ | [`hetmaniuk_lehoucq_2006.md`](hetmaniuk_lehoucq_2006.md) |
| **Duersch, Shao, Yang, & Gu (2018)** (*SISC*, Algs. 5–8) | Large-block `orthoDrop`/`svqbDrop`, Householder LQ $P$, `Skip-Ortho`, in-order locking | [`duersch_2018.md`](duersch_2018.md) |
| **Nottoli, Giannì, Levitt, & Lipparini (2023)** (*TCA*, Algs. 1–3) | Parameter-lean shifted iterated CholeskyQR2 & HL basis selection | [`nottoli_2023.md`](nottoli_2023.md) |
| **Ma, Sun, Zheng, & Chen (2025)** (*AMCS*, Alg. 2) | Oblique minimum-2-norm-residual inner-PCG direction recycling | [`ma_2025_amcs.md`](ma_2025_amcs.md) |
| **Knyazev (2026)** (*Companion Paper*, Alg. 3.1) | Unified non-$(A,B)$-invariant linear constraints ($P_C$, $P_T T P_T^*$, zero-matvec drift control) | [`knyazev_2026_constraints.md`](knyazev_2026_constraints.md) |

## Cross-Linked Algorithm Profiles Housed in Language Directories

| Algorithm / Paper | Primary Language / Domain | Profile |
| :--- | :--- | :--- |
| **Knyazev et al. (2007)** (*SISC*, BLOPEX Alg. 2.2) | C (`blopex_abstract/krylov/lobpcg.c`) | [`../../c/blopex_c/README.md`](../../c/blopex_c/README.md) |
| **Stabilized Post-2007 Production LOBPCG** (Algs. 2.2–2.3) | MATLAB/Octave (`lobpcg.m` Rev. 4.19) & Python (`scipy.sparse.linalg.lobpcg`) | [`../../octaveMATLAB/blopex_lobpcg_m/README.md`](../../octaveMATLAB/blopex_lobpcg_m/README.md), [`../../python/scipy/README.md`](../../python/scipy/README.md) |
| **Naumov & Moon (2016)** (*NVR-2016-001*, Alg. 2) | CUDA (`nvGRAPH` / legacy `cuGraph` `lobpcg.cu`) | [`../../cuda/nvgraph_cugraph/README.md`](../../cuda/nvgraph_cugraph/README.md) |
| **Shao et al. (2018)** (*CPC*, `MFDn` Alg. 1) | Fortran (FP32 SpMM + FP64 RR + shifted diagonal preconditioner) | [`../../fortran/mfdn/README.md`](../../fortran/mfdn/README.md) |
| **Kressner, Ma, & Shao (2023)** (*Num. Alg.*, Algs. 2–3) | CUDA (`MPLOBPCG` FP32$\to$FP64 two-stage + mixed QR) | [`../../cuda/mplobpcg/README.md`](../../cuda/mplobpcg/README.md) |
| **Fattebert & Prokopenko (2026)** (`arXiv:2612.13335`, Algs. 2–4) | C++/Kokkos (FP32 vecs + FP64 Gram + BF16 MG + $\kappa(M)$ refresh) | [`../../cpp/mgmol_kokkos/README.md`](../../cpp/mgmol_kokkos/README.md) |
| **Zhou & Neymeyr (2026)** (*NLAA*, Algs. 2.3 & 4.2) | MATLAB (`LOPCGa` & peak-triggered `TPCGa`, $m = 1$) | [`../../octaveMATLAB/zhou_neymeyr_2026/README.md`](../../octaveMATLAB/zhou_neymeyr_2026/README.md) |
