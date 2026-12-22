# Language-Agnostic Theory, Algorithms, and Code-Unavailable Literature (`agnostic/`)

Mathematical foundations, finite-precision perturbation analyses, language-agnostic algorithm specifications, and published **LOBPCG** methods whose source code is language-unspecified or not publicly released.

## Contents

- [`algorithms/`](algorithms/README.md) — Dedicated LOBPCG architecture profiles and split recommendations for **all cited paper algorithms** ([`knyazev_2001.md`](algorithms/knyazev_2001.md), [`hetmaniuk_lehoucq_2006.md`](algorithms/hetmaniuk_lehoucq_2006.md), [`duersch_2018.md`](algorithms/duersch_2018.md), [`nottoli_2023.md`](algorithms/nottoli_2023.md), [`ma_2025_amcs.md`](algorithms/ma_2025_amcs.md), [`knyazev_2026_constraints.md`](algorithms/knyazev_2026_constraints.md)) plus cross-links to code-unavailable language profiles.
- [`benchmarks/`](benchmarks/README.md) — Language-agnostic benchmark problem specifications.
- [`docs/`](docs/README.md) — Cross-paper comparative notes and finite-precision proof summaries.
- [`papers/`](papers/README.md) — Cross-language BibTeX references and errata.
- [`pdfs/`](pdfs/README.md) — Open-access author manuscripts/preprints (`knyazev2000_ucdccm149_lobpcg.pdf`) and git-ignored `local_pdfs/`.

## Foundational & Surveyed Literature Catalog

*(Verified GitHub aliases listed alongside authors where confirmed via public GitHub profiles/commits.)*

### Foundational Theory & Algorithms
1. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2001)**, *SIAM J. Sci. Comput.* 23(2):517–541, DOI [`10.1137/S1064827500366124`](https://doi.org/10.1137/S1064827500366124) ([UCD-CCM 149 PDF](pdfs/knyazev2000_ucdccm149_lobpcg.pdf)) — Architecture profile: [`algorithms/knyazev_2001.md`](algorithms/knyazev_2001.md).
2. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) & K. Neymeyr (2003, 2009)** — Sharp geometric convergence estimates: *LAA* 358:95–114, DOI [`10.1016/S0024-3795(02)00451-X`](https://doi.org/10.1016/S0024-3795(02)00451-X); *SIMAX* 31(2):621–628, DOI [`10.1137/08071853X`](https://doi.org/10.1137/08071853X).
3. **U. L. Hetmaniuk & R. B. Lehoucq (2006)**, *J. Comput. Phys.* 218(1):324–332, DOI [`10.1016/j.jcp.2006.02.007`](https://doi.org/10.1016/j.jcp.2006.02.007) — Architecture profile: [`algorithms/hetmaniuk_lehoucq_2006.md`](algorithms/hetmaniuk_lehoucq_2006.md).
4. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)), M. E. Argentati, I. Lashuk, & E. E. Ovtchinnikov ([`@evgueni-ovtchinnikov`](https://github.com/evgueni-ovtchinnikov)) (2007)**, *SIAM J. Sci. Comput.* 29(5):2224–2239, DOI [`10.1137/060661624`](https://doi.org/10.1137/060661624) ([PDF](../c/blopex_c/pdfs/knyazev2007_blopex_arxiv_0705.2626.pdf)) — Architecture profile: [`../c/blopex_c/README.md`](../c/blopex_c/README.md).

### Surveyed Recent Research Papers
5. **J. A. Duersch, M. Shao ([`@myshao`](https://github.com/myshao)), C. Yang ([`@chaolbl`](https://github.com/chaolbl)), & M. Gu (2018)**, *SIAM J. Sci. Comput.* 40(5):C655–C676, DOI [`10.1137/17M1129830`](https://doi.org/10.1137/17M1129830) — Architecture profile: [`algorithms/duersch_2018.md`](algorithms/duersch_2018.md).
6. **D. Kressner, Y. Ma, & M. Shao ([`@myshao`](https://github.com/myshao)) (2023)**, *Numer. Algorithms* 94(4):1653–1671, DOI [`10.1007/s11075-023-01550-9`](https://doi.org/10.1007/s11075-023-01550-9) — Architecture profile: [`../cuda/mplobpcg/README.md`](../cuda/mplobpcg/README.md).
7. **T. Nottoli ([`@tnottoli`](https://github.com/tnottoli)), I. Giannì ([`@i-gianni`](https://github.com/i-gianni)), A. Levitt ([`@antoine-levitt`](https://github.com/antoine-levitt)), & F. Lipparini ([`@filippolipparini`](https://github.com/filippolipparini)) (2023)**, *Theor. Chem. Acc.* 142(8):69, DOI [`10.1007/s00214-023-03010-y`](https://doi.org/10.1007/s00214-023-03010-y) ([CC-BY 4.0 PDF](../fortran/diaglib/pdfs/nottoli2023_tca_oa_ccby4.pdf)) — Architecture profile: [`algorithms/nottoli_2023.md`](algorithms/nottoli_2023.md).
8. **T. Ma, S. Sun, F. Zheng, & P. Chen (2025)**, *AMCS* 35(2):281–292, DOI [`10.61822/amcs-2025-0020`](https://doi.org/10.61822/amcs-2025-0020) ([OA PDF](../c/slepc/pdfs/ma2025_amcs_projection_lobpcg_oa.pdf)) — Architecture profile: [`algorithms/ma_2025_amcs.md`](algorithms/ma_2025_amcs.md).
9. **J.-L. Fattebert ([`@jeanlucf22`](https://github.com/jeanlucf22)) & A. Prokopenko ([`@aprokop`](https://github.com/aprokop)) (2026, preprint)**, `arXiv:2612.13335v1` ([CC-BY 4.0 PDF](../cpp/mgmol_kokkos/pdfs/fattebert2026_reduced_prec_lobpcg_arxiv_2612.13335.pdf)) — Architecture profile: [`../cpp/mgmol_kokkos/README.md`](../cpp/mgmol_kokkos/README.md).
10. **M. Zhou & K. Neymeyr (2026)**, *NLAA* 33(2):e70078, DOI [`10.1002/nla.70078`](https://doi.org/10.1002/nla.70078) ([OA PDF](../octaveMATLAB/zhou_neymeyr_2026/pdfs/zhou2026_cluster_lobpcg_arxiv_2601.04429.pdf)) — Architecture profile: [`../octaveMATLAB/zhou_neymeyr_2026/README.md`](../octaveMATLAB/zhou_neymeyr_2026/README.md).

### 2026 Companion Synthesis & Constraints Manuscripts
11. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Toward Efficient and Stable LOBPCG* ([`../docs/paper/main.pdf`](../docs/paper/main.pdf)) — Synthesizes seven post-2007 stabilization mechanisms, proves finite-precision Gram bounds, reviews six recent papers and **20 directly audited open-source codebases**, and provides split recommendations for each code and for Python / Octave-MATLAB `uLOBPCG` prototypes.
12. **A. V. Knyazev ([`@lobpcg`](https://github.com/lobpcg)) (2026)**, *Non-Invariant Linear Constraints in LOBPCG* — Architecture profile: [`algorithms/knyazev_2026_constraints.md`](algorithms/knyazev_2026_constraints.md).
