# C Documentation (`c/docs/`)

Direct source-code audits and architectural design notes for C LOBPCG libraries.

## Documented Audits (from *Toward Efficient and Stable LOBPCG*)

- **BLOPEX `lobpcg.c` audit**: Exact line-level documentation of `Y`-deflation (`lines 717–754, 997–1010`), Gram assembly (`lines 1109, 1142, 1145`), and the undocumented `sizeP = 0` indexing bug (`lines 1062, 1080, 1125, 1170, 1191–1201`).
- **SLEPc native audit (`1afcbd45`)**: Analysis of `BVMatProject` (2 block calls, $\le 4\,bs$ vecs/iter), separate `BVOrthogonalize` without $W \perp_B X$, $r_j^* w_j < 0$ abort, and guard-vector windowed hard locking (`restart = 0.9`).
- **PRIMME audit (`e5d75807`)**: Analysis of `GD(block, 3*block)+block` preset mapping, windowing (`maxBlockSize < numEvals`), and `PRIMME_DYNAMIC`.
