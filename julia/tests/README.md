# Julia Tests (`julia/tests/`)

Julia `Test` suites covering `Float32`, `Float64`, `ComplexF32`, `ComplexF64`, CPU/GPU (`Array`/`CuArray`/`ROCArray`) dispatch, rank-deficient orthogonalization fallbacks (verifying rank-revealing SVD/QR truncation does not inject spurious noise directions like polar $UV^*$), non-invariant constraints $Y$, and zero-allocation `lobpcg!` workspace reuse.
