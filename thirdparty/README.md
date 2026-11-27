# Third-party code

## ROPTLIB (`thirdparty/roptlib`, git submodule)

- Upstream: <https://github.com/whuang08/ROPTLIB> (Wen Huang, P.-A. Absil, K. A. Gallivan, P. Hand)
- Pinned commit: `9d9e9325cabf5c8b8e4cc87e0a5c17a366e63cbd` (2020-08-13)
- Used **unmodified**. `thirdparty/roptlib.cmake` builds the subset of translation
  units this project needs as the static library target `roptlib`
  (alias `ROPTLIB::roptlib`), with upstream include paths
  (e.g. `#include "Manifolds/Stiefel.h"`).
- Linked against the system BLAS and LAPACK (`find_package(BLAS/LAPACK)`).
- License: the upstream repository has no license file. ROPTLIB is referenced as a
  submodule, not copied into this repository; mention its terms (or the lack of them) when
  choosing this project's license.

Get it after cloning this repository with:

```bash
git submodule update --init --recursive
```

### History

Until November 2026 a reformatted copy of ROPTLIB was kept in
`include/thirdparty/roptlib`, with the directory structure flattened
(`Manifolds/Stiefel.h` → `manifolds_Stiefel.h`), the f2c types renamed
(`real`, `doublereal`, `complex`, `doublecomplex` → `*Ropt`), two debug prints
added to `Stiefel::EucGradToGrad`, and a `Rotations` manifold that the project
did not use. Apart from these changes, it matched the pinned commit above. Replacing it with the pristine
upstream gave byte-identical results for `run_ssom_tests_mm`,
`run_lsom_tests` and `run_ssom_tests_procrustes` on a test instance.

### Updating

```bash
cd thirdparty/roptlib && git fetch && git checkout <commit> && cd ../..
git add thirdparty/roptlib
```

If the build then reports undefined `ROPTLIB::` symbols, add the upstream
`.cpp` that defines them to the source list in `thirdparty/roptlib.cmake`.

## qr_unique (removed)

The Stiefel QR retraction needs `qr_unique` from [Manopt](https://www.manopt.org/)
(Boumal et al.): a thin QR factorization where the diagonal of R is nonnegative.
It used to be a MATLAB Coder export in `include/thirdparty/qr_unique_sizeless`,
which also shipped MathWorks headers (`include_matlab/`). Since November 2026 it is
`SomUtils::qrUnique()` (`src/som_utils.cpp`), a few lines with Eigen's Householder QR.
On 1,600 random matrices of 8 shapes (tall, square and wide), it matched the MATLAB
Coder version to within 1e-14.
