# ---------------------------------------------------------------------------
# ROPTLIB (Riemannian Manifold Optimization Library), W. Huang et al.
#   Upstream : https://github.com/whuang08/ROPTLIB
#   Pinned   : see thirdparty/README.md (git submodule thirdparty/roptlib)
#
# The upstream sources are used UNMODIFIED. Only the translation units needed
# by this project are compiled. Upstream headers are included with their
# upstream paths, e.g. #include "Manifolds/Stiefel.h".
# ---------------------------------------------------------------------------
set(ROPTLIB_ROOT ${CMAKE_CURRENT_LIST_DIR}/roptlib)

if(NOT EXISTS ${ROPTLIB_ROOT}/Others/def.h)
  message(FATAL_ERROR
    "ROPTLIB sources not found in ${ROPTLIB_ROOT}.\n"
    "Run: git submodule update --init --recursive")
endif()

find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)

add_library(roptlib STATIC
  ${ROPTLIB_ROOT}/Manifolds/Element.cpp
  ${ROPTLIB_ROOT}/Manifolds/Euclidean.cpp
  ${ROPTLIB_ROOT}/Manifolds/Manifold.cpp
  ${ROPTLIB_ROOT}/Manifolds/MultiManifolds.cpp
  ${ROPTLIB_ROOT}/Manifolds/SmartSpace.cpp
  ${ROPTLIB_ROOT}/Manifolds/SphereTx.cpp    # needed by Problems/SphereTxRQ.cpp
  ${ROPTLIB_ROOT}/Manifolds/Stiefel.cpp
  ${ROPTLIB_ROOT}/Others/BlasLapackCppWrapper.cpp
  ${ROPTLIB_ROOT}/Others/ForDebug.cpp
  ${ROPTLIB_ROOT}/Others/SparseBLAS/nist_spblas.cpp
  ${ROPTLIB_ROOT}/Others/SparseMatrix.cpp
  ${ROPTLIB_ROOT}/Others/Timer.cpp
  ${ROPTLIB_ROOT}/Others/randgen.cpp
  ${ROPTLIB_ROOT}/Problems/Problem.cpp
  ${ROPTLIB_ROOT}/Problems/SphereTxRQ.cpp   # defines MinMaxEigValHessian (declared in Problem.h)
  ${ROPTLIB_ROOT}/Solvers/RNewton.cpp
  ${ROPTLIB_ROOT}/Solvers/RTRNewton.cpp
  ${ROPTLIB_ROOT}/Solvers/Solvers.cpp
  ${ROPTLIB_ROOT}/Solvers/SolversSM.cpp
  ${ROPTLIB_ROOT}/Solvers/SolversSMLS.cpp
  ${ROPTLIB_ROOT}/Solvers/SolversSMTR.cpp
)
add_library(ROPTLIB::roptlib ALIAS roptlib)

# SYSTEM: warnings from upstream headers are not reported in project code
target_include_directories(roptlib SYSTEM PUBLIC
  ${ROPTLIB_ROOT}
  ${ROPTLIB_ROOT}/cwrapper/lapack   # f2c.h and LAPACK prototypes (<dgesv.h>, ...)
  ${ROPTLIB_ROOT}/cwrapper/blas     # BLAS prototypes (<dgemm.h>, ...)
)
target_link_libraries(roptlib PUBLIC ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} m)
target_compile_options(roptlib PRIVATE -w)   # upstream code is not ours to fix
set_target_properties(roptlib PROPERTIES POSITION_INDEPENDENT_CODE ON)
