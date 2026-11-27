cmake_minimum_required(VERSION 3.10)
project(som)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Default to Release; override with -DCMAKE_BUILD_TYPE=Debug
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

include_directories(include)
include_directories(include/thirdparty/qr_unique_sizeless/include_matlab)

# Eigen library v. 3
find_package(Eigen3 3.4 REQUIRED)
include_directories(${EIGEN3_INCLUDE_DIR})

# Spectra (header-only, sparse eigenvalue solvers): https://spectralib.org
find_path(SPECTRA_INCLUDE_DIR Spectra/GenEigsSolver.h)
if(NOT SPECTRA_INCLUDE_DIR)
  message(FATAL_ERROR "Spectra not found (e.g. apt install libspectra-dev, or set SPECTRA_INCLUDE_DIR)")
endif()
include_directories(SYSTEM ${SPECTRA_INCLUDE_DIR})

# rofl
find_package(rofl REQUIRED)
include_directories(${rofl_INCLUDE_DIR})

# ROPTLIB (unmodified upstream, built as target 'roptlib')
include(thirdparty/roptlib.cmake)

add_library(qru
include/thirdparty/qr_unique_sizeless/main.cpp #!!
include/thirdparty/qr_unique_sizeless/qr_unique.cpp
include/thirdparty/qr_unique_sizeless/qr_unique_initialize.cpp
include/thirdparty/qr_unique_sizeless/qr_unique_terminate.cpp
include/thirdparty/qr_unique_sizeless/qr.cpp
include/thirdparty/qr_unique_sizeless/diag.cpp
include/thirdparty/qr_unique_sizeless/xnrm2.cpp
include/thirdparty/qr_unique_sizeless/rt_nonfinite.cpp
)

# Project library: own code (problem classes, Procrustes baselines, utilities)
add_library(som
src/som_utils.cpp
src/som_procrustes.cpp
src/ssom_procrustes.cpp
src/problems_SampleSom.cpp
src/problems_SampleSom_rs_recovery.cpp
src/problems_SampleSomICP.cpp
src/problems_Ssom.cpp
src/problems_Ssom_rs_recovery.cpp
src/problems_SsomICP.cpp
src/problems_Lsom.cpp
src/problems_Lsom_rs_recovery.cpp
)
target_link_libraries(som PUBLIC ${rofl_LIBRARIES} roptlib qru boost_iostreams boost_system boost_filesystem)

#apps

add_executable(run_lsom_tests app/run_lsom_tests.cpp)
target_link_libraries(run_lsom_tests som)

add_executable(run_ssom_tests_icp app/run_ssom_tests_icp.cpp)
target_link_libraries(run_ssom_tests_icp som)

add_executable(run_ssom_tests_procrustes app/run_ssom_tests_procrustes.cpp)
target_link_libraries(run_ssom_tests_procrustes som)

add_executable(run_ssom_tests app/run_ssom_tests.cpp)
target_link_libraries(run_ssom_tests som)

add_executable(run_ssom_tests_mm app/run_ssom_tests_mm.cpp)
target_link_libraries(run_ssom_tests_mm som)

add_executable(run_testnetwork_tests app/run_testnetwork_tests.cpp)
target_link_libraries(run_testnetwork_tests som)

add_executable(run_testnetwork_tests_icp app/run_testnetwork_tests_icp.cpp)
target_link_libraries(run_testnetwork_tests_icp som)

add_executable(run_testnetwork_tests_procrustes app/run_testnetwork_tests_procrustes.cpp)
target_link_libraries(run_testnetwork_tests_procrustes som)

#tests

add_executable(test_check_recovery test/test_check_recovery.cpp)
target_link_libraries(test_check_recovery som)

add_executable(test_check_retraction test/test_check_retraction.cpp)
target_link_libraries(test_check_retraction som)

add_executable(test_check_ssom_grad_hess_pim test/test_check_ssom_grad_hess_pim.cpp)
target_link_libraries(test_check_ssom_grad_hess_pim som)

add_executable(test_check_T_recovery_ssom test/test_check_T_recovery_ssom.cpp)
target_link_libraries(test_check_T_recovery_ssom som)

# add_executable(test_dijkstra_edges test/test_dijkstra_edges.cpp)
# target_link_libraries(test_dijkstra_edges som)

add_executable(test_dijkstra_self test/test_dijkstra_self.cpp)
target_link_libraries(test_dijkstra_self som)

# add_executable(test_favtutor_graph test/test_favtutor_graph.cpp)
# target_link_libraries(test_favtutor_graph som)

# add_executable(test_gfg_dijkstra test/test_gfg_dijkstra.cpp)
# target_link_libraries(test_gfg_dijkstra som)

add_executable(test_grad_hess_matlab_cpp test/test_grad_hess_matlab_cpp.cpp)
target_link_libraries(test_grad_hess_matlab_cpp som)

add_executable(test_linesearch_som test/test_linesearch_som.cpp)
target_link_libraries(test_linesearch_som som)

add_executable(test_make_Ab test/test_make_Ab.cpp)
target_link_libraries(test_make_Ab som)

add_executable(test_matlab_ls test/test_matlab_ls.cpp)
target_link_libraries(test_matlab_ls som)

add_executable(test_multiple_nhc test/test_multiple_nhc.cpp)
target_link_libraries(test_multiple_nhc som)

add_executable(test_new_hessian_computation test/test_new_hessian_computation.cpp)
target_link_libraries(test_new_hessian_computation som)

add_executable(test_qr_retraction test/test_qr_retraction.cpp)
target_link_libraries(test_qr_retraction som)

add_executable(test_rsom_icp test/test_rsom_icp.cpp)
target_link_libraries(test_rsom_icp som)

add_executable(test_roptlib_som test/test_roptlib_som.cpp)
target_link_libraries(test_roptlib_som som)

add_executable(test_rsom_pim_hessian_genproc test/test_rsom_pim_hessian_genproc.cpp)
target_link_libraries(test_rsom_pim_hessian_genproc som)

# add_executable(test_single_run_lsom test/test_single_run_lsom_gt.cpp)
# target_link_libraries(test_single_run_lsom_gt som)

add_executable(test_single_run_lsom_gt test/test_single_run_lsom_gt.cpp)
target_link_libraries(test_single_run_lsom_gt som)

add_executable(test_single_run_lsom test/test_single_run_lsom.cpp)
target_link_libraries(test_single_run_lsom som)

add_executable(test_single_run_rsom_rs test/test_single_run_rsom_rs.cpp)
target_link_libraries(test_single_run_rsom_rs som)

add_executable(test_single_run_ssom test/test_single_run_ssom.cpp)
target_link_libraries(test_single_run_ssom som)

add_executable(test_single_run_ssom_gt test/test_single_run_ssom_gt.cpp)
target_link_libraries(test_single_run_ssom_gt som)

add_executable(test_sparse_eigenvalues test/test_sparse_eigenvalues.cpp)
target_link_libraries(test_sparse_eigenvalues som)

add_executable(test_som_procrustes test/test_som_procrustes.cpp)
target_link_libraries(test_som_procrustes som)

# add_executable(test_tsp test/test_tsp.cpp)
# target_link_libraries(test_tsp som)


####################################INSTALL AS LIBRARY####################################################


# Option "make install": copy binaries
#INSTALL(TARGETS som
#  RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin
#  LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
#  ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
#)

# Option "make install": copy headers
#FILE(GLOB headers "${CMAKE_CURRENT_SOURCE_DIR}/include/som/*.h")
#FILE(GLOB headers_3rdparty "${CMAKE_CURRENT_SOURCE_DIR}/include/som/thirdparty/*.h")
#INSTALL(FILES ${headers} DESTINATION ${CMAKE_INSTALL_PREFIX}/include/som/)
#INSTALL(FILES ${headers_3rdparty} DESTINATION ${CMAKE_INSTALL_PREFIX}/include/som/thirdparty/)

# Option "make install": copy cmake script
#FILE(GLOB cmake_script "${CMAKE_CURRENT_SOURCE_DIR}/cmake_modules/somConfig.cmake")
#message(STATUS "cmake_script " ${cmake_script})
#INSTALL(FILES ${cmake_script} DESTINATION ${CMAKE_INSTALL_PREFIX}/share/som/)

# uninstall target
#if(NOT TARGET uninstall)
#  configure_file(
#    "${CMAKE_CURRENT_SOURCE_DIR}/cmake_modules/cmake_uninstall.cmake.in"
#    "${CMAKE_CURRENT_BINARY_DIR}/cmake_modules/cmake_uninstall.cmake"
#    IMMEDIATE @ONLY)

#  add_custom_target(uninstall
#    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_modules/cmake_uninstall.cmake)
#endif()
