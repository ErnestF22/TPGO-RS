# MATLAB code

This folder has the MATLAB reference implementation, the generator for the synthetic datasets
used by the C++ runners, and the MATLAB-side experiments.

Technical report: *Hessians on Stiefel for a bilinear cost function*,
[PDF](https://drive.google.com/file/d/1jg5BSRPsQMLih3ln2P9feqrpJWpfVzHv/view?usp=share_link).

## Dependencies

- [Manopt](https://www.manopt.org/)
- [CVX](http://cvxr.com/)
- `codemeta_utils/`, which is included. It is third-party code copied into this repository.
  <!-- TODO: check its license before publishing, and keep only the parts the code uses. -->

Run `startup.m` from this folder before anything else.

## Main entry points

| File | Purpose |
|---|---|
| `generate_cpp_dataset_ssom.m` | Generates the noisy synthetic instances read by the C++ runners |
| `run_repeated_test.m` | Runs every method repeatedly on each instance and noise level, then saves plots and CSV summaries |
| `do_ssom.m` | Runs every method on one instance (proposed method, Manopt ICP, Procrustes, Procrustes QP) |
| `ssom_mm_icp.m` | Majorization–minimization / ICP pipeline with the Riemannian Staircase |
| `ssom_genproc.m`, `ssom_genproc_rs.m` | Generalized Procrustes pipeline, without and with the Riemannian Staircase |
| `plot_results_ssom.m` | Plots the error, scale and timing curves for the methods |
| `compute_scale_error.m` | Scale-error metric |
| `check_grad_hess_cpp_matlab.m`, `generate_grad_hess_cpp_matlab.m` | Cross-check the gradients and Hessians between C++ and MATLAB |

### Earlier pipeline (translation-only, TPGO-RS)

| File | Purpose |
|---|---|
| `run_manopt_rsom_genproc.m` | Simulated experiments on a `testNetwork` graph |
| `run_som_adjmat.m` | Same experiments on a user-defined graph, given its adjacency matrix |
| `do_rsom_procrustes_genproc.m`, `rsom_genproc.m` | Generalized Procrustes pipeline with the Riemannian Staircase |
| `generate_cpp_dataset.m` | Dataset generator for the earlier C++ runners |

## Subfolders

| Folder | Contents |
|---|---|
| `ssom_cost_grad_hess/`, `ssom_utils/`, `ssom_rs/`, `ssom_recovery/` | Cost, derivatives, staircase step and solution recovery for the current method |
| `ssom_comparison_methods/` | Baselines: Manopt and Procrustes variants |
| `ssom_lagrange/` | Lagrangian formulation |
| `testNetwork/` | Synthetic graph generation |
| `data/` | Test parameters (`sigmas.txt`, `mus.txt`, …) and small stored instances |
| `utils/`, `global/` | Shared helpers and gauge-symmetry handling |
| `codemeta_utils/` | Third-party utilities |
| `*_curve_tests/`, `check_ssom_curve/`, `tests_genproc/` | Numerical checks of gradients and Hessians along curves |
