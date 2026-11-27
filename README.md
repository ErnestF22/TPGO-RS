# TPGO-RS

This repository holds the code for two papers:

1. **Pose Averaging from Relative Translations using a Riemannian Staircase**
   E. Fontana, R. Tron. *2025 American Control Conference (ACC)*, pp. 1177–1184.
   This is the original TPGO-RS method; see [ACC 2025](#acc-2025-tpgo-rs) below.
2. **TODO: title of the extension** (TODO: authors), submitted to *IEEE Transactions on Automatic Control*.
   This is the current method; see [Extension](#extension-current-paper) below.

Both papers come with a **C++** implementation (this folder), used for the experiments, and a
**MATLAB** implementation (`matlab/`), which also generates the synthetic datasets. See
[`matlab/README.md`](matlab/README.md).

## Repository layout

| Path | Contents |
|---|---|
| `app/` | Experiment runners (`run_*.cpp`) and the Python plotting scripts |
| `include/` | Headers of the project code (problem classes, Procrustes baselines, `som_utils`) |
| `src/` | Sources of the project code, built into the `som` library that every executable links |
| `thirdparty/` | ROPTLIB (unmodified git submodule) and its CMake wrapper `roptlib.cmake` |
| `test/` | Debugging and verification executables (single runs, gradient/Hessian checks); not an automated test suite |
| `cfg/` | Configuration files of the runners, one per method; each lists and explains its parameters |
| `data/` | Small fixed inputs used by the unit tests |
| `matlab/` | MATLAB implementation and dataset generation |
| `CITATION.cff` | Citation metadata (GitHub shows a "Cite this repository" button) |

## Dependencies

- CMake ≥ 3.10 and a C++17 compiler (tested with GCC on Ubuntu)
- [Eigen](https://eigen.tuxfamily.org) ≥ 3.4
- [Spectra](https://spectralib.org) (header-only; `apt install libspectra-dev`)
- BLAS and LAPACK (`apt install libblas-dev liblapack-dev`)
- Boost: filesystem, system, iostreams
- [ROFL](https://github.com/dlr1516/rofl), used for parameter parsing (install to `/usr/local`)
- [ROPTLIB](https://github.com/whuang08/ROPTLIB) by Wen Huang et al.: bundled as an unmodified git
  submodule in `thirdparty/roptlib`, so no installation is needed (see [`thirdparty/README.md`](thirdparty/README.md))
- Python 3 with `numpy` and `matplotlib` (plots only)
- MATLAB with Manopt (dataset generation and the MATLAB experiments)

## Build

```bash
git clone --recursive https://github.com/ErnestF22/TPGO-RS.git
# (or, in an existing clone: git submodule update --init --recursive)
cd TPGO-RS
mkdir build && cd build
cmake ..          # Release by default
make -j
```

## Reproducing the experiments

All runners are run from `build/`. Their default input and output paths are relative to that folder.

### ACC 2025 (TPGO-RS)

The exact code used for the ACC 2025 paper is release
[`v1.1.0`](https://github.com/ErnestF22/TPGO-RS/releases/tag/v1.1.0) (the `main` branch at that
release). Check it out with `git checkout v1.1.0`. The current branch still includes the ACC
pipeline, so the steps below also work here.

1. **Generate the datasets (MATLAB).** From `matlab/`, run `generate_cpp_dataset`. This writes
   one folder per instance into `matlab/data/cpp_testdata_noisy/`, with Gaussian noise levels
   read from `matlab/data/sigmas.txt`.
2. **Run the methods (C++).**
   ```bash
   cd build
   ./run_testnetwork_tests              -cfg ../cfg/run_testnetwork_tests.cfg   # TPGO-RS -> ../results/
   ./run_testnetwork_tests_icp          -cfg ../cfg/run_testnetwork_tests.cfg -resultsBasePath ../results_icp/
   ./run_testnetwork_tests_procrustes   -cfg ../cfg/run_testnetwork_tests.cfg -resultsBasePath ../results_procrustes/
   ```
   The `resultsBasePath` value given on the command line overrides the one in the cfg file.
3. **Plot (Python).** From the repository root, run
   `python3 app/plot_rsom_cpp_test_noisy_results.py`. It reads `results/`, `results_icp/` and
   `results_procrustes/`.

The MATLAB version of this pipeline is described under "ACC 2025 pipeline" in
[`matlab/README.md`](matlab/README.md).

### Extension (current paper)

#### 1. Generate the datasets (MATLAB)

From `matlab/` (run `startup.m` first so the paths are set):

```matlab
generate_cpp_dataset_ssom
```

This writes one folder per `(n, mindeg, sigma)` instance, `tdata_n<N>_mindeg<D>_sigma<SSS>/`,
into `matlab/data/ssom_testdata_noisy/harder/`. The relative translations get zero-mean
Gaussian noise, with standard deviations read from `matlab/data/sigmas.txt`
(`<SSS>` = 100·σ). Each instance folder contains:

| File | Content |
|---|---|
| `n.csv`, `e.csv` | Number of nodes and of edges |
| `edges.csv` | Edge list (1-based node indices) |
| `tijs.csv`, `tijs_truth.csv` | Noisy and noise-free relative translation directions |
| `Xgt.csv`, `Xgt_truth.csv` | Ground-truth rotations, translations and scales (vectorized) |
| `ssom_x_start.csv` | Initial guess, used when `readStartingPtFromFile 1` |

<!-- TODO: the cfg files read ../matlab/data/ssom_testdata_noisy/small_sample/. Point "in"
     in all four cfg files at the folder used for the paper. -->

#### 2. Run the methods (C++)

Each method has its own configuration file in `cfg/`, which lists and explains its
parameters. All four must read the same dataset folder (`in`).

```bash
cd build
./run_lsom_tests             -cfg ../cfg/run_lsom_tests.cfg             # proposed method (LSOM)
./run_ssom_tests_mm          -cfg ../cfg/run_ssom_tests_mm.cfg          # Procrustes + MM with Riemannian Staircase
./run_ssom_tests_icp         -cfg ../cfg/run_ssom_tests_icp.cfg         # ICP-style alternation (baseline)
./run_ssom_tests_procrustes  -cfg ../cfg/run_ssom_tests_procrustes.cfg  # Procrustes (baseline)
```

Any parameter can be overridden on the command line with `-name value`, e.g.
`./run_lsom_tests -cfg ../cfg/run_lsom_tests.cfg -numTestsPerInstance 2`.
Use each method's own cfg file: the output folder (`resultsBasePath`) is set there.

#### 3. Output files

Each run writes one subfolder per instance,
`results_<method>/n<N>_mindeg<D>_sigma<SSS>_<YYYYMMDD_HHMM_SS>/`, containing files named
`n<N>_mindeg<D>_sigma<SSS>_<suffix>`. Values are stored one per line, each preceded by a
label line: `testjd <j> k <e>` for per-edge values, or `j <j>`/`testjd <j>` for per-test values.

| Suffix | Content | Written by |
|---|---|---|
| `rot_errors.txt` | Angle (rad) between estimated and true relative rotation R_iᵀR_j, per edge | all |
| `transl_errors.txt` | Angle (rad) between estimated and true relative translation direction R_iᵀ(t_j − t_i), per edge | all |
| `rot_errors_mean.txt`, `transl_errors_mean.txt` | Mean over edges, per test | all |
| `lambda_mean_errors.txt`, `lambda_max_errors.txt` | Scale errors after normalizing scales by their minimum (1e6 / 1e10 if any scale < 1) | all |
| `lambda_*_errors_mean.txt` | Same, per test | all |
| `exec_times.txt`, `exec_times_mean.txt` | Run time [ms] per test, and mean over tests | all |
| `rs_actually_useful.txt` | 1 if a staircase step was taken and its recovered solution was returned | LSOM, MM |
| `rs_success.txt` | 1 if the recovery to SE(d)^N succeeded | LSOM, MM |
| `last_rs_step.txt` | Rank at which the staircase stopped | LSOM, MM |
| `rot_dets_ok.txt`, `lambdas_acceptable.txt` | Feasibility of the recovered solution: all det(R_i) = +1, all scales ≥ 1 | LSOM, MM |
| `j<j>_{tijs,edges,startx,lambdas_out}.txt` | Inputs and output scales of test `j`, saved for debugging | LSOM, MM |

All error metrics are invariant to the global gauge (rotation, translation) and to global
scale, so no alignment to the ground truth is applied to any method.

#### 4. Plot (Python)

From the repository root:

```bash
python3 app/plot_ssom_cpp_test_noisy_results.py
```

This reads `results_lsom/`, `results_ssom_mm/`, `results_ssom_icp/` and
`results_ssom_procrustes/`, and saves each figure in `plot_cpp/` as PNG, JPG, PDF and EPS:

| Output (in `plot_cpp/`) | Content |
|---|---|
| `n<N>_mindeg<D>_rot.*` | Rotation error vs σ, all methods, for one `(n, mindeg)` |
| `n<N>_mindeg<D>_transl.*` | Translation error vs σ |
| `n<N>_mindeg<D>_scale_mean.*`, `n<N>_mindeg<D>_scale_max.*` | Scale (λ) mean and max error vs σ |
| `rs_usefulness_mindeg<D>.*` | Grid over (N, σ), one cell per test: green if the Riemannian Staircase was useful in MM, red if not; the title gives the overall percentage |

<!-- TODO: map each figure/table of the TAC paper to one of the outputs above:
| Paper | Output file |
|---|---|
| Fig. X | plot_cpp/... |
-->

## Citation

If you use this code, please cite the papers below. The same information is in
[`CITATION.cff`](CITATION.cff).

```bibtex
@inproceedings{fontana2025pose,
  title     = {Pose Averaging from Relative Translations using a Riemannian Staircase},
  author    = {Fontana, Ernesto and Tron, Roberto},
  booktitle = {2025 American Control Conference (ACC)},
  pages     = {1177--1184},
  year      = {2025}
}

@article{TODO,
  title   = {TODO},
  author  = {TODO},
  journal = {IEEE Transactions on Automatic Control},
  note    = {Submitted},
  year    = {TODO}
}
```

## License

<!-- TODO: choose a license. ROPTLIB (git submodule) keeps its own terms; see thirdparty/README.md. -->
