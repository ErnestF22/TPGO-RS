# TPGO-RS

This repository holds the code for two papers:

1. **Pose Averaging from Relative Translations using a Riemannian Staircase**
   E. Fontana, R. Tron. *2025 American Control Conference (ACC)*, pp. 1177–1184.
   This is the original TPGO-RS method; see [ACC 2025](#acc-2025-tpgo-rs) below.
2. **TODO: title of the extension** (TODO: authors, venue, year).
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
| `include/thirdparty/` | MATLAB Coder export of Manopt's `qr_unique` |
| `test/` | Unit tests and single-run debugging executables |
| `cfg/` | Example configuration files for the runners |
| `data/` | Small fixed inputs used by the unit tests |
| `matlab/` | MATLAB implementation and dataset generation |

## Dependencies

- CMake ≥ 3.10 and a C++17 compiler (tested with GCC on Ubuntu)
- [Eigen](https://eigen.tuxfamily.org) ≥ 3.4
- [Spectra](https://spectralib.org) (header-only; `apt install libspectra-dev`)
- BLAS and LAPACK (`apt install libblas-dev liblapack-dev`)
- Boost: filesystem, system, iostreams
- [ROFL](https://github.com/dlr1516/rofl), used for parameter parsing (install to `/usr/local`)
- Bundled, so no installation is needed:
  - [ROPTLIB](https://github.com/whuang08/ROPTLIB) by Wen Huang et al., as an unmodified
    git submodule in `thirdparty/roptlib` (see [`thirdparty/README.md`](thirdparty/README.md))
  - `qr_unique()` from [Manopt](https://www.manopt.org/) by Boumal et al., compiled with
    MATLAB Coder (`include/thirdparty/qr_unique_sizeless`). It gives more accurate
    retractions on the Stiefel manifold.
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

This writes one folder per `(n, mindeg, sigma)` instance (`tdata_n<N>_mindeg<D>_sigma<SSS>/`)
containing `edges.csv`, `tijs.csv`, `Xgt.csv`, and related files. The noise levels are read
from `matlab/data/sigmas.txt`.

<!-- TODO: confirm the output folder used for the paper (the generator writes to
     data/ssom_testdata_noisy/harder/, while cfg/run_lsom_tests.cfg reads small_sample/) -->

#### 2. Run the methods (C++)

```bash
cd build
./run_lsom_tests             -cfg ../cfg/run_lsom_tests.cfg   # proposed method
./run_ssom_tests_icp         -in <dataset folder>              # ICP-style alternation
./run_ssom_tests_procrustes  -in <dataset folder>              # Procrustes
./run_ssom_tests_mm          -in <dataset folder>              # majorization–minimization
```

Each runner accepts `-key value` pairs on the command line, which override the values in the
`cfg` file:

| Parameter | Meaning |
|---|---|
| `in` | Dataset folder (output of step 1) |
| `resultsBasePath` | Output folder (default `../results_<method>/`) |
| `numTestsPerInstance` | Repetitions per instance (the paper uses 10) |
| `d` | Ambient dimension (3) |
| `readStartingPtFromFile` | Use the initial guess stored in the dataset |
| `srcNodeIdx` | Index of the anchor node |

Each run writes one timestamped subfolder per instance:
`results_<method>/n<N>_mindeg<D>_sigma<SSS>_<YYYYMMDD_HHMM_SS>/`.

#### 3. Plot (Python)

From the repository root:

```bash
python3 app/plot_ssom_cpp_test_noisy_results.py
```

This reads `results_lsom/`, `results_ssom_icp/`, `results_ssom_procrustes/` and
`results_ssom_mm/`, and saves the figures in `plot_cpp/` as PNG, PDF and EPS.

<!-- TODO: map each paper figure/table to the plot it comes from, e.g.
| Paper | Output file |
|---|---|
| Fig. X | plot_cpp/... |
-->

## Citation

If you use this code, please cite:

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
  journal = {TODO},
  year    = {TODO}
}
```

## License

<!-- TODO: choose a license. ROPTLIB and the Manopt-derived code keep their own licenses. -->
