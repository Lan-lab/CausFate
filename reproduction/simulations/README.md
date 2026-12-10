# Generate and benchmark simulated datasets

[Run the R notebook](generate_datasets.ipynb) to reproduce Gaussian expression matrices and single-cell count matrices with known reference networks. The three graph families each contain seven reference networks with 3–9 states. The supplied edge table contains all 112 directed edges. Each state contributes 50 endpoint cells and each edge contributes 100 transition cells. Isolated states are retained.

| Mode | Gaussian datasets | Count datasets | Cells per arm |
| --- | ---: | ---: | --- |
| `small` | 1 (Tree_3) | 1 (seed 82901) | 350 Gaussian, 350 count |
| `full` | 21 | 63 (three per graph) | 17,500 Gaussian, 52,500 count |

## Setup

Use R 4.4.3, Python 3 with Jupyter, and a shell with `gzip`. The reference run used bnlearn 4.9.4, Matrix 1.7-6, data.table 1.18.6.1, digest 0.6.39 and IRkernel 1.3.2 on x86-64 Linux. Reserve 2 GB of disk space for the atlas, temporary uncompressed text and outputs, and allow 4 GB of RAM. The compressed source is 22,246,768 bytes. Both modes calibrate from the same 5,035 M1 cells.

From the repository root, install the R kernel into the Python environment that will run Jupyter. `remotes::install_version` retrieves the pinned packages from CRAN. Building R packages from source requires an R toolchain and the ZeroMQ development library for IRkernel.

```bash
python3 -m pip install jupyter-core nbclient nbformat
Rscript -e 'install.packages("remotes", repos="https://cloud.r-project.org")'
Rscript -e 'v <- c(Matrix="1.7-6", bnlearn="4.9.4", data.table="1.18.6.1", digest="0.6.39", IRkernel="1.3.2"); for (p in names(v)) remotes::install_version(p, version=v[[p]], repos="https://cloud.r-project.org", upgrade="never")'
Rscript -e 'IRkernel::installspec(name="ir", displayname="R", user=TRUE)'
```

## Run

Start in `reproduction/simulations`. Jupyter writes the execution report to the copy named in each command. You can also open the original notebook and run all cells interactively. Full mode is the default. A completed run writes the manifests and `sessionInfo.txt` to its output directory.

```bash
cd reproduction/simulations
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

cp generate_datasets.ipynb small.executed.ipynb
CAUSFATE_SIM_MODE=small jupyter execute --inplace --timeout=-1 small.executed.ipynb

cp generate_datasets.ipynb full.executed.ipynb
CAUSFATE_SIM_MODE=full jupyter execute --inplace --timeout=-1 full.executed.ipynb
```

By default, the notebook stores the atlas in `cache/` and writes results under `output/small/` or `output/full/`. Set `CAUSFATE_SIM_CACHE` and `CAUSFATE_SIM_OUT` to choose other locations. For an existing download, set `CAUSFATE_HABER_GZ` to its path. Both modes check the original compressed file against SHA-256 `3f0346baeafe75296dbc412b8397632146ea61eeeb2ad1fb461cbd82136e5ab9`. [Download the Haber regional UMI counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92332/suppl/GSE92332_Regional_UMIcounts.txt.gz) · [GEO series GSE92332](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92332)

## Inputs and outputs

- [Reference edges](reference_edges.csv) lists directed state pairs in generator order. Each graph's full state set is A through its declared size, including isolated nodes.
- [Gaussian generator](gaussian.R) draws the reference linear Gaussian networks with seed 42 for each DAG. Each `gaussian/<graph>.rds` contains the continuous assay `x`, state labels, node order, root, reference edges, the sampled parent and child cell indices and weights, and a cell-level route. A transition takes the label of the endpoint carrying greater weight.
- `c0_counts/<graph>_<seed>.rds` contains the integer `count` matrix, `labels`, `nodes` and `root`. The three seeds are 82901, 82919 and 82937. The count generator uses the Gaussian sampling positions and Haber-calibrated state signals, detection and abundance. The notebook contains the full count-generation code.
- `feature_map.csv` maps each count feature to its M1 calibration gene and identifies the 100-gene diagnostic panel. Both assays store features in rows and cells in columns. The two arms use different row orders. The `source_site` column of the Gaussian route identifies the original cell position used for each count column.
- `gaussian_manifest.csv` and `count_manifest.csv` list output paths relative to the run directory, sizes and checksums. The notebook checks the 500-feature arrays, including row and column names, and the aligned labels against the [Gaussian fingerprints](gaussian_fingerprints.csv) and [count fingerprints](count_fingerprints.csv). The hashes use R serialization version 3 with `digest::digest`. The Gaussian check requires the six-decimal matrix fingerprint and separately reports bitwise agreement because Gaussian floating-point draws may vary across platforms. Counts and labels require exact fingerprints.

## Fit networks and test reconstruction accuracy

After generating the datasets, run the [network benchmark](benchmark_networks.ipynb) from the same directory with CausFate installed. Use the same mode and generation output directory in both notebooks.

```bash
CAUSFATE_SIM_MODE=small jupyter execute --timeout=-1 --output=bench-small.executed benchmark_networks.ipynb
CAUSFATE_SIM_MODE=full jupyter execute --timeout=-1 --output=bench-full.executed benchmark_networks.ipynb
```

The default run fits CausFate, MMHC, RSMAX2 and H2PC. On Linux or macOS, set `CAUSFATE_SIM_WORKERS` to process several independent datasets at once. To fit all nine methods, follow the [FGES and gradient-method setup](../../benchmark/README.md), set `CAUSFATE_GRADIENT_PYTHON` to the comparator environment's Python executable, and run with `CAUSFATE_SIM_METHODS=all` and one worker.

Each run saves its learned networks and CSV tables for per-dataset metrics, per-network averages, benchmark means and standard deviations, and paired statistical tests. By default, results go into `benchmark-r/` or `benchmark-all/` inside the generation output directory. Set `CAUSFATE_SIM_BENCH_OUT` to choose another location. Each reference DAG gets equal weight. The full run uses 21 DAGs per cohort for the paired tests when every paired score is defined. The small run contains a single DAG per cohort, so its P values are reported as missing.

## Reference run

Fresh R kernels completed the full and small notebooks in 73 and 31 seconds, respectively, using a cached, checksum-verified copy of the original GEO supplement. A separate R process reopened the saved datasets. All 21 Gaussian matrices, all 63 integer count matrices and all 84 state-label vectors matched the reference fingerprints exactly, including matrix dimensions and row and column names. The full run used 2.72 GiB peak resident memory. Timing excludes package installation and downloading the atlas.
