# Simulation benchmark

The [executed notebook](simulation_benchmark.ipynb) benchmarks nine methods on the same Gaussian and count datasets.

1. **Data generation** creates both types of data from the same reference networks.
2. **Network learning benchmark** supplies state A as the root and displays inferred networks, metric barplots and paired tests.
3. **Root-free network learning benchmark** refits each method without a designated root. A lollipop plot compares mean scores under the two settings.

| Mode | Reference graphs | Gaussian datasets | Count datasets |
| --- | --- | ---: | ---: |
| `full` (default) | Sparse, tree and dense graphs with 3–9 nodes | 21 | 63 |
| `small` | Three-node tree | 1 | 1 |

## Installation

Run the setup commands from the root of a [CausFate checkout](https://github.com/Lan-lab/CausFate). The notebook reads the [reference networks](reference_networks.csv) and [benchmark scripts](scripts/) from this repository.

### R and Jupyter

The three notebooks use CausFate 1.1.0 with [R 4.4.3](../environment/renv.lock) and IRkernel 1.3.2. Jupyter, the Python comparators and CellOracle share one [Python 3.10.12 environment](../environment/requirements.txt) on Linux x86-64. If you already created `.venv` for CausFate, skip this installation block.

```sh
python3.10 -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade -c environment/requirements.txt pip
python -m pip install -c environment/requirements.txt setuptools wheel Cython numpy pysam
python -m pip install --no-build-isolation --no-deps -c environment/requirements.txt velocyto
python -m pip install --find-links https://download.pytorch.org/whl/cpu/torch/ -r environment/requirements.txt
python -m pip check
```

Activate the environment, install CausFate and register the R kernel.

```sh
. .venv/bin/activate
Rscript -e 'install.packages(c("remotes", "BiocManager", "IRkernel", "data.table", "digest", "ggplot2", "patchwork"), repos="https://cloud.r-project.org")'
Rscript -e 'BiocManager::install(c("graph", "Rgraphviz"), ask=FALSE, update=FALSE)'
Rscript -e 'remotes::install_version("bnlearn", version="4.9.4", repos="https://cloud.r-project.org", upgrade="never")'
Rscript -e 'remotes::install_github("Lan-lab/CausFate", upgrade="never")'
Rscript -e 'IRkernel::installspec(name="ir", displayname="R (CausFate)", prefix=Sys.getenv("VIRTUAL_ENV"))'
```

For the [HMMA](../tutorials/bulk.ipynb) and [HMR](../tutorials/single-cell.ipynb) tutorials, run `jupyter lab` from the repository root and select **R (CausFate)**. The remaining steps apply to the nine-method benchmark.

### Java for FGES

PC-stable uses bnlearn. FGES uses causalDisco 1.2.1 and Tetrad 7.6.10. Set `JAVA_HOME` to your JDK 21 installation before running these commands. Keep the environment variables set when starting Jupyter.

```sh
export PATH="$JAVA_HOME/bin:$PATH"
export TETRAD_DIR="$PWD/.tetrad"
mkdir -p "$TETRAD_DIR"
Rscript -e 'BiocManager::install("RBGL", ask=FALSE, update=FALSE)'
Rscript -e 'install.packages("rJava", repos="https://cloud.r-project.org")'
Rscript -e 'v <- c(pcalg="2.7-12", caugi="1.4.0", causalDisco="1.2.1"); for (p in names(v)) remotes::install_version(p, version=v[[p]], repos="https://cloud.r-project.org", upgrade="never")'
Rscript -e 'causalDisco::install_tetrad()'
Rscript -e 'print(causalDisco::verify_tetrad())'
```

## Run the notebook

From the repository root, activate the same environment and point the Python comparators to it. Run [simulation_benchmark.ipynb](simulation_benchmark.ipynb) with the R kernel in Jupyter or execute it from the command line.

```sh
. .venv/bin/activate
export CAUSFATE_GRADIENT_PYTHON="$VIRTUAL_ENV/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd benchmark
jupyter execute --timeout=-1 --inplace simulation_benchmark.ipynb
```

Both modes fit all nine methods under both root settings. The [NOTEARS](https://github.com/xunzheng/notears), GOLEM and DAG-GNN adapters support root constraints during fitting. GOLEM and DAG-GNN use [gCastle](https://pypi.org/project/gcastle/1.0.4/) and CPU PyTorch with seed 42. The full run uses 84 datasets. Set these environment variables before starting Jupyter to change the run.

| Variable | Options |
| --- | --- |
| `CAUSFATE_SIM_MODE` | `full` (default) or `small` for one three-node tree per cohort |
| `CAUSFATE_SIM_WORKERS` | Number of independent R processes, default 1. Each worker starts its own JVM. |

## Network panels

Set `shown_methods` and `show_nets` in the first code cell to choose the methods and graphs displayed by `plotNet()`. For example, `show_nets <- c("Tree_4", "Dense_8")` selects two networks. After fitting, rerun that cell and Sections 2.2 and 3.2 to change which networks appear. The panels share [node positions](simulation_node_layouts.csv) across methods. The default panels show a reference row and all nine methods for sparse, tree and dense networks with 3 and 9 states. The count panels use the first realization. The metric plots and paired tests cover all fitted methods. The tables and plots show Recall, Precision, Relaxed precision, Jaccard index and Hamming distance in that order.

## Data and plots

The [reference table](reference_networks.csv) lists one bnlearn model string per DAG, including isolated nodes. For example, `[A][B|A][C][D]` represents A → B with C and D isolated. In `[D|A:B]`, A and B are both parents of D.

Both simulations use these 21 networks. Each dataset contains 500 features, 50 endpoint cells per state and 100 transition cells per edge. The [Gaussian generator](scripts/gaussian.R) provides continuous expression profiles and transition positions. The count model reuses those positions and calibrates expression and sequencing depth using the 5,035 cells from mouse M1 in the regional intestinal atlas. The notebook caches the source file in `cache/`. Use `CAUSFATE_SIM_CACHE` for a different cache directory or `CAUSFATE_HABER_GZ` for an existing compressed copy. [Haber et al., Nature (2017)](https://doi.org/10.1038/nature24489) · [GEO regional UMI counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92332/suppl/GSE92332_Regional_UMIcounts.txt.gz)

The [Gaussian](gaussian_fingerprints.csv) and [count](count_fingerprints.csv) files contain SHA-256 checksums for verifying the generated matrices and cell labels. Gaussian expression is checked at six decimal places and bitwise agreement is also reported. Count matrices and state labels must match exactly.

Each dot over a bar represents one reference graph. In the lollipop plot, each line connects a method’s root-informed and root-free means. Count realizations are averaged within graph before calculating the overall mean and standard deviation. Paired two-sided Wilcoxon signed-rank tests compare CausFate with each comparator across the same reference graphs.
