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

Run the setup commands from the root of a [CausFate checkout](https://github.com/Lan-lab/CausFate). The notebook uses the [reference edges](reference_edges.csv) and [benchmark scripts](scripts/) in this repository.

### R and Jupyter

The notebook uses R 4.4.3 and Jupyter under Python 3.10.12. Install CausFate and register the R kernel in a Jupyter environment.

```sh
python3.10 -m venv .causfate-jupyter
. .causfate-jupyter/bin/activate
python -m pip install -r environment/notebook-python-3.10.txt
Rscript -e 'install.packages(c("remotes", "BiocManager", "IRkernel", "data.table", "digest", "ggplot2", "patchwork"), repos="https://cloud.r-project.org")'
Rscript -e 'BiocManager::install(c("graph", "Rgraphviz"), ask=FALSE, update=FALSE)'
Rscript -e 'remotes::install_version("bnlearn", version="4.9.4", repos="https://cloud.r-project.org", upgrade="never")'
Rscript -e 'remotes::install_github("Lan-lab/CausFate", upgrade="never")'
Rscript -e 'IRkernel::installspec(name="ir", displayname="R (CausFate)", prefix=Sys.getenv("VIRTUAL_ENV"))'
```

### Java and Python for the benchmark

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

NOTEARS, GOLEM and DAG-GNN use a separate Python 3.9.25 environment. The benchmark uses PyTorch 1.13.1 on CPU with seed 42. DAG-GNN results can vary with the numerical environment.

```sh
python3.9 -m venv .causfate-comparators
export CAUSFATE_GRADIENT_PYTHON="$PWD/.causfate-comparators/bin/python"
"$CAUSFATE_GRADIENT_PYTHON" -m pip install --extra-index-url https://download.pytorch.org/whl/cpu -r environment/comparator-python-3.9.txt
"$CAUSFATE_GRADIENT_PYTHON" -m pip check
```

The Python adapters support root constraints during fitting. [NOTEARS](https://github.com/xunzheng/notears) · [gCastle](https://pypi.org/project/gcastle/1.0.4/)

## Run the notebook

Open [simulation_benchmark.ipynb](simulation_benchmark.ipynb) with the R kernel and run all cells. To execute it from the repository root on the command line, use the following commands.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd benchmark
jupyter execute --timeout=-1 --inplace simulation_benchmark.ipynb
```

Both modes fit all nine methods under both root settings. The full run uses 84 datasets. Set these environment variables before starting Jupyter to change the run.

| Variable | Options |
| --- | --- |
| `CAUSFATE_SIM_MODE` | `full` (default) or `small` for one three-node tree per cohort |
| `CAUSFATE_SIM_WORKERS` | Number of independent R processes, default 1. Each worker starts its own JVM. |

## Network panels

Set `shown_methods` and `show_nets` in the first code cell to choose the methods and graphs displayed by `plotNet()`. For example, `show_nets <- c("Tree_4", "Dense_8")` selects two networks. After fitting, rerun that cell and Sections 2.2 and 3.2 to change which networks appear. The panels share [node positions](simulation_node_layouts.csv) across methods. The default panels show a reference row and all nine methods for sparse, tree and dense networks with 3 and 9 states. The count panels use the first realization. The metric plots and paired tests cover all fitted methods. The tables and plots show Recall, Precision, Relaxed precision, Jaccard index and Hamming distance in that order.

## Data and plots

Both data models use the same [reference edges](reference_edges.csv). Each dataset contains 500 features, 50 endpoint cells per state and 100 transition cells per edge. The [Gaussian generator](scripts/gaussian.R) provides continuous expression profiles and transition positions. The count model reuses those positions and calibrates expression and sequencing depth using the 5,035 cells from mouse M1 in the regional intestinal atlas. The notebook caches the source file in `cache/`. Use `CAUSFATE_SIM_CACHE` for a different cache directory or `CAUSFATE_HABER_GZ` for an existing compressed copy. [Haber et al., Nature (2017)](https://doi.org/10.1038/nature24489) · [GEO regional UMI counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92332/suppl/GSE92332_Regional_UMIcounts.txt.gz)

The notebook checks matrix and label fingerprints for [Gaussian](gaussian_fingerprints.csv) and [count](count_fingerprints.csv) data. Gaussian expression is checked at six decimal places and bitwise agreement is also reported. Count matrices and state labels must match exactly.

Each dot over a bar represents one reference graph. In the lollipop plot, each line connects a method’s root-informed and root-free means. Count realizations are averaged within graph before calculating the overall mean and standard deviation. Paired two-sided Wilcoxon signed-rank tests compare CausFate with each comparator across the same reference graphs.

## Recorded versions

All three notebooks used CausFate 1.1.0 with R 4.4.3 and the same [R package versions](../environment/renv.lock). The Python environments were separate.

| Task | Python | NumPy | Dependencies |
| --- | --- | --- | --- |
| Jupyter | 3.10.12 | 2.2.6 | [Notebook requirements](../environment/notebook-python-3.10.txt) |
| NOTEARS, GOLEM and DAG-GNN | 3.9.25 | 1.23.5 | [Comparator requirements](../environment/comparator-python-3.9.txt) |
| Optional GRN perturbation with CellOracle 0.18.0 | 3.10.12 | 1.26.4 | [CellOracle requirements](../environment/celloracle-python-3.10.txt) |
