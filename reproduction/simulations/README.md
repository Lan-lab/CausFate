# Simulation benchmark

The [executed R notebook](simulation_benchmark.ipynb) generates the data, learns networks, plots the inferred and reference graphs, computes five reconstruction metrics and tests paired differences. The network panels, metric barplots and tables appear inline. In an interactive session, the generated datasets, fitted networks and test results are available as `datasets`, `networks` and `tests`.

| Mode | Reference graphs | Gaussian datasets | Count datasets |
| --- | --- | ---: | ---: |
| `full` (default) | Sparse, tree and dense graphs with 3–9 nodes | 21 | 63 |
| `small` | Three-node tree | 1 | 1 |

## Installation

Run the setup commands from the root of a [CausFate checkout](https://github.com/Lan-lab/CausFate). The notebook uses the reference graphs and benchmark scripts in this repository.

### R and Jupyter

The recorded environment uses R 4.4.3 and Python 3.10. Building R packages from source requires a C++ compiler and the system libraries for the R dependencies, including ZeroMQ for IRkernel. Install CausFate and register the R kernel in a Jupyter environment.

```sh
python3.10 -m venv .causfate-jupyter
. .causfate-jupyter/bin/activate
python -m pip install -r reproduction/environment/notebook-python-3.10.txt
Rscript -e 'install.packages(c("remotes", "BiocManager", "IRkernel", "data.table", "digest", "ggplot2"), repos="https://cloud.r-project.org")'
Rscript -e 'BiocManager::install(c("graph", "Rgraphviz"), ask=FALSE, update=FALSE)'
Rscript -e 'remotes::install_version("bnlearn", version="4.9.4", repos="https://cloud.r-project.org", upgrade="never")'
Rscript -e 'remotes::install_github("Lan-lab/CausFate", upgrade="never")'
Rscript -e 'IRkernel::installspec(name="ir", displayname="R (CausFate)", prefix=Sys.getenv("VIRTUAL_ENV"))'
```

For the four R methods (CausFate, MMHC, RSMAX2 and H2PC), set `CAUSFATE_SIM_METHODS=r` and continue to [Run the notebook](#run-the-notebook). Set `CAUSFATE_SIM_METHODS=all` for the nine-method run and install the following dependencies.

### Additional comparators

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

NOTEARS, GOLEM and DAG-GNN use a separate Python environment. The recorded run used CPU versions of the packages.

```sh
python3.10 -m venv .causfate-comparators
export CAUSFATE_GRADIENT_PYTHON="$PWD/.causfate-comparators/bin/python"
"$CAUSFATE_GRADIENT_PYTHON" -m pip install --extra-index-url https://download.pytorch.org/whl/cpu -r reproduction/environment/comparator-python-3.10.txt
"$CAUSFATE_GRADIENT_PYTHON" -m pip check
```

The Python adapters support root constraints during fitting. [NOTEARS](https://github.com/xunzheng/notears) · [gCastle](https://pypi.org/project/gcastle/1.0.4/) · [Adapter license](../../benchmark/LICENSE-APACHE-2.0.txt)

## Run the notebook

Open [simulation_benchmark.ipynb](simulation_benchmark.ipynb) with the R kernel and run all cells. To execute it from the repository root on the command line, use the following commands.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd reproduction/simulations
jupyter execute --timeout=-1 --inplace simulation_benchmark.ipynb
```

The default run fits four methods on 84 datasets. Set these environment variables before starting Jupyter to change the run.

| Variable | Options |
| --- | --- |
| `CAUSFATE_SIM_MODE` | `full` (default) or `small` for one three-node tree per cohort |
| `CAUSFATE_SIM_METHODS` | `all` for nine methods or `r` (default) for the four R methods |
| `CAUSFATE_SIM_WORKERS` | Number of workers for the R methods. Use one worker for all nine methods. |

## Data and plots

Both data models use the same [reference edges](reference_edges.csv). Each dataset contains 500 features, 50 endpoint cells per state and 100 transition cells per edge. The [Gaussian generator](gaussian.R) provides continuous expression profiles and transition positions. The count model reuses those positions and calibrates expression and sequencing depth using the 5,035 cells from mouse M1 in the regional intestinal atlas. The notebook caches the source file in `cache/`. Use `CAUSFATE_SIM_CACHE` for a different cache directory or `CAUSFATE_HABER_GZ` for an existing compressed copy. [Haber et al., Nature (2017)](https://doi.org/10.1038/nature24489) · [GEO regional UMI counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92332/suppl/GSE92332_Regional_UMIcounts.txt.gz)

The notebook checks matrix and label fingerprints for [Gaussian](gaussian_fingerprints.csv) and [count](count_fingerprints.csv) data. Gaussian expression is checked at six decimal places and bitwise agreement is also reported. Count matrices and state labels must match exactly.

Each dot in the metric plots represents one reference graph. Count realizations are averaged within graph before calculating the overall mean and standard deviation. Paired two-sided Wilcoxon signed-rank tests compare CausFate with each comparator across the same reference graphs.

## Recorded environments

The [notebook R lockfile](../environment/notebook-renv.lock) and [core R lockfile](../environment/renv.lock) record the package versions for the R workflows. The [Jupyter dependencies](../environment/notebook-python-3.10.txt) and [comparator dependencies](../environment/comparator-python-3.10.txt) are pinned separately. The optional [CellOracle environment](../environment/celloracle-python-3.10.txt) is used for GRN perturbation analyses.
