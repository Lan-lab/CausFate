# Simulation benchmark

The [executed R notebook](generate_datasets.ipynb) generates the data, learns networks, plots the inferred and reference graphs, computes five reconstruction metrics and tests paired differences. The network panels, metric barplots and tables appear inline. In an interactive session, the generated datasets, fitted networks and test results are available as `datasets`, `networks` and `tests`.

| Mode | Reference graphs | Gaussian datasets | Count datasets |
| --- | --- | ---: | ---: |
| `full` (default) | Sparse, tree and dense graphs with 3–9 nodes | 21 | 63 |
| `small` | Three-node tree | 1 | 1 |

## Run the notebook

Install CausFate [directly from GitHub](../../README.md#installation), then set up the [R notebook environment](../environment/README.md#run-r-notebooks). From `reproduction/simulations`, open `generate_datasets.ipynb` with an R kernel and run all cells. For a command-line run, use:

```sh
cd reproduction/simulations
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
jupyter execute --timeout=-1 --inplace generate_datasets.ipynb
```

- Set `CAUSFATE_SIM_MODE=small` for a quick run. A single reference graph per cohort suffices for plotting but does not give a paired test across graphs.
- The default run fits CausFate, MMHC, RSMAX2 and H2PC. On Linux or macOS, `CAUSFATE_SIM_WORKERS` controls the number of datasets fitted in parallel.
- To include PC-stable, FGES, NOTEARS, GOLEM and DAG-GNN, follow the [comparator setup](../../benchmark/README.md), set `CAUSFATE_GRADIENT_PYTHON` to the comparator environment’s Python executable, and use `CAUSFATE_SIM_METHODS=all` with one worker.

## Data and plots

Both data models use the same [reference edges](reference_edges.csv). Each dataset contains 500 features, 50 endpoint cells per state and 100 transition cells per edge. The [Gaussian generator](gaussian.R) provides continuous expression profiles and transition positions. The count model reuses those positions and calibrates expression and sequencing depth using the 5,035 cells from mouse M1 in the regional intestinal atlas. The notebook caches the source file in `cache/`. Use `CAUSFATE_SIM_CACHE` for a different cache directory or `CAUSFATE_HABER_GZ` for an existing compressed copy. [Haber et al., Nature (2017)](https://doi.org/10.1038/nature24489) · [GEO regional UMI counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92332/suppl/GSE92332_Regional_UMIcounts.txt.gz)

The notebook checks matrix and label fingerprints for [Gaussian](gaussian_fingerprints.csv) and [count](count_fingerprints.csv) data. Gaussian expression is checked at six decimal places and bitwise agreement is also reported. Count matrices and state labels must match exactly.

The network panels show the three- and nine-state examples at fixed node positions across methods, with the first realization shown for count data. To display any other simulated graph, pass its fits to `plotSimulationNetworks()`. For example, after a full run:

```r
plotSimulationNetworks(networks["Dense_5"], truth_by_graph, node_labels = TRUE)
```

Each dot in the metric plots represents one reference graph. Count realizations are averaged within graph before calculating the overall mean and standard deviation. Paired two-sided Wilcoxon signed-rank tests compare CausFate with each comparator across the same reference graphs.
