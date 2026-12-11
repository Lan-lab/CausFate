# CausFate

CausFate is an R package for reconstructing directed cell-state transition networks and prioritizing candidate fate determinants. It fits a network to cell-state profiles, perturbs individual features or propagates perturbations through a gene regulatory network (GRN), and ranks features by their effects on transitions.

## Notebooks and data

| To reproduce | Start here |
|---|---|
| Generate simulated data, learn networks, plot reconstruction metrics and run paired tests | [Simulation benchmark notebook](benchmark/simulation_benchmark.ipynb) · [Setup and data sources](benchmark/README.md) |
| Learn a network and rank genes in single-cell or bulk data | [HMR single-cell tutorial](tutorials/single-cell.ipynb) · [HMMA bulk tutorial](tutorials/bulk.ipynb) |

The simulation notebook compares nine methods with and without a designated root. It generates one Gaussian dataset and three count datasets for each of 21 reference DAGs. A small example runs the same nine methods on a three-state tree.

## Installation

Network learning and single-feature knockout run in R. The [R package versions](environment/renv.lock) were tested with R 4.4.3.

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("graph", "Rgraphviz"))
remotes::install_version("bnlearn", version = "4.9.4", upgrade = "never")
remotes::install_github("Lan-lab/CausFate", upgrade = "never")
```

### Optional GRN-based perturbation

GRN-based perturbation uses [CellOracle](https://morris-lab.github.io/CellOracle.documentation/installation/index.html) 0.18.0 through the R package `reticulate`. CellOracle, Jupyter and the simulation benchmark share one [Python 3.10.12 environment](environment/requirements.txt). Set it up once from the repository root on Linux x86-64. If you already set up the [notebooks](benchmark/README.md#r-and-jupyter), reuse their `.venv`.

```sh
python3.10 -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade -c environment/requirements.txt pip
python -m pip install -c environment/requirements.txt setuptools wheel Cython numpy pysam
python -m pip install --no-build-isolation --no-deps -c environment/requirements.txt velocyto
python -m pip install --find-links https://download.pytorch.org/whl/cpu/torch/ -r environment/requirements.txt
python -m pip check
```

Install `reticulate` once in R.

```r
remotes::install_version("reticulate", version = "1.47.0", upgrade = "never")
```

Before starting R, select this environment in the same shell.

```sh
. .venv/bin/activate
export RETICULATE_PYTHON="$VIRTUAL_ENV/bin/python"
```

## Quick start

This example uses 100 features and five states from the bundled mouse hematopoiesis microarray dataset, `HMMA`. In bulk mode, rows are features and columns are states.

```r
library(causfate)
data(HMMA)
x <- HMMA[seq_len(100), c("HSC", "MPPa", "MPPb", "sCMP", "GMP")]

dag <- learnDAG(x, mode = "bulk", root = "HSC")
bnlearn::arcs(dag)
plotNet(dag)

ko <- PerturbResult(dag = dag, data = x, mode = "bulk")
score <- sort(rowSums(abs(ko$effects)), decreasing = TRUE)
head(score)
```

`ko$effects` has one row per feature and one column per directed transition. The default metric, `diff_mean`, is the mean reference edge coefficient minus the mean perturbed coefficient. Summing the absolute effects gives a global score. The [single-cell tutorial](tutorials/single-cell.ipynb) uses the bundled HMR dataset and demonstrates how to supply cell-state labels.

## Network learning

By default, `learnDAG()` uses SLOPcor (shrinkage-based smallest low-order partial correlation). For each pair of states it calculates the marginal correlation and the first-order partial correlations, conditioning on every other state in turn. It ranks pairs by the smallest absolute value among these correlations, using a shrinkage estimate of the state correlation matrix. [0–1 graph criterion](https://doi.org/10.2202/1544-6115.1170) · [Correlation shrinkage](https://doi.org/10.2202/1544-6115.1175)

For single-cell inputs, the default workflow draws ten within-state bootstrap samples and learns candidate DAGs at 20 skeleton densities per draw. It pools edge counts across samples and densities. Local pruning builds an acyclic consensus, exploring both directions when their counts are tied and both directions are admissible. It selects the completed DAG with the highest Gaussian BIC and applies coefficient-based refinement once. Bulk mode learns candidates from the supplied feature-by-state profiles.

```r
library(causfate)
data(HMR)
dag <- learnDAG(HMR, root = "LTHSC", ugMethod = "slopcor")  # optionally use ugMethod = "cmi2ni"
```

Use `plotNet(dag, ref = ref_net)` to compare an inferred network with a reference. For multiple methods, pass a named list of networks to `plotNet()` to share the reference layout. Without a reference, each network is laid out independently.

See `?learnDAG`, `?BNLearning`, `?local_pruning` and `?trimDAG` for feature selection, alternative skeleton settings and refinement.

## Perturbation options

The default is a single-feature knockout with `diff_mean`. For single-cell inputs, reference and perturbation fits use the same cells within each draw. Use `resampling_fraction = 1` for all cells. Other supported effects include the 1- and 2-Wasserstein distances, energy distance and maximum mean discrepancy.

For GRN propagation, supply a matched CellOracle model and Links file for the data. The method applies GRN knockout to eligible regulators and single-feature knockout to the remaining genes. The returned `gene_method` records which approach was used for each gene.

```r
grn_ko <- PerturbResult(
  dag = dag, data = HMR, perturbation = "GRN",
  oracle = oracle_file, links = links_file, layer = "data",
  dist_metric = "diff_mean"
)
table(grn_ko$gene_method)
```

To train the model from raw counts and a promoter prior, supply `grn = ref_grn(prior = promoter_prior)` and a `save_dir`, or call `PrepareCellOracle()` separately. See `?PerturbResult`, `?ref_grn` and `?EffectMatrix` for the full interface.

![CausFate workflow for network reconstruction and perturbation-based feature ranking](CausFate%20workflow.png)
