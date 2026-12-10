# CausFate

CausFate is an R package for reconstructing directed cell-state transition networks and prioritizing candidate fate determinants. It fits a network to cell-state profiles, perturbs individual features or propagates perturbations through a gene regulatory network (GRN), and ranks features by their effects on transitions.

![CausFate workflow for network reconstruction and perturbation-based feature ranking](CausFate%20workflow.png)

## Notebooks and data

| To reproduce | Start here |
|---|---|
| Generate the Gaussian and count-based simulation datasets | [Simulation notebook](reproduction/simulations/generate_datasets.ipynb) · [Data sources, commands and validation](reproduction/simulations/README.md) |
| Fit networks to simulated data, score the predictions and run paired statistical tests | [Simulation benchmark notebook](reproduction/simulations/benchmark_networks.ipynb) |
| Learn a network and rank genes in single-cell or bulk data | [HMR single-cell tutorial](tutorials/single-cell.ipynb) · [HMMA bulk tutorial](tutorials/bulk.ipynb) |
| Run the network benchmark examples | [Benchmark guide](benchmark/README.md) |
| Recreate the software environment | [R and Python environments](reproduction/environment/README.md) |

The simulation notebook uses the same 21 reference DAGs for both expression models. It generates one Gaussian dataset and three count datasets per DAG. The notebook includes a small example and checks the generated matrices and cell-state labels against the benchmark fingerprints.

## Installation

Use R with a C++ toolchain. The reproducibility environment is pinned to R 4.4.3. For the recorded package versions and the optional CellOracle environment, see the [environment guide](reproduction/environment/README.md).

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("graph", "Rgraphviz"))
remotes::install_version("bnlearn", version = "4.9.4", upgrade = "never")
remotes::install_github("Lan-lab/CausFate", upgrade = "never")
```

Load the package with `library(causfate)`. Seurat is installed with CausFate for the bundled single-cell HMR object. CellOracle and Python are needed for GRN propagation. The single-feature knockout and network reconstruction run in R.

## Quick start

This example uses 100 features and five states from the bundled mouse hematopoiesis microarray dataset, `HMMA`. In bulk mode, rows are features and columns are states.

```r
library(causfate)
data(HMMA, package = "causfate")
x <- HMMA[seq_len(100), c("HSC", "MPPa", "MPPb", "sCMP", "GMP")]

dag <- learnDAG(x, mode = "bulk", root = "HSC")
bnlearn::arcs(dag)

ko <- PerturbResult(dag = dag, data = x, mode = "bulk")
score <- sort(rowSums(abs(ko$effects)), decreasing = TRUE)
head(score)
```

`ko$effects` has one row per feature and one column per directed transition. The default metric, `diff_mean`, is the mean reference edge coefficient minus the mean perturbed coefficient. Summing the absolute effects gives a global score. The [single-cell tutorial](tutorials/single-cell.ipynb) uses the bundled HMR dataset and demonstrates how to supply cell-state labels.

## Network learning

By default, `learnDAG()` uses SLOPcor (shrinkage-based smallest low-order partial correlation). For each pair of states it calculates the marginal correlation and the first-order partial correlations, conditioning on every other state in turn. It ranks pairs by the smallest absolute value among these correlations, using a shrinkage estimate of the state correlation matrix. [0–1 graph criterion](https://doi.org/10.2202/1544-6115.1170) · [Correlation shrinkage](https://doi.org/10.2202/1544-6115.1175)

For single-cell inputs, the default workflow draws ten within-state bootstrap samples and learns candidate DAGs at 20 skeleton densities per draw. It pools edge counts across samples and densities. Local pruning builds an acyclic consensus, exploring both directions when their counts are tied and both directions are admissible. It selects the completed DAG with the highest Gaussian BIC and applies coefficient-based refinement once. Bulk mode learns candidates from the supplied feature-by-state profiles.

```r
library(Seurat)
data(HMR, package = "causfate")
dag <- learnDAG(HMR, root = "LTHSC", ugMethod = "slopcor")
```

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

## License

CausFate is distributed under the [MIT license](LICENSE.md). The CMI2NI implementation includes code from Minzhe Zhang’s geneck, with its attribution and CC BY 3.0 license recorded in the [source file](R/geneck_methods.R).
