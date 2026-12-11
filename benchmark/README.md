# Network reconstruction examples

## Fit a Gaussian example

Install CausFate from this checkout, then run the following commands from the repository root. The first command generates a three-state tree, fits a CausFate network and plots it alongside the known reference.

```sh
Rscript benchmark/simulation_causfate.R
CAUSFATE_ROOT=none Rscript benchmark/simulation_causfate.R Tree_3
CAUSFATE_SKELETON=cmi2ni Rscript benchmark/simulation_causfate.R Dense_5
Rscript benchmark/simulation_causfate.R all
```

Choose a graph ID such as `Sparse_5`, `Tree_5`, `Dense_5` or `Disconnected_5`. Each family supports 3–9 states. The script generates Gaussian expression values and transition labels with the public generator and its reference edge table. A transition cell receives the state of the endpoint with the larger mixture weight. The disconnected graphs serve as additional edge-free controls. For both Gaussian and count data, follow the [simulation benchmark notebook](../reproduction/simulations/simulation_benchmark.ipynb).

The example keeps all 500 simulated features in generator order and sets A as the root by default. It uses seed 42, ten draws with replacement at each state's original size, 20 SLOPcor skeleton densities (0.05–1), and hill climbing. CMI2NI uses 20 thresholds (0.05–0.24). All 200 candidates contribute to the joint edge count. `local_pruning()` resolves ambiguous reciprocal votes on the full-data state means. `trimDAG()` refines states with at least two parents using a coefficient-share cutoff of 0.3.

Each run writes a two-page PDF and an RDS with the reference and learned `bn` graphs. Candidate grids are cached by package version, skeleton, root, seed and case. Files go under `benchmark/results/` by default. Set `CAUSFATE_OUTPUT_DIR` to choose another directory.

## Fit other methods

Source `benchmark/benchmark_functions.R` in R. Each comparator takes a numeric table with features in rows and states in columns. Pass a state name as `root` to forbid incoming edges to that state, or `NULL` to learn without a root constraint.

```r
source("benchmark/benchmark_functions.R")
sim <- generateSimulationData(3, "tree")
expression <- SeuratObject::LayerData(sim$Seurat_obj, assay = "RNA", layer = "data")
mem <- causfate::gem2mem(expression, sim$Seurat_obj$celltype, "mean")

classical <- benchmarkNets(mem, root = "A")    # MMHC, RSMAX2 and H2PC
pc_fges <- benchmarkPCFGES(mem, root = "A")    # PC-stable and FGES
attr(pc_fges, "status")
attr(pc_fges, "errors")
```

PC-stable uses bnlearn's Fisher Z test at `alpha = 0.05`. It returns a DAG extension when one exists. Otherwise it retains the raw partially directed graph and records the reason in `pc_extension_error`. In this representation, `nrow(bnlearn::arcs(net))` counts two directional records for each unresolved adjacency. [bnlearn](https://www.bnlearn.com/)

The FGES wrapper targets causalDisco 1.2.1 with Tetrad 7.6.10, a SEM-BIC penalty discount of 2, JDK 21 or later, and the R packages caugi and rJava. Install Tetrad with `causalDisco::install_tetrad()` and run `configureTetrad()` before calling the wrapper. With its default `continue_on_error = TRUE`, `benchmarkPCFGES()` records each method's error and returns the other method's result when available. [causalDisco](https://github.com/disco-coders/causalDisco)

For a new FGES installation, choose a Tetrad directory before starting the notebook and keep the same environment variables set for the run. Point `JAVA_HOME` at your JDK 21 installation.

```sh
export PATH="$JAVA_HOME/bin:$PATH"
export TETRAD_DIR="$PWD/.tetrad"
mkdir -p "$TETRAD_DIR"
Rscript -e 'causalDisco::install_tetrad()'
Rscript -e 'print(causalDisco::verify_tetrad())'
```

The three Python entry points read a numeric CSV with one header per state. Each accepts `--input`, `--output-dir`, and `--root` (a state name or `none`). See the script's `--help` for fitting options. NOTEARS uses NumPy, pandas, SciPy and NetworkX. GOLEM and DAG-GNN also use PyTorch and gCastle 1.0.4. The adapters add an optional mask on incoming root edges during fitting. The NOTEARS solver follows the linear implementation by Zheng and colleagues. The GOLEM and DAG-GNN adapters build on the corresponding gCastle models. [NOTEARS](https://github.com/xunzheng/notears) · [gCastle 1.0.4](https://pypi.org/project/gcastle/1.0.4/) · [adapter license](LICENSE-APACHE-2.0.txt)

```r
python <- configureGradientBenchmark(Sys.which("python"), "benchmark")
gradient <- benchmarkGradientNets(
  mem, root = "A", python = python$python, script_dir = python$script_dir,
  output_dir = file.path("benchmark", "results", "gradient", "Tree_3")
)
```
