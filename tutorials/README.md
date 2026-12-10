# Tutorials

Both notebooks use datasets bundled with the R package. Each runs from data loading through graph learning, a reference-network plot and feature ranking.

- [Single-cell RNA](single-cell.ipynb) learns a six-state network from normalized HMR expression and estimates knockout effects across cell samples.
- [Bulk expression](bulk.ipynb) uses the 2,000 highest-variance HMMA features for candidate voting, cycle removal, coefficient-based trimming and knockout.

Install CausFate from the repository root and open a notebook in Jupyter with an R kernel. If R is missing from the kernel list, install the IRkernel R package and run `IRkernel::installspec()`. The [notebook environment](../reproduction/environment/README.md) includes the command-line runner. From the repository root, run either example as follows.

```sh
jupyter execute --timeout=7200 --output=single-cell.executed tutorials/single-cell.ipynb
jupyter execute --timeout=7200 --output=bulk.executed tutorials/bulk.ipynb
```

The single-cell tutorial retains all 716 bundled HMR cells and excludes 88 ERCC spike-ins and three read-assignment counters. For the manuscript’s HMR analysis, follow the [Figure 4 model-fitting notebook](../reproduction/figures/Fig4_refit.ipynb) and the [Figure 4 panel notebook](../reproduction/figures/Fig4.ipynb).
