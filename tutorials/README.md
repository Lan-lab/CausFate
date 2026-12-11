# Tutorials

Both notebooks use datasets bundled with the R package. Each runs from data loading through graph learning, a reference-network plot and feature ranking.

- [Single-cell RNA](single-cell.ipynb) learns a six-state network from normalized HMR expression and estimates knockout effects across cell samples.
- [Bulk expression](bulk.ipynb) uses the 2,000 highest-variance HMMA features for candidate voting, cycle removal, coefficient-based trimming and knockout.

Follow the [R and Jupyter setup](../reproduction/simulations/README.md#r-and-jupyter). Open either notebook with the R kernel or run it from the repository root.

```sh
jupyter execute --timeout=7200 --output=single-cell.executed tutorials/single-cell.ipynb
jupyter execute --timeout=7200 --output=bulk.executed tutorials/bulk.ipynb
```

The single-cell tutorial retains all 716 bundled HMR cells and excludes 88 ERCC spike-ins and three read-assignment counters.
