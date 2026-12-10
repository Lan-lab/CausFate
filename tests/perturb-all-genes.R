library(causfate)

set.seed(82)
x <- matrix(rnorm(60), 10L, dimnames = list(paste0("g", 1:10), letters[1:6]))
states <- rep(c("A", "B"), each = 3L)
dag <- bnlearn::model2network("[A][B|A]")
wasserstein <- if (requireNamespace("transport", quietly = TRUE)) c("W1", "W2")
metrics <- c("diff_mean", wasserstein, "energy", "mmd")

for (metric in metrics) {
  result <- PerturbResult(dag, x, states, perturbation = "single_feature",
                          dist_metric = metric, n_sample = 2, resampling_fraction = 1)
  stopifnot(identical(rownames(result$effects), rownames(x)),
            identical(result$effects, EffectMatrix(result)),
            identical(result$effects, EffectMatrix(result, metric)),
            all(result$gene_method == "single_feature"))
}

if (identical(Sys.getenv("CAUSFATE_TEST_CELLORACLE"), "true")) {
  set.seed(33)
  driver <- sample(8:48, 100, replace = TRUE)
  counts <- rbind(driver, driver + sample(0:3, 100, TRUE), driver + sample(0:2, 100, TRUE),
                  matrix(rpois(900, 25), 9))
  rownames(counts) <- paste0("g", 1:12)
  colnames(counts) <- paste0("cell", 1:100)
  obj <- Seurat::NormalizeData(Seurat::CreateSeuratObject(counts), verbose = FALSE)
  obj$celltype <- rep(c("A", "B"), each = 50)
  prior <- data.frame(peak_id = paste0("p", 1:11), gene_short_name = rownames(counts)[1:11], g1 = 1L)
  set.seed(33)
  reticulate::py_run_string("import random, numpy as np\nrandom.seed(33)\nnp.random.seed(33)")
  trained <- PrepareCellOracle(obj, prior, tempfile(), n_pca_dims = 3L, n_jobs = 1L,
                               threshold_number = 3L)
  run <- function(...) PerturbResult(dag, obj, oracle = trained$oracle, links = trained$links,
                                     layer = "data", ...)
  edges <- lapply(c("A", "B"), function(state) {
    reticulate::py_to_r(trained$links$filtered_links[[state]])
  })
  members <- unique(unlist(lapply(edges, function(e) c(as.character(e$source), as.character(e$target)))))
  sinks <- setdiff(members, "g1")
  outside <- setdiff(rownames(obj), members)
  stopifnot("g1" %in% members, length(sinks) > 0, "g12" %in% outside)

  direct <- run(perturbation = "single_feature", resampling_fraction = 1)
  legacy <- GRNPerturbResult(obj, dag, oracle = trained$oracle, links = trained$links,
                             layer = "data", save_dir = tempfile(), verbal = FALSE)
  regulators <- colnames(legacy$perturb[[1L]])
  stopifnot(identical(regulators, "g1"))
  for (metric in metrics) {
    mixed <- run(metric = metric)
    stopifnot(identical(names(mixed$gene_method), rownames(obj)),
              setequal(names(mixed$gene_method)[mixed$gene_method == "GRN"], regulators),
              all(mixed$gene_method[sinks] == "single_feature"),
              all(mixed$gene_method[outside] == "single_feature"),
              identical(rownames(mixed$effects), rownames(obj)),
              identical(mixed$effects, EffectMatrix(mixed, metric)),
              identical(mixed$effects, EffectMatrix(mixed)))
  }
  # Outside-network KO agrees with a standalone all-cell fit. On this nonnegative
  # layer, a terminal network gene can likewise change only its own expression.
  single <- c(outside, sinks)
  stopifnot(isTRUE(all.equal(mixed$perturb[[1L]][, single, drop = FALSE],
                             direct$perturb[[1L]][, single, drop = FALSE], tolerance = 1e-10)),
            isTRUE(all.equal(mixed$perturb[[1L]][, "g1"], legacy$perturb[[1L]][, "g1"], tolerance = 1e-12)))
  selected <- c("g12", "g1")
  metric <- if (length(wasserstein)) "W2" else "energy"
  restricted <- run(genes = selected, metric = metric)
  stopifnot(identical(restricted$effects, EffectMatrix(mixed, metric)[selected, , drop = FALSE]))
}
