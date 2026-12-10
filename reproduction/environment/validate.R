library(causfate)
stopifnot(packageVersion("causfate") == "1.1.0")
data("HMMA", package = "causfate")
stopifnot(identical(dim(HMMA), c(21678L, 11L)))

set.seed(71)
values <- matrix(rnorm(120), nrow = 30L,
                 dimnames = list(paste0("g", seq_len(30L)), LETTERS[1:4]))
values[, "B"] <- values[, "A"] + 0.25 * values[, "B"]
net <- learnDAG(values, mode = "bulk", params = c(0.3, 0.5),
                root = "A", n_features = NULL)
stopifnot(inherits(net, "bn"), identical(bnlearn::nodes(net), colnames(values)))

# A fixed DAG gives the perturbation check a known edge, independently of learning.
dag <- bnlearn::model2network("[A][B|A][C][D]")
result <- PerturbResult(dag, values, mode = "bulk", perturbation = "single_feature",
                        perturb_ratio = 0, dist_metric = "diff_mean")
stopifnot(identical(rownames(result$effects), rownames(values)),
          identical(colnames(result$effects), "A~B"),
          all(is.finite(result$effects[[1]])),
          identical(result$effects, EffectMatrix(result)))

if ("--with-hmr" %in% commandArgs(trailingOnly = TRUE)) {
    stopifnot(requireNamespace("Seurat", quietly = TRUE))
    data("HMR", package = "causfate")
    stopifnot(identical(dim(HMR), c(40198L, 716L)),
              length(unique(HMR$celltype)) == 6L)
}
message("CausFate ", packageVersion("causfate"), " validation passed.")
