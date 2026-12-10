# Exercise the public prior-only call with real CellOracle when available.
if (identical(Sys.getenv("CAUSFATE_TEST_CELLORACLE"), "true")) {
  library(causfate)
  library(Seurat)
  set.seed(43)
  driver <- sample(5:40, 100, replace = TRUE)
  counts <- rbind(driver, t(replicate(11, driver + sample(0:3, 100, replace = TRUE))),
                  matrix(rpois(12 * 100, 20), nrow = 12))
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  obj <- NormalizeData(CreateSeuratObject(counts), verbose = FALSE)
  obj$celltype <- rep(c("A", "B"), each = 50)
  dag <- bnlearn::model2network("[A][B|A]")
  prior <- data.frame(peak_id = paste0("p", 1:24), gene_short_name = rownames(counts), g1 = 1L)
  edge_counts <- function(grouped = FALSE, ...) {
    directory <- tempfile()
    set.seed(13)
    reticulate::py_run_string("import random, numpy as np\nrandom.seed(13)\nnp.random.seed(13)")
    if (grouped) {
      options <- ref_grn(prior = prior, n_pca_dims = 3L, n_jobs = 1L, ...)
      PerturbResult(dag = dag, data = obj, grn = options, save_dir = directory)
    } else {
      PerturbResult(dag = dag, data = obj, grn_prior = prior, save_dir = directory,
                    n_pca_dims = 3L, n_jobs = 1L, ...)
    }
    co <- reticulate::import("celloracle", convert = FALSE)
    oracle <- co$load_hdf5(file.path(directory, "celloracle", "CIBER.celloracle.oracle"))
    stopifnot(as.integer(reticulate::py_to_r(oracle$k_knn_imputation)) == floor(0.025 * ncol(obj)))
    links <- co$load_hdf5(file.path(directory, "celloracle", "CIBER.celloracle.links"))
    vapply(c("A", "B"), function(state) {
      reticulate::py_len(links$filtered_links[[state]])
    }, integer(1))
  }
  stopifnot("threshold_number" %in% names(formals(PrepareCellOracle)),
            "threshold_number" %in% names(formals(PerturbResult)))
  capped <- edge_counts(threshold_number = 1L)
  stopifnot(all(capped == 1L), identical(capped, edge_counts(grouped = TRUE, threshold_number = 1L)),
            all(edge_counts() > capped))
}
