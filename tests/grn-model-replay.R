# Real CellOracle integration on a small expression matrix.
if (identical(Sys.getenv("CAUSFATE_TEST_CELLORACLE"), "true")) {
  library(causfate)
  library(Seurat)
  set.seed(37)
  driver <- sample(2:40, 100, replace = TRUE)
  counts <- rbind(driver, t(replicate(11, driver + sample(0:3, 100, replace = TRUE))),
                  matrix(rpois(12 * 100, 20), nrow = 12))
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  obj <- NormalizeData(CreateSeuratObject(counts), verbose = FALSE)
  obj$celltype <- rep(c("A", "B"), each = 50)
  ab <- bnlearn::model2network("[A][B|A]")
  ba <- bnlearn::model2network("[B][A|B]")
  prior <- data.frame(peak_id = paste0("p", 1:24), gene_short_name = rownames(counts), g1 = 1L)
  reticulate::py_run_string("import random, numpy as np\nrandom.seed(13)\nnp.random.seed(13)")
  stage <- tempfile()
  model <- PrepareCellOracle(obj, prior, stage, n_pca_dims = 3L, n_jobs = 1L)
  # Exercise replay with the embedding name of an external Oracle checkpoint.
  model$oracle$embedding_name <- "external_embedding"
  run <- function(dag, object = obj, ...) PerturbResult(
    dag, object, oracle = model$oracle, links = model$links, genes = "g1",
    save_dir = stage, ...)
  first <- run(ab)
  reversed <- run(ba)
  stopifnot(identical(rownames(first$perturb[[1]]), "A~B"),
            identical(rownames(reversed$perturb[[1]]), "B~A"),
            identical(reversed, run(ba, overwrite = TRUE)))
  changed <- run(ab, n_propagation = 1L, alpha = 3)
  stopifnot(identical(changed, run(ab, n_propagation = 1L, alpha = 3, overwrite = TRUE)))
  mislabelled <- obj
  mislabelled$celltype <- unname(rev(obj$celltype))
  err <- tryCatch({run(ab, mislabelled); ""}, error = conditionMessage)
  stopifnot(grepl("cells and state assignments", err))
}
