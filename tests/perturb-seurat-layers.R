library(causfate)
library(Seurat)
set.seed(13)
counts <- matrix(rpois(80 * 12, 5), 12, dimnames = list(paste0("g", 1:12), paste0("c", 1:80)))
obj <- NormalizeData(CreateSeuratObject(counts), verbose = FALSE)
obj$celltype <- rep(c("A", "B"), 40)
dag <- bnlearn::model2network("[A][B|A]")
prior <- data.frame(peak_id = paste0("p", 1:12), gene_short_name = rownames(counts), g1 = 1L)
split_obj <- obj
split_obj[["RNA"]] <- split(as(obj[["RNA"]], "Assay5"), rep(c("one", "two"), each = 40))
err <- tryCatch({PerturbResult(dag, split_obj, obj$celltype); ""}, error = conditionMessage)
stopifnot(grepl("multiple layers", err, ignore.case = TRUE))
# A specific normalized layer and its matching state labels remain usable.
submeta <- obj$celltype[1:40]
stopifnot(ncol(PerturbResult(dag, split_obj, submeta, layer = "data.one")$perturb[[1]]) == 12L)
if (identical(Sys.getenv("CAUSFATE_TEST_CELLORACLE"), "true")) {
  # A normalized layer with a subset of cells and the full raw counts layer.
  assay <- as(obj[["RNA"]], "Assay5")
  LayerData(assay, layer = "subset") <- LayerData(assay, layer = "data")[, 1:40]
  DefaultLayer(assay) <- "subset"
  obj[["RNA"]] <- assay
  arg <- list(n_pca_dims = 3L, n_jobs = 1L, bagging_number = 5L)
  model <- do.call(PrepareCellOracle, c(list(obj, prior, tempfile()),arg))
  cell_names <- function(o) unname(unlist(reticulate::py_to_r(o$adata$obs_names$tolist())))
  stopifnot(identical(cell_names(model$oracle), colnames(counts)[1:40]))
  stage <- tempfile()
  res <- do.call(PerturbResult, c(list(dag, obj, layer = "subset", grn_prior = prior, save_dir = stage),arg))
  oracle <- reticulate::import("celloracle",convert = FALSE)$load_hdf5(file.path(stage,"celloracle","CIBER.celloracle.oracle"))
  stopifnot(identical(cell_names(oracle),colnames(counts)[1:40]), nrow(res$ref[[1]]) == 1L)
}

# A log-normalized matrix accidentally stored in the counts slot is still
# detected before training. Estimated fractional read counts can still be used.
bad <- NormalizeData(CreateSeuratObject(counts), verbose = FALSE)
LayerData(bad, assay = "RNA", layer = "counts") <- LayerData(bad, assay = "RNA", layer = "data")
bad$celltype <- rep(c("A", "B"), 40)
err <- tryCatch({PrepareCellOracle(bad, prior, tempfile(), n_jobs = 1L); ""}, warning = conditionMessage)
stopifnot(grepl("fractional values", err, ignore.case = TRUE))
