# A real CellOracle integration test, run in the optional Python environment.
if (identical(Sys.getenv("CAUSFATE_TEST_CELLORACLE"), "true")) {
  library(causfate)
  library(Seurat)
  set.seed(813)
  genes <- paste0("gene", 1:64)
  cells <- paste0("cell", 1:60)
  counts <- matrix(rnbinom(length(genes) * length(cells), mu = 8, size = 4),
                   nrow = length(genes), dimnames = list(genes, cells))
  object <- NormalizeData(CreateSeuratObject(counts), verbose = FALSE)
  object$celltype <- rep(c("A", "B"), each = 30)
  dag <- bnlearn::model2network("[A][B|A]")
  prior <- data.frame(peak_id = paste0("peak", 1:63), gene_short_name = genes[1:63],
                      gene1 = 1L, gene2 = 1L)
  fit <- function(x, directory = tempfile()) {
    set.seed(143)
    reticulate::py_run_string("import random, numpy as np\nrandom.seed(143)\nnp.random.seed(143)")
    PerturbResult(dag = dag, data = x, grn_prior = prior, save_dir = directory,
                  n_jobs = 1L, bagging_number = 5L)
  }
  directory <- tempfile()
  inferred <- fit(object, directory)
  stopifnot(length(Reductions(object)) == 0L,
            identical(colnames(inferred$perturb[[1L]]), genes),
            inferred$gene_method[["gene64"]] == "single_feature")
  # Reloading our own checkpoint must still propagate on RNA data, including
  # the single-feature KO of genes outside the filtered Links.
  reloaded_data <- PerturbResult(
    dag = dag, data = object,
    oracle = file.path(directory, "celloracle", "CIBER.celloracle.oracle"),
    links = file.path(directory, "celloracle", "CIBER.celloracle.links")
  )
  stopifnot(isTRUE(all.equal(reloaded_data, inferred, tolerance = 1e-12)))

  coordinates <- matrix(seq_along(cells), ncol = 1, dimnames = list(cells, NULL))
  coordinates <- cbind(UMAP_1 = coordinates[, 1], UMAP_2 = -coordinates[, 1])
  object[["umap"]] <- CreateDimReducObject(embeddings = coordinates, assay = "RNA", key = "UMAP_")
  stored <- fit(object)
  stopifnot(isTRUE(all.equal(inferred, stored, tolerance = 1e-10)))

  # The two entry points must train on the same ordered genes even when the
  # expression layer, variable features and promoter target list differ.
  assay <- as(object[["RNA"]], "Assay5")
  scaled <- as.matrix(LayerData(assay, layer = "data")[genes[c(1:40, 64)], , drop = FALSE])
  LayerData(assay, layer = "scale.data") <- scaled
  DefaultLayer(assay) <- "scale.data"
  object[["RNA"]] <- assay
  VariableFeatures(object) <- genes[1:8]
  prior <- prior[rev(seq_len(nrow(prior))), ]
  prepared <- PrepareCellOracle(object, prior, tempfile(), n_jobs = 1L, bagging_number = 5L)
  model_genes <- function(oracle) {
    unlist(reticulate::py_to_r(oracle$adata$var_names$tolist()), use.names = FALSE)
  }
  stopifnot(identical(model_genes(prepared$oracle), genes[1:40]))

  parquet <- tempfile(fileext = ".parquet")
  reticulate::r_to_py(prior)$to_parquet(parquet, index = FALSE)
  directory <- tempfile()
  PerturbResult(dag = dag, data = object, grn_prior = parquet, save_dir = directory,
                n_jobs = 1L, bagging_number = 5L)
  co <- reticulate::import("celloracle", convert = FALSE)
  reloaded <- co$load_hdf5(file.path(directory, "celloracle", "CIBER.celloracle.oracle"))
  stopifnot(identical(model_genes(reloaded), model_genes(prepared$oracle)))
}
