perturb_layer <- function(object, assay, layer) {
  if (length(layer) != 1L) stop("Multiple layers selected. Join the layers or select one named layer.")
  layers <- SeuratObject::Layers(object[[assay]], search = layer)
  if (!length(layers)) stop("Layer '", layer, "' was not found in assay '", assay, "'.")
  if (length(layers) > 1L) stop("Multiple layers match '", layer, "'. Join them or select one named layer.")
  SeuratObject::LayerData(object, assay = assay, layer = layers[[1L]])
}

require_grn_bridge <- function() {
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("Install the R package 'reticulate' and select a Python environment with CellOracle.")
  }
}

grn_prior_features <- function(expression_genes, prior) {
  if (is.character(prior)) {
    require_grn_bridge()
    pandas <- reticulate::import("pandas", convert = FALSE)
    target_column <- pandas$read_parquet(prior, columns = list("gene_short_name"))
    targets <- unlist(reticulate::py_to_r(
      target_column$get("gene_short_name")$dropna()$unique()$tolist()
    ), use.names = FALSE)
  } else {
    if (!"gene_short_name" %in% names(prior)) stop("The prior must contain 'gene_short_name'.")
    targets <- as.character(prior[["gene_short_name"]])
  }
  shared <- intersect(expression_genes, targets)
  if (!length(shared)) stop("The expression layer and the regulatory prior have no target genes in common.")
  shared
}

grn_model_supplied <- function(prior, oracle, links) {
  if (xor(is.null(oracle), is.null(links))) {
    stop("Supply both Oracle and Links to reload a model.")
  }
  if (!is.null(oracle) && !is.null(prior)) {
    stop("Supply either a regulatory prior or a saved Oracle and Links pair.")
  }
  !is.null(oracle) || !is.null(prior)
}

#' Set CellOracle training parameters for a GRN perturbation
#'
#' Group the promoter prior and CellOracle settings used to train a GRN.
#'
#' @param prior A CellOracle promoter prior data frame or parquet path.
#' @inheritParams PrepareCellOracle
#' @return A specification for the `grn` argument of `PerturbResult()`.
#' @export
ref_grn <- function(prior, n_pca_dims = 50, alpha = 10,
                    bagging_number = 20, threshold_number = NULL, n_jobs = -1) {
  if (missing(prior) || is.null(prior)) stop("Supply a regulatory prior.")
  structure(list(prior = prior, n_pca_dims = n_pca_dims, alpha = alpha,
                 bagging_number = bagging_number, threshold_number = threshold_number,
                 n_jobs = n_jobs), class = "causfate_grn_spec")
}

#' Prepare CellOracle objects
#'
#' The neighbourhood size for CellOracle training is 2.5 percent of training cells,
#' rounded down and bounded between two (where possible) and the cell count minus one.
#'
#' @details
#' Install the R package `reticulate` and set `RETICULATE_PYTHON` before starting
#' R. The [installation guide](https://github.com/Lan-lab/CausFate#optional-grn-based-perturbation)
#' uses the same Python 3.10.12 environment for CellOracle 0.18.0 and Jupyter.
#'
#' @param object A Seurat object.
#' @param base_GRN A base GRN data frame or file path.
#' @param save_dir Directory in which to save the Oracle and Links files.
#' @param group.by Cell-type column in the Seurat metadata.
#' @param assay Assay used by CellOracle.
#' @param counts_layer Raw-count layer.
#' @param embedding Stored Seurat reduction to use. By default use UMAP when
#'   available, otherwise calculate two expression PCs for the Oracle object.
#' @param features Optional training genes. By default, intersect the default
#'   expression layer with the prior's `gene_short_name` targets, in expression
#'   row order. Training uses the corresponding rows of `counts_layer`.
#' @param n_pca_dims Number of principal components used by CellOracle to select neighbouring cells.
#' @param alpha Ridge coefficient used for GRN inference.
#' @param bagging_number Number of bagging estimators.
#' @param n_jobs Number of CPU cores used by CellOracle.
#' @param verbal Logical; whether to print progress messages.
#' @param threshold_number Maximum number of edges per state when filtering
#'   newly learned Links. `NULL` uses the CellOracle default.
#'
#' @return A list containing the Oracle and Links objects and their file paths.
#' @export
PrepareCellOracle <- function(
    object,
    base_GRN,
    save_dir,
    group.by = "celltype",
    assay = "RNA",
    counts_layer = "counts",
    embedding = NULL,
    features = NULL,
    n_pca_dims = 50,
    alpha = 10,
    bagging_number = 20,
    n_jobs = -1,
    verbal = TRUE,
    threshold_number = NULL
) {
  if (!is.null(threshold_number) &&
      (!is.numeric(threshold_number) || length(threshold_number) != 1L ||
       !is.finite(threshold_number) || threshold_number < 1 ||
       threshold_number > .Machine$integer.max || threshold_number != floor(threshold_number))) {
    stop("'threshold_number' must be a positive integer or NULL.")
  }
  if (!inherits(object, "Seurat")) {
    stop("'object' must be a Seurat object.")
  }
  
  if (is.null(base_GRN)) {
    stop("'base_GRN' is required when Oracle and Links are not provided.")
  }
  
  if (!group.by %in% colnames(object@meta.data)) {
    stop("Metadata column '", group.by, "' was not found.")
  }
  
  if (is.null(embedding) && "umap" %in% names(object@reductions)) embedding <- "umap"
  if (!is.null(embedding) && !embedding %in% names(object@reductions)) {
    stop("Reduction '", embedding, "' was not found.")
  }
  
  dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
  
  counts <- perturb_layer(object, assay, counts_layer)
  cells <- colnames(counts)
  
  if (is.null(features)) {
    expression <- perturb_layer(object, assay, SeuratObject::DefaultLayer(object[[assay]]))
    features <- grn_prior_features(rownames(expression), base_GRN)
    cells <- colnames(expression)
    if (!all(cells %in% colnames(counts))) stop("The count layer is missing expression cells.")
  }
  
  features <- intersect(features, rownames(counts))
  counts <- counts[features, cells, drop = FALSE]
  if (min(dim(counts)) < 2L) stop("CellOracle requires at least two cells and two genes.")
  values <- if (inherits(counts, "sparseMatrix") && "x" %in% methods::slotNames(counts)) counts@x else counts
  if (any(!is.finite(values)) || any(values < 0)) {
    stop("CellOracle training requires finite, non-negative raw counts in '", counts_layer, "'.")
  }
  if (any(values != floor(values))) {
    warning("The training layer '", counts_layer, "' contains fractional values. ",
            "Verify that the input represents raw or estimated counts before using it for training.")
  }
  counts <- as.matrix(counts)
  
  meta <- as.character(object@meta.data[colnames(counts), group.by])
  if (anyNA(meta) || any(!nzchar(meta))) stop("Every training cell must have a state label.")
  embedding_mat <- NULL
  if (!is.null(embedding)) {
    embedding_mat <- SeuratObject::Embeddings(object[[embedding]])[colnames(counts), , drop = FALSE]
  } else if (verbal) {
    message("Computing two PCs from log1p counts for the CellOracle embedding.")
  }
  
  require_grn_bridge()
  celloracle <- reticulate::import(
    "celloracle",
    convert = FALSE
  )
  
  reticulate::py_run_string("
import anndata as ad
import pandas as pd
import numpy as np

def _ciber_make_anndata(x, cells, genes, groups, embedding, groupby):
    if embedding is None:
        from sklearn.decomposition import PCA
        embedding = PCA(n_components=2, svd_solver='randomized',
                        random_state=0).fit_transform(np.log1p(x))
    adata = ad.AnnData(X=x)
    adata.obs_names = cells
    adata.var_names = genes
    adata.obs[groupby] = pd.Categorical(groups)
    adata.obsm['X_ciber'] = np.asarray(embedding)
    return adata
")
  
  py <- reticulate::import_main(convert = FALSE)
  
  adata <- py$`_ciber_make_anndata`(
    reticulate::r_to_py(t(counts)),
    reticulate::r_to_py(as.list(colnames(counts))),
    reticulate::r_to_py(as.list(rownames(counts))),
    reticulate::r_to_py(as.list(meta)),
    reticulate::r_to_py(embedding_mat),
    group.by
  )
  
  oracle <- celloracle$Oracle()
  
  oracle$import_anndata_as_raw_count(
    adata = adata,
    cluster_column_name = group.by,
    embedding_name = "X_ciber"
  )
  
  if (is.character(base_GRN)) {
    oracle$import_TF_data(
      TF_info_matrix_path = normalizePath(
        base_GRN,
        winslash = "/",
        mustWork = TRUE
      )
    )
  } else {
    oracle$import_TF_data(
      TF_info_matrix = reticulate::r_to_py(base_GRN)
    )
  }
  
  oracle$perform_PCA()
  
  n_pca_dims <- min(
    as.integer(n_pca_dims),
    nrow(counts),
    ncol(counts) - 1L
  )
  
  n_cells <- ncol(counts)
  k <- as.integer(min(n_cells - 1L, max(2L, floor(0.025 * n_cells))))
  
  oracle$knn_imputation(
    n_pca_dims = n_pca_dims,
    k = k,
    balanced = TRUE,
    b_sight = min(k * 8L, ncol(counts) - 1L),
    b_maxl = min(k * 4L, ncol(counts) - 1L),
    n_jobs = as.integer(n_jobs)
  )
  
  links <- oracle$get_links(
    cluster_name_for_GRN_unit = group.by,
    alpha = alpha,
    bagging_number = as.integer(bagging_number),
    verbose_level = if (verbal) 1L else 0L,
    n_jobs = as.integer(n_jobs)
  )
  if (is.null(threshold_number)) {
    links$filter_links()
  } else {
    links$filter_links(threshold_number = as.integer(threshold_number))
  }
  
  oracle_path <- file.path(
    save_dir,
    "CIBER.celloracle.oracle"
  )
  
  links_path <- file.path(
    save_dir,
    "CIBER.celloracle.links"
  )
  
  oracle$to_hdf5(oracle_path)
  links$to_hdf5(links_path)
  
  list(
    oracle = oracle,
    links = links,
    oracle_path = oracle_path,
    links_path = links_path
  )
}


#' CellOracle-based GRN perturbation
#'
#' @details
#' See [PrepareCellOracle()] for the Python environment and `reticulate` setup.
#'
#' @param object A Seurat object.
#' @param net_struc A cell-type DAG.
#' @param oracle A CellOracle Oracle object or file path.
#' @param links A CellOracle Links object or file path with saved per-state edges.
#' @param save_dir Directory for CellOracle and intermediate SCM results.
#' @param base_GRN Base GRN used when `oracle` or `links` is `NULL`.
#' @param group.by Cell-type column in the Seurat metadata.
#' @param assay Assay used for SCM calculation.
#' @param layer Reference SCM expression layer, defaulting to the assay default.
#'   When learning a GRN from a prior, KO starts from this same layer.
#' @param counts_layer Raw-count layer used to build the CellOracle object.
#' @param embedding Stored Seurat reduction, or `NULL` to use UMAP when
#'   available and two expression PCs otherwise.
#' @param features Genes used when learning a GRN. By default, take the
#'   intersection of the expression layer and the target rows of the prior.
#' @param genes Genes to perturb; `NULL` uses all available regulatory genes.
#' @param perturb_value Target expression value passed to CellOracle.
#' @param n_propagation Number of CellOracle propagation steps.
#' @param n_pca_dims Number of principal components used by CellOracle to select neighbouring cells.
#' @param alpha Ridge coefficient.
#' @param bagging_number Number of bagging estimators.
#' @param n_jobs Number of CPU cores used by CellOracle.
#' @param overwrite Logical; whether to overwrite cached SCM results.
#' @param verbal Logical; whether to print progress messages.
#' @param threshold_number Maximum number of edges per state when learning
#'   Links from a prior. `NULL` uses the CellOracle default.
#'
#' @return A list compatible with the output of `PerturbResult()`.
#' @export
GRNPerturbResult <- function(
    object,
    net_struc,
    oracle = NULL,
    links = NULL,
    save_dir,
    base_GRN = NULL,
    group.by = "celltype",
    assay = "RNA",
    layer = NULL,
    counts_layer = "counts",
    embedding = NULL,
    features = NULL,
    genes = NULL,
    perturb_value = 0,
    n_propagation = 3,
    n_pca_dims = 50,
    alpha = 10,
    bagging_number = 20,
    n_jobs = -1,
    overwrite = FALSE,
    verbal = TRUE,
    threshold_number = NULL
) {
  if (!grn_model_supplied(base_GRN, oracle, links)) {
    stop("Supply a regulatory prior or a matching Oracle and Links pair.")
  }
  if (!inherits(object, "Seurat")) {
    stop("'object' must be a Seurat object.")
  }
  
  if (!group.by %in% colnames(object@meta.data)) {
    stop("Metadata column '", group.by, "' was not found.")
  }
  
  dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
  
  require_grn_bridge()
  celloracle <- reticulate::import(
    "celloracle",
    convert = FALSE
  )
  
  if (is.null(layer)) layer <- SeuratObject::DefaultLayer(object[[assay]])
  data <- perturb_layer(object, assay, layer)
  learn_grn <- is.null(oracle)
  if (!learn_grn && !is.null(threshold_number)) {
    stop("'threshold_number' applies only when learning Links from a prior.")
  }
  if (learn_grn && is.null(features)) {
    features <- grn_prior_features(rownames(data), base_GRN)
  }
  if (learn_grn) {
    training_object <- object
    if (!identical(colnames(data), colnames(object))) training_object <- object[, colnames(data)]
    training_counts <- perturb_layer(training_object, assay, counts_layer)
    if (!setequal(colnames(training_counts), colnames(data))) stop("The count layer is missing expression cells.")
    prepared <- PrepareCellOracle(
      object = training_object,
      base_GRN = base_GRN,
      save_dir = file.path(save_dir, "celloracle"),
      group.by = group.by,
      assay = assay,
      counts_layer = counts_layer,
      embedding = embedding,
      features = features,
      n_pca_dims = n_pca_dims,
      alpha = alpha,
      bagging_number = bagging_number,
      threshold_number = threshold_number,
      n_jobs = n_jobs,
      verbal = verbal
    )
    
    oracle <- prepared$oracle
    links <- prepared$links
  } else {
    if (is.character(oracle)) {
      oracle <- celloracle$load_hdf5(
        normalizePath(oracle, winslash = "/", mustWork = TRUE)
      )
    }
    
    if (is.character(links)) {
      links <- celloracle$load_hdf5(
        normalizePath(links, winslash = "/", mustWork = TRUE)
      )
    }
    if (!reticulate::py_has_attr(links, "filtered_links")) {
      stop("The supplied Links object has no saved per-state edge selection. ",
           "Run CellOracle's filter_links() upstream and supply the resulting object.")
    }
  }
  
  data <- as.matrix(data)
  
  meta <- droplevels(
    factor(object@meta.data[colnames(data), group.by])
  )
  ctypes <- bnlearn::nodes(net_struc)
  
  mem.ref <- gem2mem(data, meta, "mean")
  
  if (!all(ctypes %in% colnames(mem.ref))) {
    stop("Some DAG nodes are absent from '", group.by, "'.")
  }
  
  mem.ref <- mem.ref[, ctypes, drop = FALSE]
  scm.ref <- get_scm(mem.ref, net_struc, "ref")
  
  oracle$get_cluster_specific_TFdict_from_Links(
    links_object = links
  )
  
  oracle_genes <- reticulate::py_to_r(
    oracle$adata$var_names$tolist()
  )
  
  regulatory_genes <- reticulate::py_to_r(
    oracle$all_regulatory_genes_in_TFdict
  )
  
  available_genes <- Reduce(
    intersect,
    list(regulatory_genes, oracle_genes, rownames(mem.ref))
  )
  
  if (is.null(genes)) {
    genes <- available_genes
  } else {
    missing_genes <- setdiff(genes, available_genes)
    
    if (length(missing_genes) > 0) {
      warning(
        "Skipped unavailable genes: ",
        paste(missing_genes, collapse = ", ")
      )
    }
    
    genes <- intersect(genes, available_genes)
  }
  
  if (length(genes) == 0) {
    stop("No valid genes are available for perturbation.")
  }

  # PrepareCellOracle stores the embedding under X_ciber, also for existing
  # checkpoints. Reuse the same named Seurat expression layer when reloading
  # those models. External Oracle files keep their native simulation path.
  use_expression_layer <- learn_grn || identical(layer, "scale.data") ||
    (reticulate::py_has_attr(oracle, "embedding_name") &&
       identical(as.character(oracle$embedding_name), "X_ciber"))
  cells <- reticulate::py_to_r(oracle$adata$obs_names$tolist())
  oracle_states <- reticulate::py_to_r(
    oracle$adata$obs$get(oracle$cluster_column_name)$astype("str")$tolist()
  )
  if (anyDuplicated(cells) || anyDuplicated(colnames(data)) ||
      !setequal(cells, colnames(data)) ||
      !identical(as.character(meta[match(cells, colnames(data))]), as.character(oracle_states))) {
    stop("Oracle cells and state assignments must match the selected Seurat layer by name.")
  }
  if (use_expression_layer && isTRUE(perturb_value == 0)) {
    if (length(n_propagation) != 1L || !is.numeric(n_propagation) ||
        !is.finite(n_propagation) || n_propagation != floor(n_propagation) ||
        n_propagation < 1 || n_propagation > 5) {
      stop("'n_propagation' must be an integer from 1 to 5.")
    }
    if (anyDuplicated(oracle_genes) || anyDuplicated(rownames(data)) ||
        !all(oracle_genes %in% rownames(data))) {
      stop("The selected Seurat layer must contain every Oracle gene with a unique name.")
    }
    oracle$fit_GRN_for_simulation(
      GRN_unit = "cluster", alpha = alpha, use_cluster_specific_TFdict = TRUE
    )
    sparse <- reticulate::import("scipy.sparse", convert = FALSE)
    means <- lapply(ctypes, function(state) {
      fitted <- oracle$coef_matrix_per_cluster[[state]]
      # Transfer only nonzero coefficients from CellOracle to R.
      weights <- reticulate::py_to_r(sparse$csc_matrix(fitted$to_numpy()))
      dimnames(weights) <- list(reticulate::py_to_r(fitted$index$tolist()),
                                reticulate::py_to_r(fitted$columns$tolist()))
      expr <- t(data[oracle_genes, cells[oracle_states == state], drop = FALSE])
      state_means(weights, expr, genes, n_propagation)
    })
    perturbed <- lapply(seq_along(genes), function(i) {
      mem <- mem.ref
      for (j in seq_along(ctypes)) mem[oracle_genes, j] <- means[[j]][, i]
      get_scm(mem, net_struc, genes[i])
    })
    scm.inter <- do.call(cbind, perturbed)
    colnames(scm.inter) <- genes
    return(list(n_sample = 1L, n_permutation = 1L, ref = list(ref = scm.ref),
                perturb = list(perturb = scm.inter)))
  }
  
  # Native fits and their cached coefficients depend on the Oracle training
  # matrix, selected Links, and SCM input.
  joblib <- reticulate::import("joblib", convert = FALSE)
  cache_key <- rlang::hash(list(
    imputed = reticulate::py_to_r(joblib$hash(oracle$adata$layers$get("imputed_count"))),
    celloracle_version = reticulate::py_to_r(reticulate::import("importlib.metadata", convert = FALSE)$version("celloracle")),
    genes = oracle_genes, cells = cells, states = oracle_states,
    links = reticulate::py_to_r(oracle$cluster_specific_TFdict),
    alpha = alpha, steps = n_propagation, value = perturb_value,
    reference = mem.ref, nodes = ctypes, arcs = bnlearn::arcs(net_struc)
  ))
  scm_dir <- file.path(save_dir, "scm", cache_key)
  dir.create(scm_dir, recursive = TRUE, showWarnings = FALSE)
  cache_files <- file.path(
    scm_dir,
    paste0(vapply(genes, rlang::hash, character(1), USE.NAMES = FALSE), ".rds")
  )
  
  scm.list <- vector("list", length(genes))
  cached <- file.exists(cache_files) & !overwrite
  scm.list[cached] <- lapply(cache_files[cached], readRDS)
  
  if (verbal && any(cached)) {
    message(sum(cached), " cached perturbations loaded.")
  }
  
  if (any(!cached)) {
    oracle$fit_GRN_for_simulation(
      GRN_unit = "cluster",
      alpha = alpha,
      use_cluster_specific_TFdict = TRUE
    )
    
    reticulate::py_run_string("
import numpy as np

def _ciber_group_mean(oracle, groupby, levels):
    matrix = oracle.adata.layers['simulated_count']
    labels = oracle.adata.obs[groupby].astype(str).to_numpy()
    result = []

    for level in levels:
        mean = matrix[labels == str(level)].mean(axis=0)
        mean = mean.A1 if hasattr(mean, 'A1') else np.asarray(mean).ravel()
        result.append(mean)

    return np.stack(result, axis=1)
")
    
    py <- reticulate::import_main(convert = FALSE)
    
    oracle_group.by <- reticulate::py_to_r(
      oracle$cluster_column_name
    )
    
    common_genes <- intersect(
      rownames(mem.ref),
      oracle_genes
    )
    
    for (i in which(!cached)) {
      gene <- genes[i]
      
      if (verbal) {
        message("[", i, "/", length(genes), "] Perturbing ", gene)
      }
      
      condition <- reticulate::dict()
      condition[[gene]] <- as.numeric(perturb_value)
      
      oracle$simulate_shift(
        perturb_condition = condition,
        GRN_unit = "cluster",
        n_propagation = as.integer(n_propagation)
      )
      
      simulated.mem <- reticulate::py_to_r(
        py$`_ciber_group_mean`(
          oracle,
          oracle_group.by,
          reticulate::r_to_py(as.list(ctypes))
        )
      )
      
      rownames(simulated.mem) <- oracle_genes
      colnames(simulated.mem) <- ctypes
      
      perturb.mem <- mem.ref
      perturb.mem[common_genes, ] <- simulated.mem[
        common_genes,
        ,
        drop = FALSE
      ]
      
      scm.list[[i]] <- get_scm(
        perturb.mem,
        net_struc,
        gene
      )
      
      pending <- tempfile(tmpdir = scm_dir)
      saveRDS(scm.list[[i]], pending)
      if (!file.rename(pending, cache_files[i])) stop("Could not save the coefficient cache.")
    }
  }
  
  scm.inter <- do.call(cbind, scm.list)
  colnames(scm.inter) <- genes
  
  list(
    n_sample = 1L,
    n_permutation = 1L,
    ref = list(ref = scm.ref),
    perturb = list(perturb = scm.inter)
  )
}

# ============================================================
# Internal helpers
# ============================================================

#' Calculate the one-dimensional energy distance
#'
#' @param x A numeric vector.
#' @param y A numeric vector.
#'
#' @return A non-negative numeric scalar.
#' @keywords internal
.effect_energy1d <- function(x, y) {
  
  x <- sort(as.numeric(x))
  y <- sort(as.numeric(y))
  
  nx <- length(x)
  ny <- length(y)
  
  if (nx == 0 || ny == 0) {
    return(NA_real_)
  }
  
  within_x <- 2 * sum(
    (2 * seq_len(nx) - nx - 1) * x
  ) / nx^2
  
  within_y <- 2 * sum(
    (2 * seq_len(ny) - ny - 1) * y
  ) / ny^2
  
  cy <- c(0, cumsum(y))
  k <- findInterval(x, y)
  
  cross <- sum(
    k * x - cy[k + 1] +
      cy[ny + 1] - cy[k + 1] -
      (ny - k) * x
  ) / (nx * ny)
  
  sqrt(max(
    2 * cross - within_x - within_y,
    0
  ))
}


#' Calculate a linear-time MMD estimate
#'
#' @param x A numeric vector containing the reference values.
#' @param y A numeric vector containing the perturbed values.
#'
#' @return A non-negative numeric scalar.
#' @keywords internal
.effect_mmd_linear <- function(x, y) {
  
  x <- as.numeric(x)
  y <- as.numeric(y)
  
  if (length(x) == 0 || length(y) < 2) {
    return(0)
  }
  
  sigma <- stats::sd(c(x, y))
  
  if (!is.finite(sigma) || sigma <= 0) {
    return(0)
  }
  
  # Repeat the reference empirical distribution to match y
  x <- rep(x, length.out = length(y))
  
  n <- floor(length(y) / 2) * 2
  
  if (n < 2) {
    return(0)
  }
  
  x <- x[seq_len(n)]
  y <- y[seq_len(n)]
  
  id1 <- seq(1, n, 2)
  id2 <- id1 + 1
  
  kernel <- function(a, b) {
    exp(-(a - b)^2 / (2 * sigma^2))
  }
  
  mmd2 <- mean(
    kernel(x[id1], x[id2]) +
      kernel(y[id1], y[id2]) -
      kernel(x[id1], y[id2]) -
      kernel(x[id2], y[id1])
  )
  
  sqrt(max(mmd2, 0))
}


#' Calculate squared MMD with a Gaussian kernel
#'
#' @param x A numeric vector containing the reference values.
#' @param y A numeric vector containing the perturbed values.
#' @param sigma Gaussian-kernel bandwidth.
#' @param kxx Optional precomputed within-reference kernel mean.
#'
#' @return A non-negative numeric scalar.
#' @keywords internal
.effect_mmd2_rbf <- function(x, y, sigma, kxx = NULL) {
  
  x <- as.numeric(x)
  y <- as.numeric(y)
  
  if (!is.finite(sigma) || sigma <= 0) {
    return(0)
  }
  
  if (is.null(kxx)) {
    kxx <- mean(
      exp(
        -outer(x, x, "-")^2 /
          (2 * sigma^2)
      )
    )
  }
  
  kyy <- mean(
    exp(
      -outer(y, y, "-")^2 /
        (2 * sigma^2)
    )
  )
  
  kxy <- mean(
    exp(
      -outer(x, y, "-")^2 /
        (2 * sigma^2)
    )
  )
  
  max(kxx + kyy - 2 * kxy, 0)
}


#' Estimate edge-specific MMD bandwidths
#'
#' @param diffBN_ref A matrix of reference coefficients, with edges in rows.
#' @param diffBN_raw A three-dimensional array of perturbation coefficients.
#' @param n_sample Maximum number of perturbation values sampled per edge.
#' @param seed Random seed used for sampling.
#'
#' @return A numeric vector containing one bandwidth per edge.
#' @keywords internal
.effect_get_mmd_bandwidth <- function(
    diffBN_ref,
    diffBN_raw,
    n_sample = 2000,
    seed = 1) {
  
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  })
  set.seed(seed)
  
  n_edge <- dim(diffBN_raw)[1]
  n_gene <- dim(diffBN_raw)[2]
  n_rep <- dim(diffBN_raw)[3]
  
  sigma <- vapply(
    seq_len(n_edge),
    FUN.VALUE = numeric(1),
    FUN = function(j) {
      
      n <- min(n_sample, n_gene * n_rep)
      
      gene_id <- sample.int(
        n_gene,
        n,
        replace = TRUE
      )
      
      rep_id <- sample.int(
        n_rep,
        n,
        replace = TRUE
      )
      
      raw_sample <- diffBN_raw[
        cbind(
          rep(j, n),
          gene_id,
          rep_id
        )
      ]
      
      z <- c(
        as.numeric(diffBN_ref[j, ]),
        raw_sample
      )
      z <- z[is.finite(z)]
      
      s <- stats::median(stats::dist(z))
      
      if (!is.finite(s) || s <= 0) {
        s <- stats::sd(z)
      }
      
      if (!is.finite(s) || s <= 0) {
        population <- c(diffBN_ref[j, ], diffBN_raw[j, , ])
        s <- stats::sd(population[is.finite(population)])
        if (!is.finite(s)) s <- 0
      }
      
      s
    }
  )
  
  sigma
}


normalize_effect_metric <- function(value) {
  metrics <- c(diff_mean = "diff_mean", w1 = "W1", w2 = "W2",
               energy = "energy", mmd = "mmd")
  if (!is.character(value) || length(value) != 1L || is.na(value) ||
      !tolower(value) %in% names(metrics)) {
    stop("Invalid effect metric. Use diff_mean, W1, W2, energy, or mmd.")
  }
  unname(metrics[[tolower(value)]])
}

#' Calculate effect matrix
#'
#' Calculate an effect matrix from perturbation results using coefficient
#' differences or distribution-based distance metrics.
#'
#' @param diffBN A list containing perturbation results. The object must contain
#'   \code{ref} and either \code{perturb} or \code{raw}. Each reference
#'   sample provides a coefficient per edge, and each perturbation run provides
#'   an edge-by-feature coefficient matrix.
#'
#' @param dist_metric Effect metric (case-insensitive): \code{"diff_mean"}
#'   (default), \code{"W1"}, \code{"W2"}, \code{"energy"}, or \code{"mmd"}.
#'   If omitted, use the metric stored in the perturbation result, falling back
#'   to \code{"diff_mean"} for results without a recorded metric.
#'
#' @param mmd_n_sample Integer specifying the maximum number of perturbed
#'   coefficient values sampled per edge when estimating the Gaussian kernel
#'   bandwidth for \code{dist_metric = "mmd"}. Default is 2000.
#'
#' @param mmd_seed Integer random seed used for bandwidth estimation when
#'   \code{dist_metric = "mmd"}. Default is 1.
#'
#' @details
#' The returned effect matrix has perturbed genes or features in rows and
#' network edges in columns. Named coefficients are matched by edge and feature
#' across runs. Unnamed axes follow input order.
#'
#' For each feature and edge, \code{dist_metric = "diff_mean"} subtracts the
#' mean perturbed coefficient across all perturbation runs from the mean
#' reference coefficient across all reference samples. The result is signed.
#' \code{diffScore(..., abs = TRUE)} takes absolute edge effects before summing
#' over the selected edges. Use that default for magnitude-based rankings.
#'
#' \code{dist_metric = "W1"} and \code{dist_metric = "W2"} calculate the first- and
#' second-order Wasserstein distances, respectively, between the reference and
#' perturbed coefficient distributions for each gene-edge pair using the optional \pkg{transport} package.
#'
#' \code{dist_metric = "energy"} calculates the one-dimensional energy distance
#' between the reference and perturbed coefficient distributions.
#'
#' \code{dist_metric = "mmd"} calculates the biased quadratic Gaussian-kernel MMD
#' squared statistic. A single edge-specific bandwidth is estimated using the
#' median heuristic and is shared across all perturbed genes for that edge.
#'
#' @return A data frame containing the effect matrix, with perturbed genes or
#'   features as rows and network edges as columns.
#'
#' @examples
#' \dontrun{
#' effect_mean <- EffectMatrix(diffBN, dist_metric = "diff_mean")
#' effect_w2 <- EffectMatrix(diffBN, dist_metric = "w2")
#' effect_energy <- EffectMatrix(diffBN, dist_metric = "energy")
#' effect_mmd <- EffectMatrix(diffBN, dist_metric = "MMD")
#' }
#'
#' @export
EffectMatrix <- function(
    diffBN,
    dist_metric = "diff_mean",
    mmd_n_sample = 2000,
    mmd_seed = 1) {
  if (missing(dist_metric) && !is.null(diffBN$dist_metric)) dist_metric <- diffBN$dist_metric
  metric <- normalize_effect_metric(dist_metric)
  if (metric %in% c("W1", "W2") && !requireNamespace("transport", quietly = TRUE)) {
    stop("Install the R package 'transport' to use the W1 or W2 effect metric.")
  }
  
  if (is.null(diffBN$ref) || length(diffBN$ref) == 0) {
    stop("diffBN$ref is missing or empty.")
  }
  
  raw_list <- diffBN$raw
  if (is.null(raw_list) || (metric == "diff_mean" && !is.null(diffBN$perturb))) {
    raw_list <- diffBN$perturb
  }
  if (length(raw_list) == 0L) {
    stop("diffBN must contain either $raw or $perturb.")
  }
  if (metric == "diff_mean") {
    n_ref <- length(diffBN$ref)
    if (!is.null(diffBN$n_sample) && diffBN$n_sample != n_ref) {
      stop("n_sample does not match the number of reference results.")
    }
    if (!is.null(diffBN$n_permutation) && n_ref * diffBN$n_permutation != length(raw_list)) {
      stop("n_sample * n_permutation does not match the number of perturbation results.")
    }
  }

  n_edge <- nrow(diffBN$ref[[1]])
  n_features <- ncol(raw_list[[1]])
  
  if (is.null(n_edge) || is.null(n_features)) {
    stop(
      "diffBN$ref and perturbation results must be ",
      "matrix-like objects."
    )
  }
  
  if (nrow(raw_list[[1L]]) != n_edge) {
    stop("Reference and perturbation matrices must contain the same number of edges.")
  }
  if (
    any(vapply(
      diffBN$ref,
      nrow,
      integer(1)
    ) != n_edge)
  ) {
    stop(
      "All reference matrices must contain the same number of edges."
    )
  }
  
  if (!all(vapply(raw_list, function(x) identical(dim(x), c(n_edge, n_features)), logical(1)))) {
    stop("All perturbation matrices must have identical dimensions.")
  }
  edges <- rownames(diffBN$ref[[1L]])
  if (is.null(edges)) edges <- rownames(raw_list[[1L]])
  features <- colnames(raw_list[[1L]])
  if (anyDuplicated(edges) || anyDuplicated(features)) stop("Edge and feature names must be unique.")

  # Unnamed axes retain their positional interpretation. Named runs may arrive
  # in a different order, especially when saved results are combined.
  axis_order <- function(observed, expected) {
    if (is.null(observed) || is.null(expected) || identical(observed, expected)) return(NULL)
    if (anyDuplicated(observed) || !setequal(observed, expected)) {
      stop("Coefficient matrices have inconsistent edge or feature names.")
    }
    match(expected, observed)
  }
  align_edges <- function(x) {
    m <- as.matrix(x)
    rows <- axis_order(rownames(m), edges)
    if (!is.null(rows)) m <- m[rows, , drop = FALSE]
    m
  }

  # ==========================================================
  # Assemble empirical coefficient distributions
  #
  # ref: edge x reference replicate
  # raw: edge x feature x perturbation replicate
  # ==========================================================
  
  diffBN_ref <- do.call(
    cbind,
    lapply(
      diffBN$ref,
      align_edges
    )
  )
  
  # Preserve the edge and feature axes even for one edge, feature, or run.
  diffBN_raw <- array(NA_real_, dim = c(n_edge, n_features, length(raw_list)))
  for (i in seq_along(raw_list)) {
    run <- align_edges(raw_list[[i]])
    cols <- axis_order(colnames(run), features)
    if (!is.null(cols)) run <- run[, cols, drop = FALSE]
    diffBN_raw[, , i] <- run
  }

  if (metric == "diff_mean") {
    reference_mean <- rowMeans(diffBN_ref)
    perturbed_mean <- rowMeans(diffBN_raw, dims = 2L)
    result <- t(reference_mean - perturbed_mean)
    dimnames(result) <- list(features, edges)
    return(as.data.frame(result))
  }

  # ==========================================================
  # Fixed bandwidth per edge for quadratic MMD
  # ==========================================================
  
  if (metric == "mmd") {
    
    mmd_sigma <- .effect_get_mmd_bandwidth(
      diffBN_ref = diffBN_ref,
      diffBN_raw = diffBN_raw,
      n_sample = mmd_n_sample,
      seed = mmd_seed
    )
    
    mmd_kxx <- vapply(
      seq_len(n_edge),
      FUN.VALUE = numeric(1),
      FUN = function(j) {
        
        sigma <- mmd_sigma[j]
        
        if (!is.finite(sigma) || sigma <= 0) {
          return(0)
        }
        
        x <- as.numeric(
          diffBN_ref[j, ]
        )
        
        mean(
          exp(
            -outer(x, x, "-")^2 /
              (2 * sigma^2)
          )
        )
      }
    )
  }
  
  # ==========================================================
  # Calculate feature x edge effect matrix
  # ==========================================================
  
  result <- matrix(
    NA_real_,
    nrow = n_features,
    ncol = n_edge
  )
  
  for (i in seq_len(n_features)) {
    
    for (j in seq_len(n_edge)) {
      
      x <- as.numeric(
        diffBN_ref[j, ]
      )
      
      y <- as.numeric(
        diffBN_raw[j, i, ]
      )
      if (any(!is.finite(x)) || any(!is.finite(y))) next
      
      result[i, j] <- switch(
        metric,
        
        W1 = transport::wasserstein1d(
          x,
          y,
          p = 1
        ),
        
        W2 = transport::wasserstein1d(
          x,
          y,
          p = 2
        ),
        
        energy = .effect_energy1d(
          x,
          y
        ),
        
        mmd = .effect_mmd2_rbf(
          x,
          y,
          sigma = mmd_sigma[j],
          kxx = mmd_kxx[j]
        )
      )
    }
  }
  
  dimnames(result) <- list(features, edges)
  
  as.data.frame(result)
}

# Batch Gaussian KO refits for finite state means and DAGs with at most two parents.
# Return NULL when the caller should use its existing per-gene fit.
ko_refit_gaussian_small_dag <- function(mem, dag) {
  arcs <- bnlearn::arcs(dag)
  if (!nrow(arcs) || nrow(mem) < 4L || is.null(rownames(mem)) ||
      !all(bnlearn::nodes(dag) %in% colnames(mem))) {
    return(NULL)
  }
  children <- unique(arcs[, "to"])
  parents_by_child <- lapply(children, function(child) bnlearn::parents(dag, child))
  if (any(lengths(parents_by_child) > 2L)) return(NULL)
  x <- as.matrix(mem)
  if (!is.numeric(x) || any(!is.finite(x))) return(NULL)

  n <- nrow(x)
  totals <- colSums(x)
  products <- crossprod(x)
  sums <- sweep(-x, 2L, totals, "+")
  # KO replaces one row by zeros. The intercept still uses all n features.
  centered <- function(a, b) {
    products[a, b] - x[, a] * x[, b] - sums[, a] * sums[, b] / n
  }

  tolerance <- sqrt(.Machine$double.eps)
  edge_keys <- paste(arcs[, "from"], arcs[, "to"], sep = "~")
  coefficients <- matrix(NA_real_, nrow(arcs), n, dimnames = list(edge_keys, rownames(x)))
  for (i in seq_along(children)) {
    child <- children[i]
    parents <- parents_by_child[[i]]
    a <- parents[1L]
    aa <- centered(a, a)
    ay <- centered(a, child)
    if (any(!is.finite(aa) | aa <= tolerance * max(n, products[a, a]))) return(NULL)
    keys <- paste(parents, child, sep = "~")
    if (length(parents) == 1L) {
      coefficients[keys, ] <- ay / aa
    } else {
      b <- parents[2L]
      bb <- centered(b, b)
      ab <- centered(a, b)
      by <- centered(b, child)
      determinant <- aa * bb - ab * ab
      if (any(!is.finite(determinant) | bb <= tolerance * max(n, products[b, b]) |
              determinant <= 4 * tolerance * aa * bb)) {
        return(NULL)
      }
      coefficients[keys[1L], ] <- (ay * bb - by * ab) / determinant
      coefficients[keys[2L], ] <- (by * aa - ay * ab) / determinant
    }
  }
  if (any(!is.finite(coefficients))) return(NULL)
  as.data.frame(coefficients, optional = TRUE)
}

# GRNPerturbResult selects and perturbs regulators using the original procedure.
# Complete its coefficient matrix with single-feature KOs on the same cells.
complete_ko_coefficients <- function(grn, object, dag, assay, layer, group.by, genes) {
  if (is.null(layer)) layer <- SeuratObject::DefaultLayer(object[[assay]])
  expression <- perturb_layer(object, assay, layer)
  available <- rownames(expression)
  if (is.null(genes)) genes <- available
  if (!is.character(genes) || !length(genes) || anyNA(genes) || anyDuplicated(genes) ||
      !all(genes %in% available)) {
    stop("Requested genes must be unique names in the expression layer.")
  }
  regulators <- colnames(grn$perturb[[1L]])
  direct <- setdiff(genes, regulators)
  if (length(direct)) {
    states <- droplevels(factor(object@meta.data[colnames(expression), group.by]))
    means <- gem2mem(expression, states, "mean")[, bnlearn::nodes(dag), drop = FALSE]
    if (is.null(grn)) {
      reference <- get_scm(means, dag, "ref")
      empty <- as.data.frame(matrix(numeric(), nrow(reference), 0L,
                                    dimnames = list(rownames(reference), NULL)))
      grn <- list(n_sample = 1L, n_permutation = 1L, ref = list(ref = reference),
                  perturb = list(perturb = empty))
    }
    batch <- ko_refit_gaussian_small_dag(means, dag)
    if (is.null(batch)) {
      direct_fits <- lapply(direct, function(gene) {
        knockout <- means
        knockout[gene, ] <- 0
        get_scm(knockout, dag, gene)
      })
      direct_coefficients <- do.call(cbind, direct_fits)
    } else {
      direct_coefficients <- batch[rownames(grn$ref[[1L]]), direct, drop = FALSE]
    }
    grn$perturb[[1L]] <- cbind(grn$perturb[[1L]], direct_coefficients)
  }
  grn$perturb[[1L]] <- grn$perturb[[1L]][, genes, drop = FALSE]
  grn$gene_method <- setNames(ifelse(genes %in% regulators, "GRN", "single_feature"), genes)
  grn
}

#' Calculate graph coefficients after gene perturbation
#'
#' `PerturbResult()` calculates graph coefficients from reference and perturbed
#' expression data. By default, each gene is perturbed in turn by multiplying
#' its expression by the ratio selected with `perturb`. Use `perturb = "deletion"` for
#' feature deletion or `perturb = "permutation"` for random permutation
#' across cells.
#'
#' @details
#' Single-feature perturbations run in R. For `perturbation = "GRN"`, see
#' [PrepareCellOracle()] for the CellOracle environment and `reticulate` setup.
#'
#' @param dag Cell-state DAG supplied as a `bnlearn` network structure.
#' @param net_struc Previous name of `dag`.
#' @param data A feature-by-cell matrix or data frame, or a Seurat object.
#'   In bulk mode, supply a feature-by-state matrix or data frame.
#'   GRN perturbation requires a Seurat object.
#' @param meta Cell-state labels for single-feature, single-cell mode. A named
#'   vector is matched to expression columns by cell ID. An unnamed vector
#'   follows expression column order. With a Seurat object, omitted labels
#'   are taken from its `group.by` column.
#' @param resampling_fraction Fraction of cells drawn without replacement per
#'   state and sample (default 0.3, rounded down with at least one per state).
#'   Used for GRN-free single-cell effects. Set the R seed before calling to
#'   reproduce the cell samples.
#' @param n_sample Number of independent cell samples for GRN-free single-cell
#'   effects. The reference and all perturbations within a sample share cells.
#' @param n_permutation Number of random permutations per cell sample when
#'   `perturb = "permutation"`. Ratio perturbation and deletion each
#'   produce one perturbation result per cell sample.
#' @param perturb A non-negative numeric scalar by which expression of
#'   the perturbed feature is multiplied, `"deletion"` to remove each feature
#'   in turn, or `"permutation"` to shuffle each feature across cells in single-cell mode.
#'   A value of `0` performs zeroing, values between `0` and `1` perform
#'   knockdown, and values greater than `1` perform knockup. The names
#'   `"KO"`, `"knockup"`, and `"knockdown"` select ratios 0, 2, and 0.5.
#'   GRN mode overrides this setting and uses KO (zeroing).
#' @param mode Character string specifying the input data mode:
#'   `"single_cell"` or `"bulk"`.
#' @param perturbation Character string specifying the perturbation mode:
#'   `"single_feature"` for GRN-free perturbation or `"GRN"` for
#'   CellOracle propagation for regulators selected from the Oracle TF dictionary
#'   and present on both gene axes, and single-feature zeroing for the other genes. Both groups use the same
#'   full-cell reference and effect metric. An explicit mode takes precedence.
#' @param ncores Number of cores for coefficient fits. Permutations are drawn
#'   on the calling R process so a fixed seed also works across worker counts.
#' @param verbal Logical; whether to print progress messages.
#' @param replace Logical; whether permutation sampling is performed with
#'   replacement. It is not used by ratio perturbation or deletion.
#' @param oracle A CellOracle Oracle object or file path used in GRN mode.
#' @param links A CellOracle Links object or file path with saved per-state edges.
#' @param save_dir Directory for CellOracle and intermediate SCM results.
#' @param group.by Cell-type column in the Seurat metadata.
#' @param assay Assay used for SCM calculation in GRN mode.
#' @param layer Seurat expression layer. GRN mode defaults to the assay default;
#'   single-feature mode uses `"data"`. When learning from a prior, both the
#'   reference and the name-aligned KO start from the selected layer.
#' @param genes Optional genes to perturb in GRN mode, in the requested order.
#'   By default, perturb every gene in the selected expression layer.
#' @param perturb_value Legacy argument. GRN mode always sets the target to zero.
#' @param n_propagation Number of CellOracle propagation steps.
#' @param alpha Ridge coefficient used by CellOracle.
#' @param overwrite Logical; whether to overwrite cached SCM results.
#' @param n_pca_dims Number of principal components used by CellOracle to select neighbouring cells.
#' @param bagging_number Number of bagging estimators.
#' @param n_jobs Number of CPU cores used by CellOracle.
#' @param grn Optional CellOracle training specification from `ref_grn()`.
#' @param grn_prior Optional regulatory prior for learning a CellOracle model.
#'   Supplying a prior or a matching Oracle and Links pair selects GRN KO
#'   when `perturbation` is omitted.
#' @param ref_GRN,base_GRN Previous names of `grn_prior`.
#' @param perturb_ratio Previous name of `perturb`.
#' @param counts_layer Raw-count layer used to build the CellOracle object.
#' @param embedding Stored Seurat reduction, or `NULL` to use UMAP when
#'   available and two expression PCs otherwise.
#' @param features Genes used when learning a GRN. By default, take the
#'   intersection of the expression layer and the target rows of the prior.
#' @param ... Additional arguments passed to `GRNPerturbResult()` in GRN mode.
#' @param threshold_number Maximum number of edges per state when learning
#'   Links from a prior. `NULL` uses the CellOracle default.
#'
#' @param dist_metric Metric used to score every gene and edge: `"diff_mean"`
#'   (default), `"W1"`, `"W2"`, `"energy"`, or `"mmd"`. See [EffectMatrix()].
#' @param metric Alias for `dist_metric`. Supply at most one.
#' @return A list containing the reference and perturbed coefficients, the
#'   gene-by-edge data frame `effects`, the selected `dist_metric`, and a
#'   named vector `gene_method` identifying the perturbation used for each gene.
#' @export
PerturbResult <- function(
    dag,
    data,
    meta = NULL,
    resampling_fraction = 0.3,
    n_sample = 1,
    n_permutation = 1,
    perturb = "KO",
    mode = "single_cell",
    perturbation = "single_feature",
    ncores = 1,
    verbal = FALSE,
    replace = FALSE,
    oracle = NULL,
    links = NULL,
    save_dir = NULL,
    group.by = "celltype",
    assay = "RNA",
    layer = NULL,
    genes = NULL,
    perturb_value = 0,
    n_propagation = 3,
    alpha = 10,
    overwrite = FALSE,
    n_pca_dims = 50,
    bagging_number = 20,
    n_jobs = -1,
    grn_prior = NULL,
    counts_layer = "counts",
    embedding = NULL,
    features = NULL,
    ...,
    perturb_ratio,
    base_GRN,
    net_struc,
    ref_GRN,
    threshold_number = NULL,
    grn = NULL,
    dist_metric = "diff_mean",
    metric
) {
  if (!missing(metric)) {
    if (!missing(dist_metric)) stop("Supply either metric or dist_metric.")
    dist_metric <- metric
  }
  dist_metric <- normalize_effect_metric(dist_metric)
  if (!missing(net_struc)) {
    if (!missing(dag)) stop("Supply only one of dag and net_struc.")
    dag <- net_struc
  }
  if (missing(dag)) stop("Supply the cell-state DAG with 'dag'.")
  mode <- match.arg(mode, c("single_cell", "bulk"))
  if (!missing(ref_GRN) || !missing(base_GRN)) {
    if (!missing(grn_prior) || (!missing(ref_GRN) && !missing(base_GRN))) {
      stop("Supply only one of grn_prior, ref_GRN and base_GRN.")
    }
    grn_prior <- if (!missing(ref_GRN)) ref_GRN else base_GRN
  }
  if (!is.null(grn)) {
    if (!inherits(grn, "causfate_grn_spec")) stop("Supply grn = ref_grn(prior, ...).")
    if (!is.null(grn_prior)) stop("Supply either grn or a separate regulatory prior.")
    training_options <- unclass(grn)[setdiff(names(grn), c("prior", "k"))]
    duplicates <- intersect(names(training_options), names(match.call()))
    if (length(duplicates)) {
      stop("Specify CellOracle parameters inside ref_grn() only: ", paste(duplicates, collapse = ", "))
    }
    grn_prior <- grn$prior
  }
  if (missing(perturbation) && grn_model_supplied(grn_prior, oracle, links)) perturbation <- "GRN"
  perturbation <- match.arg(perturbation, c("single_feature", "GRN"))
  dots <- list(...)
  if ("k" %in% names(dots) || !is.null(grn[["k"]])) {
    stop("Remove 'k': CellOracle neighbour counts are calculated automatically from the training cells.")
  }
  if ("filter_links" %in% names(dots)) {
    if (!identical(dots$filter_links, FALSE)) {
      stop("Prepare the desired edges in the CellOracle Links object before calling PerturbResult().")
    }
    dots$filter_links <- NULL
  }
  if ("index" %in% names(dots)) {
    stop("Remove 'index': cell samples are drawn internally using n_sample and resampling_fraction.")
  }
  if ("deletion" %in% names(dots)) {
    stop("'deletion' is not a separate argument; use perturb = \"deletion\".")
  }
  if (perturbation == "single_feature" && length(dots)) {
    stop("Unused single-feature perturbation arguments: ", paste(names(dots), collapse = ", "))
  }
  if (perturbation == "GRN" && mode != "single_cell") {
    stop("GRN perturbation is only supported with mode = 'single_cell'.")
  }
  if (perturbation == "GRN") {
    message("GRN-based perturbation: using KO (zeroing target expression).")
    perturb <- 0
  } else {
    if (!missing(perturb_ratio)) {
      if (!missing(perturb)) stop("Supply only one of perturb and perturb_ratio.")
      perturb <- perturb_ratio
    }
    if (is.character(perturb) && length(perturb) == 1L && !is.na(perturb)) {
      perturb <- switch(perturb, KO = 0, knockup = 2, knockdown = 0.5, perturb)
    }
  }
  is_deletion <- identical(perturb, "deletion")
  is_permutation <- identical(perturb, "permutation")
  is_numeric_ratio <-
    length(perturb) == 1 &&
    is.numeric(perturb) &&
    is.finite(perturb) &&
    perturb >= 0
  if (
    perturbation == "single_feature" &&
    !is_deletion &&
    !is_permutation &&
    !is_numeric_ratio
  ) {
    stop(
      "'perturb' must be a single non-negative finite number or ",
      "one of 'deletion' and 'permutation'."
    )
  }
  if (is_permutation && mode != "single_cell") {
    stop("Permutation perturbation is only supported in single-cell mode.")
  }
  if (is_permutation && (!is.numeric(n_permutation) || length(n_permutation) != 1L ||
      !is.finite(n_permutation) || n_permutation < 1 || n_permutation != floor(n_permutation))) {
    stop("'n_permutation' must be a positive whole number.")
  }

  if (perturbation == "single_feature" && mode == "single_cell") {
    if (!is.numeric(n_sample) || length(n_sample) != 1L || !is.finite(n_sample) ||
        n_sample < 1 || n_sample != floor(n_sample)) {
      stop("'n_sample' must be a positive whole number.")
    }
    if (!is.numeric(resampling_fraction) || length(resampling_fraction) != 1L ||
        !is.finite(resampling_fraction) || resampling_fraction <= 0 || resampling_fraction > 1) {
      stop("'resampling_fraction' must be a number in (0, 1].")
    }
    if (inherits(data, "Seurat")) {
      if (is.null(layer)) layer <- "data"
      object <- data
      data <- perturb_layer(object, assay, layer)
      if (is.null(meta) && group.by %in% colnames(object[[]])) meta <- object@meta.data[colnames(data), group.by]
    }
    if (!length(meta) || length(meta) != ncol(data) || anyNA(meta)) {
      stop("Supply one non-missing state label in 'meta' per expression column.")
    }
    if (!is.null(names(meta))) {
      cells <- colnames(data)
      if (is.null(cells) || anyDuplicated(cells) || anyDuplicated(names(meta)) ||
          !setequal(names(meta), cells)) stop("Named 'meta' must match expression cell names uniquely.")
      meta <- meta[match(cells, names(meta))]
    }
    if (!all(bnlearn::nodes(dag) %in% meta)) stop("Some DAG nodes are absent from 'meta'.")
    if (is.factor(meta)) meta <- droplevels(meta)
    index <- draw_state_samples(meta, n_sample, resampling_fraction, min_cells = 1L)
  }

  if (perturbation == "single_feature") doParallel::registerDoParallel(ncores)
  if (perturbation == "single_feature" && is_permutation) {
    diffCoeff_final_result <- run_diffCoeff(
      net_struc = dag,
      data = data,
      meta = meta,
      index = index,
      n_sample = n_sample,
      n_permutation = n_permutation,
      diffCoeff_mode = "mean",
      verbal = verbal,
      replace = replace
    )
  } else if (perturbation == "single_feature" && mode == "single_cell") {
    if (verbal) {
      print(paste0(
        "Permutation method: ",
        ifelse(
          is_deletion,
          "deletion.",
          paste0("expression ratio ", perturb, ".")
        )
      ))
    }
    refs <- vector(mode = "list", length = n_sample)
    raws <- vector(mode = "list", length = n_sample)
    for (sample_id in seq_len(n_sample)) {
      data_tmp <- gem2mem(
        data[, index[[sample_id]], drop = FALSE],
        meta[index[[sample_id]]],
        "mean"
      )
      scm.ref <- get_scm(mem = data_tmp, graph = dag, id = "ref")
      Features <- rownames(data_tmp)
      scm.inter <- NULL
      if (is_numeric_ratio && perturb == 0) {
        scm.inter <- ko_refit_gaussian_small_dag(data_tmp, dag)
      }
      if (is.null(scm.inter)) {
        scm.inter <- foreach::foreach(
          gene_id = seq_len(nrow(data_tmp)),
          .combine = cbind,
          .export = "get_scm"
        ) %dopar% {
          perturb_tmp <- data_tmp
          if (is_deletion) {
            perturb_tmp <- perturb_tmp[-gene_id, , drop = FALSE]
          } else {
            perturb_tmp[gene_id, ] <-
              perturb_tmp[gene_id, ] * perturb
          }
          get_scm(
            mem = perturb_tmp,
            graph = dag,
            id = Features[gene_id]
          )
        }
      }
      refs[[sample_id]] <- scm.ref
      raws[[sample_id]] <- scm.inter
      if (verbal) {
        print(paste0("Sample ", sample_id, " calculation done."))
      }
    }
    names(raws) <- paste0("sample_", seq_len(n_sample), "/", n_sample)
    names(refs) <- paste0("sample_", seq_len(n_sample), "/", n_sample)
    diffCoeff_final_result <- list(
      perturb = raws,
      ref = refs,
      n_sample = n_sample,
      n_permutation = 1
    )
  } else if (perturbation == "single_feature" && mode == "bulk") {
    if (is.matrix(data) || inherits(data, "Matrix")) data <- as.data.frame(as.matrix(data))
    scm.ref <- get_scm(mem = data, graph = dag, id = "ref")
    Features <- rownames(data)
    scm.inter <- foreach::foreach(
      gene_id = seq_len(nrow(data)),
      .combine = cbind,
      .export = "get_scm"
    ) %dopar% {
      perturb_tmp <- data
      if (is_deletion) {
        perturb_tmp <- perturb_tmp[-gene_id, , drop = FALSE]
      } else {
        perturb_tmp[gene_id, ] <-
          perturb_tmp[gene_id, ] * perturb
      }
      get_scm(
        mem = perturb_tmp,
        graph = dag,
        id = Features[gene_id]
      )
    }
    diffCoeff_final_result <- list(
      perturb = list(scm.inter),
      ref = list(scm.ref),
      n_sample = 1,
      n_permutation = 1
    )
  } else if (perturbation == "GRN") {
    grn_args <- list(
      object = data,
      net_struc = dag,
      oracle = oracle,
      links = links,
      save_dir = if (is.null(save_dir)) tempfile("causfate_grn_") else save_dir,
      base_GRN = grn_prior,
      group.by = group.by,
      assay = assay,
      layer = layer,
      perturb_value = 0,
      n_propagation = n_propagation,
      alpha = alpha,
      overwrite = overwrite,
      n_pca_dims = n_pca_dims,
      threshold_number = threshold_number,
      bagging_number = bagging_number,
      n_jobs = n_jobs,
      counts_layer = counts_layer,
      embedding = embedding,
      features = features,
      verbal = verbal
    )
    
    if (!is.null(grn)) grn_args[names(training_options)] <- training_options
    grn_args <- modifyList(
      grn_args,
      dots
    )
    
    regulator_result <- tryCatch(
      do.call(GRNPerturbResult, grn_args),
      error = function(e) {
        if (identical(conditionMessage(e), "No valid genes are available for perturbation.")) return(NULL)
        stop(e)
      }
    )
    diffCoeff_final_result <- complete_ko_coefficients(
      regulator_result, data, dag, assay, layer, group.by, genes
    )
  }
  diffCoeff_final_result$dist_metric <- dist_metric
  diffCoeff_final_result$effects <- EffectMatrix(diffCoeff_final_result, dist_metric = dist_metric)
  if (is.null(diffCoeff_final_result$gene_method)) {
    ids <- rownames(diffCoeff_final_result$effects)
    diffCoeff_final_result$gene_method <- setNames(rep("single_feature", length(ids)), ids)
  }
  return(diffCoeff_final_result)
}

#' Calculate coefficient differences
#'
#' Calculate coefficient differences from a set of `bn.fit` results and an
#' unperturbed reference.
#'
#' @param scm.inter A data frame of perturbed `bn.fit` coefficients.
#' @param scm.ref A data frame of reference `bn.fit` coefficients.
#' @param mode Character string specifying how coefficient differences are
#'   calculated. Currently, only `"mean"` is supported.
#'
#' @return A data frame of coefficient differences.
get_diffCoeff <- function(scm.inter = NULL, scm.ref = NULL, mode = "mean") {
  if (mode == "mean") {
    nGene <- ncol(scm.inter)
    diffCoeff_trans <- rep(scm.ref, nGene) - scm.inter
    diffCoeff <- diffCoeff_trans %>%
      t() %>%
      as.data.frame()
  } else {
    diffCoeff <- NULL
    warning("Invalid mode!")
  }
  return(diffCoeff)
}

#' Calculate coefficients after permutation-based perturbation
#'
#' Calculate graph coefficients after gene-wise permutation of single-cell
#' expression data.
#'
#' @param net_struc A `bn.fit` network structure.
#' @param data A data frame of single-cell expression data.
#' @param meta A character or factor vector of cell-type labels.
#' @param index A list of column indices, one element per cell sample.
#' @param n_sample Number of cell samples.
#' @param n_permutation Number of gene permutations per cell sample.
#' @param diffCoeff_mode Character string specifying the coefficient-difference
#'   calculation mode.
#' @param verbal Logical; whether to print progress messages.
#' @param replace Logical; whether permutation sampling is performed with
#'   replacement.
#'
#' @return A list containing reference and perturbed graph coefficients.
run_diffCoeff <- function(
    net_struc,
    data,
    meta,
    index,
    n_sample = 20,
    n_permutation = 20,
    diffCoeff_mode = "mean",
    verbal = F,
    replace = F
) {
  diffCoeff_ref <- vector(mode = "list", length = n_sample)
  meta <- as.matrix(meta)
  Features <- rownames(data)
  ds <- vector(mode = "list", length = n_sample)
  ds_per_all <- vector(mode = "list", length = n_sample)
  data_tmp <- vector(mode = "list", length = n_sample)
  meta_tmp <- vector(mode = "list", length = n_sample)
  if (verbal) {
    print("Begin diffCoeff reference calculation...")
  }
  if (inherits(data, "Seurat")) {
    data <- SeuratObject::LayerData(data, assay = "RNA", layer = "data")
  }
  for (i in 1:n_sample) {
    data_tmp[[i]] <- as.data.frame(as.matrix(data[, index[[i]], drop = FALSE]))
    meta_tmp[[i]] <- meta[index[[i]]]
    ds[[i]] <- gem2mem(data_tmp[[i]], meta_tmp[[i]], "mean")
    scm.ref <- get_scm(mem = ds[[i]], graph = net_struc, id = "ref")
    diffCoeff_ref[[i]] <- scm.ref
    names(diffCoeff_ref)[i] <- paste0("sample:", i, "_ref")
    
    ds_per_all[[i]] <- vector(mode = "list", length = n_permutation)
    
    for (j in 1:n_permutation) {
      # Draw once on the calling R process so worker scheduling cannot change
      # a seeded permutation. Coefficient fits below can still run in parallel.
      data_smpl_per <- as.matrix(data_tmp[[i]])
      for (gene in seq_len(nrow(data_smpl_per))) {
        positions <- sample.int(ncol(data_smpl_per), replace = replace)
        data_smpl_per[gene, ] <- data_smpl_per[gene, positions]
      }
      ds_per_all[[i]][[j]] <- gem2mem(
        gem = data_smpl_per,
        meta = meta_tmp[[i]],
        "mean"
      )
    }
    if (verbal) print(paste0("Reference #", i, " calculation complete."))
  }
  if (verbal) {
    ("Begin gene permutation...")
  }
  paral_index <- data.frame(
    i = rep(1:n_sample, each = n_permutation),
    h = rep(1:n_permutation, times = n_sample)
  )
  diffCoeff_final_result <- foreach::foreach(
    k = 1:(n_sample * n_permutation),
    .combine = rbind
  ) %dopar%
    {
      i <- paral_index[k, "i"]
      h <- paral_index[k, "h"]
      ds_per <- ds[[i]]
      scm.inter <- foreach::foreach(j = 1:nrow(ds[[i]]), .combine = cbind) %do%
        {
          if (j > 1) {
            ds_per[j - 1, ] <- ds[[i]][j - 1, ]
          }
          ds_per[j, ] <- ds_per_all[[i]][[h]][j, ]
          get_scm(ds_per, graph = net_struc, id = Features[j])
        }
      if (verbal) {
        print(paste0("n_sample:", i, "/n_permutation:", h, " done."))
      }
      list(k = k, perturb = scm.inter)
    }
  if (verbal) {
    print("All calculation done successfully!")
  }
  if (n_sample * n_permutation == 1) {
    l_name <- paste0(
      "sample_",
      paral_index[1, "i"],
      "/",
      n_sample,
      "_permute_",
      paral_index[1, "h"],
      "/",
      n_permutation
    )
    diffCoeff_final_result <- list(
      perturb = list(diffCoeff_final_result$perturb),
      ref = diffCoeff_ref,
      n_permutation = 1,
      n_sample = 1
    )
    names(diffCoeff_final_result$perturb) <- l_name
    return(diffCoeff_final_result)
  }
  row_index <- as.vector(unlist(diffCoeff_final_result[, "k"]))
  rownames(diffCoeff_final_result) <- paste0(
    "sample_",
    paral_index[row_index, "i"],
    "/",
    n_sample,
    "_permute_",
    paral_index[row_index, "h"],
    "/",
    n_permutation
  )
  diffCoeff_final_result <- list(
    perturb = diffCoeff_final_result[, "perturb"],
    ref = diffCoeff_ref,
    n_permutation = n_permutation,
    n_sample = n_sample
  )
  return(diffCoeff_final_result)
}

#' Permute expression values for a specific gene
#'
#' @param data_per A data frame containing expression data.
#' @param gene_pos Integer index of the gene to permute.
#'
#' @return The data frame with the selected gene permuted.
g_per <- function(data_per, gene_pos) {
  data_per[gene_pos, ] <- as.numeric(sample(
    data_per[gene_pos, ],
    length(data_per[gene_pos, ])
  ))
  return(data_per)
}

#' Calculate structural causal model coefficients
#'
#' Calculate `bn.fit` coefficients for a network and a cell-type expression
#' data frame.
#'
#' @param mem A data frame of cell-type expression values.
#' @param graph A `bn.fit` network structure.
#' @param id Character identifier for the sampling and perturbation result.
#'
#' @return A data frame of fitted edge coefficients.
get_scm <- function(mem = NULL, graph = NULL, id = NULL) {
  if (is.null(mem)) {
    stop("MEM data is missing")
  }
  if (is.null(graph)) {
    stop("DAG used for linear regression is missing")
  }
  if (is.null(id)) {
    stop(
      "id should be given to label the information of sampling and permutation, best in the form of s1p1"
    )
  }
  
  fit_result <- bnlearn::bn.fit(graph, mem)
  arcs <- bnlearn::arcs(graph)
  graph_coef <- stats::coef(fit_result)
  values <- vapply(seq_len(nrow(arcs)), function(i) {
    graph_coef[[arcs[i, "to"]]][arcs[i, "from"]]
  }, numeric(1))
  scm_result <- data.frame(values)
  names(scm_result) <- id
  if (nrow(arcs)) rownames(scm_result) <- paste(arcs[, "from"], arcs[, "to"], sep = "~")
  return(scm_result)
}
