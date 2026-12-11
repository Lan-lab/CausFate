# Graph learning has its own stratified, with-replacement sampler.
# The perturbation API uses a different sampling contract.
with_graph_collation <- function(code) {
  previous <- Sys.getlocale("LC_COLLATE")
  previous_icu <- icuGetCollate()
  if (identical(previous, "C.UTF-8") && identical(previous_icu, "root")) return(force(code))
  on.exit({
    Sys.setlocale("LC_COLLATE", previous)
    if (!identical(previous_icu, "ICU not in use") && !identical(previous_icu, icuGetCollate())) {
      icuSetCollate(locale = previous_icu)
    }
  })
  if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", "C.UTF-8")))) {
    Sys.setlocale("LC_COLLATE", "C")
    icuSetCollate(locale = "root")
    if (!identical(icuGetCollate(), "root")) stop("Graph learning requires C.UTF-8 or ICU root collation.")
  }
  force(code)
}

graph_learning_input <- function(dat, mode, n_features) {
  if (mode == "bulk") {
    x <- dat
    labels <- NULL
  } else if (inherits(dat, "Seurat")) {
    x <- perturb_layer(dat, "RNA", "data")
    labels <- as.character(dat[[]][colnames(x), "celltype"])
  } else {
    if (!is.list(dat)) stop("Use a Seurat object or list(x = matrix, labels = states).")
    x <- dat$x
    labels <- dat$labels
    if (!is.null(names(labels)) && !identical(names(labels), colnames(x))) {
      stop("Named labels must match the columns of x in order.")
    }
    labels <- as.character(labels)
  }
  if (is.data.frame(x)) x <- as.matrix(x)
  if (length(dim(x)) != 2L || ncol(x) < 2L || nrow(x) < 2L ||
      (!is.numeric(x) && !inherits(x, "dMatrix"))) stop("Expected a numeric expression matrix.")
  if (is.null(rownames(x))) rownames(x) <- as.character(seq_len(nrow(x)))
  if (anyNA(rownames(x)) || any(!nzchar(rownames(x))) || anyDuplicated(rownames(x))) {
    stop("Feature names must be unique and nonempty.")
  }
  if (mode == "single_cell" && (length(labels) != ncol(x) || anyNA(labels) || any(!nzchar(labels)))) {
    stop("Supply one nonempty celltype label per expression column.")
  }
  if (!is.null(colnames(x)) && anyDuplicated(colnames(x))) stop("Expression column names must be unique.")
  nodes <- if (mode == "bulk") colnames(x) else names(table(labels))
  if (length(nodes) < 2L || anyNA(nodes) || any(!nzchar(nodes)) || anyDuplicated(nodes) ||
      any(grepl("~", nodes, fixed = TRUE)) || "from" %in% nodes || any(grepl("coefficients.", nodes))) {
    stop("Invalid state names for native aggregation and pruning.")
  }
  groups <- setNames(lapply(nodes, function(node) which(labels == node)), nodes)
  if (!is.null(n_features)) {
    if (length(n_features) != 1L || !is.finite(n_features) || n_features < 2 || n_features != floor(n_features)) {
      stop("n_features must be NULL or an integer of at least two.")
    }
    # Process one expression row at a time, including sparse Seurat layers.
    # Rank features by the tie-corrected statistic, breaking ties by feature name.
    n <- ncol(x)
    sizes <- lengths(groups)
    score <- vapply(seq_len(nrow(x)), function(i) {
      v <- as.numeric(x[i, ])
      if (any(!is.finite(v)) || min(v) == max(v)) return(NA_real_)
      if (mode == "bulk") return(stats::var(v))
      if (sum(v != 0) < 3L) return(NA_real_)
      ranks <- rank(v, ties.method = "average")
      sums <- vapply(groups, function(idx) sum(ranks[idx]), 0.0)
      ties <- as.numeric(table(v))
      correction <- 1 - sum(ties^3 - ties)/(n^3 - n)
      max(0, (12/(n*(n+1))*sum(sums^2/sizes) - 3*(n+1))/correction)
    }, 0.0)
    eligible <- which(is.finite(score))
    selected <- eligible[order(-score[eligible], rownames(x)[eligible], method = "radix")]
    x <- x[head(selected, n_features), , drop = FALSE]
  }
  x <- as.matrix(x)
  if (nrow(x) < 2L || any(!is.finite(x))) stop("Insufficient finite input features.")
  list(x = x, nodes = nodes, groups = groups, mode = mode)
}

ug_parameters <- function(ugMethod, params) {
  density_method <- identical(ugMethod, "slopcor")
  if (!density_method && !identical(ugMethod, "cmi2ni")) {
    stop('Unsupported ugMethod. Use "slopcor" or "cmi2ni".')
  }
  if (is.null(params)) {
    return(if (density_method) seq_len(20L)/20L else seq(.05, .24, .01))
  }
  if (!length(params) || !is.numeric(params) || any(!is.finite(params))) {
    stop("Supply finite numeric skeleton parameters.")
  }
  if (density_method && any(params < 0 | params > 1)) stop("SLOPcor densities must be in [0, 1].")
  if (!density_method && any(params <= 0)) stop("CMI2NI thresholds must be positive.")
  params
}

# Prepare the skeleton learner once per sample so density settings share SLOPcor scores.
ug_parameter_path <- function(mem, ugMethod) {
  if (identical(ugMethod, "slopcor")) return(slopcor_density_path(mem))
  function(param) network.cmi2ni(mem, lambda = param)
}

slopcor_density_path <- function(mem) {
  x <- as.matrix(mem)
  if (nrow(x) < 3L || any(apply(x, 2L, function(col) all(col == col[1L])))) {
    stop("SLOPcor needs at least three features and variation in each state.")
  }
  z <- stats::qnorm((apply(x, 2L, rank, ties.method = "average") - .5)/nrow(x))
  r <- corpcor::cor.shrink(z, verbose = FALSE)
  r <- (r + t(r))/2
  condition <- rcond(r)
  if (!is.finite(condition) || condition <= 1e-12) stop("Ill-conditioned SLOPcor state correlation.")
  scores <- slopcor_min_scores(r, 1e-12)
  pairs <- which(upper.tri(scores), arr.ind = TRUE)
  strength <- scores[pairs]
  ordered <- order(-strength, pairs[,1L], pairs[,2L], method = "radix")
  ranked <- pairs[ordered[strength[ordered] > 0], , drop = FALSE]
  states <- colnames(x)
  function(density) {
    # Remove floating-point error at integer boundaries of the density budget.
    budget <- density * nrow(pairs)
    nearest <- round(budget)
    if (abs(budget - nearest) <= 4 * .Machine$double.eps * max(1, budget)) budget <- nearest
    kept <- ranked[seq_len(min(nrow(ranked), floor(budget))), , drop = FALSE]
    data.frame(node1 = states[kept[,1L]], node2 = states[kept[,2L]],
               strength = scores[kept])
  }
}

graph_state_means <- function(x, groups) {
  m <- vapply(groups, function(idx) rowMeans(x[, idx, drop = FALSE]), numeric(nrow(x)))
  rownames(m) <- rownames(x)
  as.data.frame(m, check.names = FALSE)
}

graph_candidates <- function(input, resampling_fraction, N_smpl, params, whiteList, blackList,
                             root, ugMethod, dagMethod, ncores, seed) {
  count_ok <- function(v) length(v) == 1L && is.numeric(v) && is.finite(v) && v >= 1 && v == floor(v)
  if (!count_ok(N_smpl) || !count_ok(ncores) || length(seed) != 1L || !is.finite(as.numeric(seed)) ||
      as.numeric(seed) < 0 || as.numeric(seed) > .Machine$integer.max) stop("Invalid sample count, ncores or seed.")
  if (length(resampling_fraction) != 1L || !is.finite(resampling_fraction) ||
      resampling_fraction <= 0 || resampling_fraction > 1) stop("resampling_fraction must be in (0, 1].")
  if (!all(root %in% input$nodes)) stop("root contains an unknown state.")
  params <- ug_parameters(ugMethod, params)
  white <- parse_edge_list(whiteList)
  black <- parse_edge_list(blackList)
  if (!is.null(white)) white <- white[, c("from", "to"), drop = FALSE]
  if (!is.null(black)) black <- black[, c("from", "to"), drop = FALSE]
  for (edges in list(white, black)) {
    if (!is.null(edges) && (!all(c(edges$from,edges$to) %in% input$nodes) || any(edges$from == edges$to))) {
      stop("Invalid directed constraint.")
    }
  }
  if (any(white$to %in% root) ||
      (!is.null(white) && !is.null(black) && nrow(merge(white, black, by = c("from", "to"))) > 0L)) {
    stop("A whitelist arc conflicts with the root or blacklist.")
  }
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  })
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  seed <- as.numeric(seed)
  set.seed(seed)
  subseeds <- if (seed >= 1) stats::runif(N_smpl, 1, seed) else sample.int(.Machine$integer.max, N_smpl, replace = TRUE)
  fit_grid <- function(mem) {
    path <- ug_parameter_path(mem, ugMethod)
    learner <- get(dagMethod, envir = asNamespace("bnlearn"), mode = "function")
    before <- .Random.seed
    grids <- lapply(params, function(p) {
      assign(".Random.seed", before, .GlobalEnv)
      blocked <- genBList(path(p), nodes = input$nodes, root = root, blackList = black)
      learner(mem, blacklist = blocked, whitelist = white)
    })
    setNames(grids, paste0("param_", params))
  }
  if (input$mode == "bulk") return(fit_grid(as.data.frame(input$x, check.names = FALSE)))
  draw <- function(i) {
    set.seed(subseeds[i])
    idx <- lapply(input$groups, function(group) {
      n <- length(group)
      group[sample.int(n, max(1L, floor(n * resampling_fraction)), replace = TRUE)]
    })
    fit_grid(graph_state_means(input$x, idx))
  }
  if (ncores == 1L || .Platform$OS.type == "windows") return(lapply(seq_len(N_smpl), draw))
  grids <- parallel::mclapply(seq_len(N_smpl), draw, mc.cores = min(ncores,N_smpl), mc.set.seed = FALSE)
  failed <- which(vapply(grids, function(g) is.null(g) || inherits(g, "try-error"), TRUE))
  if (length(failed)) stop("Graph learning failed in draw ", failed[1L], ": ", grids[[failed[1L]]])
  grids
}
