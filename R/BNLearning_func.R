#' Learn an undirected graph
#'
#' Use an undirected-graph algorithm to identify connections between nodes.
#'
#' @param mem A data matrix with genes in rows and cell types in columns.
#' @param param SLOPcor edge density in [0, 1] or a positive CMI2NI threshold.
#' @param plot Logical; whether to plot the learned graph.
#' @param weight Logical; whether to display edge weights in the plot.
#' @param ugMethod Skeleton method: `"slopcor"` (default) or `"cmi2ni"`.
#'
#' @return A data frame of undirected edges with columns node1, node2 and strength.
UG_methods <- function(
  mem,
  param = 0.2,
  plot = FALSE,
  weight = FALSE,
  ugMethod = "slopcor"
) {
  if (length(param) != 1L) stop("Supply one skeleton parameter.")
  param <- ug_parameters(ugMethod, param)
  path <- ug_parameter_path(mem, ugMethod)
  ug <- path(param)
  if (plot) {
    ugPlot(ug, main = paste0(ugMethod, ", para = ", param), weight = weight, nodes = colnames(mem))
  }
  return(ug)
}


#' Learn directed graphs over a parameter grid
#'
#' Learn a collection of network structures for all values in `params` using
#' the selected undirected- and directed-graph methods.
#'
#' @param mem A data matrix with genes in rows and cell types in columns.
#' @param params Numeric grid. NULL uses the 20 default settings for the selected method.
#' @param whiteList A data frame or character vector specifying arcs that must
#'   be present in the network.
#' @param blackList A data frame or character vector specifying arcs that must
#'   not be present in the network.
#' @param root Character vector of root nodes, which cannot have incoming arcs.
#' @param ugMethod Skeleton method: `"slopcor"` (default) or `"cmi2ni"`.
#' @param dagMethod Character string specifying the method used to determine arc
#'   directions.
#' @param ncores Number of cores available for computation.
#'
#' @return A list of network structures, one for each parameter value.
DG_grid <- function(
  mem,
  params = NULL,
  whiteList = NULL,
  blackList = NULL,
  root = NULL,
  ugMethod = "slopcor",
  dagMethod = "hc",
  ncores = 1
) {
  params <- ug_parameters(ugMethod, params)
  dags <- foreach::foreach(param = params, .combine = c) %do%
    {
      tmp <- list()
      tmp[[1]] <- DG_methods(
        mem = (mem),
        param = param,
        root = root,
        whiteList = whiteList,
        blackList = blackList,
        ugMethod = ugMethod,
        dagMethod = dagMethod
      )
      tmp
    }
  names(dags) <- paste0("param_", params)
  dags
}

#' Learn a directed graph
#'
#' Learn a directed network using one tuning parameter and the selected graph
#' learning methods.
#'
#' @param mem A data matrix with genes in rows and cell types in columns.
#' @param param Numeric tuning parameter for the undirected-graph method.
#' @param root Character vector of root nodes, which cannot have incoming arcs.
#' @param whiteList A data frame or character vector specifying arcs that must
#'   be present in the network.
#' @param blackList A data frame or character vector specifying arcs that must
#'   not be present in the network.
#' @param plot Logical; whether to plot the learned network.
#' @param ugMethod Skeleton method: `"slopcor"` (default) or `"cmi2ni"`.
#' @param dagMethod Character string specifying the method used to determine arc
#'   directions.
#'
#' @return The network structure learned with the specified parameter and
#'   methods.
DG_methods <- function(
  mem,
  param = 0.2,
  root = NULL,
  whiteList = NULL,
  blackList = NULL,
  plot = FALSE,
  ugMethod = "slopcor",
  dagMethod = "hc"
) {
  "Edges in whiteList and blackList should be in the form of node1~node2"
  ug <- UG_methods((mem), param = param, ugMethod = ugMethod)
  nodes <- colnames((mem))
  blackList <- genBList(ug, nodes = nodes, root = root, blackList = blackList)
  whiteList <- parse_edge_list(whiteList)
  dag <- get(dagMethod)(
    as.data.frame(mem),
    blacklist = blackList,
    whitelist = whiteList
  )
  main <- paste0(
    "method = ",
    ugMethod,
    ", ng = ",
    nrow((mem)),
    ", param = ",
    param
  )
  if (plot) {
    bnlearn::graphviz.plot(dag, main = main, shape = "circle")
  }
  dag
}


#' Learn Bayesian network structures
#'
#' Fit one directed graph per bootstrap draw and undirected-graph parameter.
#'
#' @param dat A Seurat object with normalized RNA data and celltype metadata,
#'   or a list with a numeric feature-by-cell matrix `x` and matching `labels`.
#'   In bulk mode, supply a feature-by-state matrix or data frame.
#' @param resampling_fraction Fraction of each state's cells drawn with
#'   replacement. The default draws each state's original cell count.
#' @param N_smpl Number of stratified bootstrap draws; bulk uses one matrix.
#' @param params Numeric grid. NULL selects 20 densities (0.05 to 1) for SLOPcor
#'   or 20 thresholds (0.05 to 0.24) for cmi2ni.
#' @param whiteList,blackList Directed constraints for candidate learning, as
#'   from/to columns or strings such as `"A~B"`. Whitelisted candidate edges
#'   are subject to subsequent aggregation and coefficient trimming.
#' @param root Optional state name(s) forbidden incoming arcs in every candidate.
#' @param ugMethod Undirected graph method. The default, `"slopcor"`, uses SLOPcor (shrinkage-based smallest low-order partial correlation).
#'   It shrinks the state correlation matrix toward the identity and ranks each pair by the smallest
#'   absolute value among its marginal and first-order partial correlations. Select
#'   `"cmi2ni"` for the matched CMI2NI bootstrap.
#' @param dagMethod Directed learner from bnlearn. The default hc uses Gaussian
#'   BIC on signed state means.
#' @param ncores Number of bootstrap workers on platforms supporting fork.
#' @param mode Either `"single_cell"` or `"bulk"`.
#' @param seed Graph-learning seed (default 42).
#' @param n_features Maximum eligible features, ranked by tie-corrected
#'   Kruskal-Wallis H in single-cell mode or across-state variance in bulk.
#'   Use NULL for an already selected feature or PC axis, preserving row order.
#' @return A list of parameter-named bn candidates in bulk mode, or a list of
#'   such grids (one per draw) in single-cell mode.
#' @export
#' @importFrom magrittr %>%
#' @importFrom foreach %dopar%
#' @importFrom foreach %do%
#' @importFrom tidyr replace_na
#' @import bnlearn
BNLearning <- function(
  dat,
  resampling_fraction = 1,
  N_smpl = 10,
  params = NULL,
  whiteList = NULL,
  blackList = NULL,
  root = NULL,
  ugMethod = "slopcor",
  dagMethod = "hc",
  ncores = 1,
  mode = "single_cell",
  seed = 42,
  n_features = 2000L
) with_graph_collation({
  mode <- match.arg(mode, c("single_cell", "bulk"))
  input <- graph_learning_input(dat, mode, n_features)
  graph_candidates(input, resampling_fraction, N_smpl, params, whiteList,
                   blackList, root, ugMethod, dagMethod, ncores, seed)
})

#' Learn the principal DAG from data
#'
#' Aggregate candidate graphs by joint voting, remove cycles, then prune once
#' on all selected features using unsampled state means.
#'
#' @inherit local_pruning details
#' @inheritParams BNLearning
#' @param Emin,Emax Optional lower and upper arc counts for eligible candidates.
#' @param trim Logical; use one relative-coefficient trim with the defaults in `trimDAG()`.
#'   Set FALSE to return the raw acyclic graph for a separate case-specific trim.
#' @param plot Logical; display the returned network.
#' @return A bn object containing every input state.
#' @export
learnDAG <- function(
  dat,
  resampling_fraction = 1,
  N_smpl = 10,
  params = NULL,
  whiteList = NULL,
  blackList = NULL,
  root = NULL,
  ugMethod = "slopcor",
  dagMethod = "hc",
  ncores = 1,
  mode = "single_cell",
  Emin = NULL,
  Emax = NULL,
  seed = 42,
  n_features = 2000L,
  trim = TRUE,
  plot = FALSE
) with_graph_collation({
  mode <- match.arg(mode, c("single_cell", "bulk"))
  input <- graph_learning_input(dat, mode, n_features)
  grids <- graph_candidates(input, resampling_fraction, N_smpl, params, whiteList,
                   blackList, root, ugMethod, dagMethod, ncores, seed)
  freq <- if (mode == "bulk") combineDAGs(grids, Emin, Emax) else
    combineDAGsmpl(grids, Emin, Emax, ncores = ncores, model_averaging = "joint")
  dag <- bnlearn::empty.graph(input$nodes)
  if (nrow(freq)) {
    mem <- if (mode == "bulk") as.data.frame(input$x, check.names = FALSE) else
      graph_state_means(input$x, input$groups)
    kept <- local_pruning(freq, mem)
    bnlearn::arcs(dag) <- as.matrix(kept[, c("from","to"), drop = FALSE])
    if (trim && bnlearn::narcs(dag)) {
      dag <- trimDAG(mem, dag, plot = FALSE)
    }
  }
  if (plot) bnlearn::graphviz.plot(dag, shape = "ellipse")
  dag
})

#' Combine DAGs and remove cycles
#'
#' Combine learned DAGs and remove cycles from the resulting network.
#'
#' @param DAGs A list of learned DAGs.
#' @param mode Character string specifying `"single_cell"` or `"bulk"` mode.
#' @param Emin Minimum number of arcs required for a DAG to be retained.
#' @param Emax Maximum number of arcs allowed for a DAG to be retained.
#'
#' @inheritParams local_pruning
#' @param plot Logical; display the combined network.
#' @return A `bn` object representing the combined acyclic graph.
#' @export
combineAndRmCyc <- function(
  DAGs,
  mode = "single_cell",
  Emin = NULL,
  Emax = NULL,
  mem = NULL,
  plot = TRUE
) {
  mode <- match.arg(mode, c("single_cell", "bulk"))
  grid <- if (mode == "bulk") DAGs else DAGs[[1L]]
  ctypes <- bnlearn::nodes(grid[[1L]])
  crudeUG <- if (mode == "bulk") combineDAGs(DAGs, Emin, Emax) else
    combineDAGsmpl(DAGs, Emin, Emax, ncores = 1L, model_averaging = "two-tier", mem = mem)
  kept <- local_pruning(crudeUG, mem)
  df2bn(kept, ctypes, plot)
}

#' Remove cycles in descending edge-weight order
#'
#' @param dS A summarized network structure.
#'
#' @param mem Full unsampled learning-feature-by-state means, or the full
#'   learning matrix in bulk mode. Without data, an ambiguous reciprocal pair
#'   uses the legacy greedy edge order and emits a warning.
#' @details The less frequent reciprocal direction is discarded first. For
#'   equal positive frequencies, when both directions are individually feasible in the same
#'   partial DAG, complete both greedy paths, branching at later ties.
#'   Score complete DAGs before coefficient trimming with Gaussian BIC.
#'   Within 1e-8 of the maximum score, prefer the path whose first differing
#'   direction starts at the earlier state name in UTF-8 byte order.
#' @return A summarized acyclic network structure.
#' @export
local_pruning <- function(dS, mem = NULL) with_graph_collation({
  if (!nrow(dS)) return(dS)
  votes <- rmCyc2(dS)
  votes <- votes[order(-votes$freq), , drop = FALSE]
  states <- sort(unique(enc2utf8(c(votes$from, votes$to))), method = "radix")
  from <- match(votes$from, states)
  to <- match(votes$to, states)
  reverse <- match(paste(to, from), paste(from, to))
  reach <- diag(TRUE, length(states))
  best <- -Inf
  candidates <- list()
  warned <- FALSE
  branched <- FALSE
  tolerance <- 1e-8

  # reach[a,b] includes the zero-length path. Adding u -> v connects every
  # ancestor of u to every descendant of v.
  insert <- function(reach, i) {
    reach[reach[, from[i]], reach[to[i], ]] <- TRUE
    reach
  }
  walk <- function(i, reach, kept) {
    while (i <= nrow(votes)) {
      u <- from[i]
      v <- to[i]
      # A branch may already have inserted i when its reverse was scanned.
      if (!reach[v, u] && !(i %in% kept)) {
        j <- reverse[i]
        if (!is.na(j) && j > i && !reach[u, v]) {
          if (!is.null(mem)) {
            if (!branched) {
              mem <<- as.data.frame(mem, check.names = FALSE)
              if (!all(states %in% names(mem))) stop("Missing state columns in scoring matrix.")
              branched <<- TRUE
            }
            choices <- if (u < v) c(i, j) else c(j, i)
            for (choice in choices) {
              walk(i + 1L, insert(reach, choice), c(kept, choice))
            }
            return(invisible(NULL))
          }
          if (!warned) {
            warning("Ambiguous reciprocal votes without mem: using greedy edge order.", call. = FALSE)
            warned <<- TRUE
          }
        }
        reach <- insert(reach, i)
        kept <- c(kept, i)
      }
      i <- i + 1L
    }
    if (!branched) return(kept)
    dag <- bnlearn::empty.graph(names(mem))
    bnlearn::arcs(dag) <- as.matrix(votes[kept, c("from", "to"), drop = FALSE])
    score <- as.numeric(bnlearn::score(dag, mem, type = "bic-g"))
    if (is.na(score) || score == Inf) stop("Invalid Gaussian BIC for a complete candidate DAG.")
    # Visit paths in canonical order. A later candidate with an equal or
    # lower score than an earlier record can never win.
    if (score > best) {
      best <<- score
      candidates <<- Filter(function(x) x$score >= best - tolerance, candidates)
      candidates[[length(candidates) + 1L]] <<- list(score = score, kept = kept)
    }
    invisible(NULL)
  }
  kept <- walk(1L, reach, integer())
  if (branched) {
    if (!length(candidates)) stop("All complete candidate DAGs have Gaussian BIC of -Inf.")
    kept <- candidates[[1L]]$kept
  }
  votes[kept, , drop = FALSE]
})

#' Test a network for cycles
#'
#' @param dS A summarized network structure.
#'
#' @return `TRUE` if the network contains a cycle; otherwise, `FALSE`.
#' @keywords internal
hasCyc <- function(dS) {
  Es <- dS[c("from", "to")]
  Es[, 1] <- as.character(Es[, 1])
  Es[, 2] <- as.character(Es[, 2])
  Ys <- Es %>%
    as.matrix() %>%
    (graph::ftM2graphNEL) %>%
    (Rgraphviz::layoutGraph) %>%
    (graph::nodeRenderInfo) %>%
    .$nodeY %>%
    sort() %>%
    rev()
  coords <- Es %>% dplyr::mutate(from = Ys[from], to = Ys[to])
  return(!all(coords$from > coords$to))
}

#' Generate bootstrap indices
#'
#' Create sampling indices for `run_diffCoeff()`.
#'
#' @param meta A character or factor vector of cell-type labels.
#' @param bootstrap_times Number of bootstrap samples.
#' @param resampling_fraction Fraction of cells included in each resampled
#'   dataset.
#'
#' @return A list of sampling-index vectors.
#' @export
#'
bootstrap_index <- function(meta, bootstrap_times, resampling_fraction) {
  draw_state_samples(meta, bootstrap_times, resampling_fraction, min_cells = 0L)
}

draw_state_samples <- function(meta, n_sample, fraction, min_cells) {
  positions <- seq_along(meta)
  names(positions) <- names(meta)
  groups <- unname(split(positions, meta, drop = TRUE))
  sizes <- pmax(min_cells, floor(lengths(groups) * fraction))
  replicate(n_sample, {
    unlist(Map(function(cells, size) {
      cells[sample.int(length(cells), size, replace = FALSE)]
    }, groups, sizes))
  }, simplify = FALSE)
}

#' Combine DAGs across cell samples
#'
#' Combine the network structures in `dags.smpl` after filtering them by their
#' numbers of arcs.
#'
#' @param dags.smpl Candidate grids returned by `BNLearning()` in single-cell mode.
#' @param Emin Minimum number of arcs required for a network to be retained.
#' @param Emax Maximum number of arcs allowed for a network to be retained.
#' @param ncores Number of cores used for computation.
#' @inheritParams local_pruning
#' @param model_averaging Character string specifying the model-averaging
#'   strategy: `"joint"` or `"two-tier"`.
#'
#' @return A data frame containing the summarized network structure.
#' @export
combineDAGsmpl <- function(
    dags.smpl,
    Emin = NULL,
    Emax = NULL,
    ncores = 64,
    model_averaging = c("joint", "two-tier"),
    mem = NULL
) {
  
  model_averaging <- match.arg(model_averaging)
  
  doParallel::registerDoParallel(cores = ncores)
  
  if (model_averaging == "joint") {
    
    Efreqs.tmp <- foreach::foreach(
      i_smpl = 1:length(dags.smpl),
      .combine = rbind
    ) %dopar% {
      combineDAGs(
        dags.smpl[[i_smpl]],
        Emin = Emin,
        Emax = Emax
      )
    }
    
  } else if (model_averaging == "two-tier") {
    
    Efreqs.tmp <- foreach::foreach(
      i_smpl = 1:length(dags.smpl),
      .combine = rbind
    ) %dopar% {
      
      x <- combineDAGs(
        dags.smpl[[i_smpl]],
        Emin = Emin,
        Emax = Emax
      )
      
      if (is.null(x) ||
          nrow(x) == 0 ||
          !all(c("from", "to", "freq") %in% colnames(x))) {
        return(NULL)
      }
      
      x <- x[
        x$freq != 0,
        ,
        drop = FALSE
      ]
      
      if (nrow(x) == 0) {
        return(NULL)
      }
      
      local_pruning(x, mem = mem)
    }
  }
  
  if (is.null(Efreqs.tmp)) return(data.frame(from = character(), to = character(), freq = numeric()))
  Efreqs.tmp %>%
    dplyr::group_by(from, to) %>%
    dplyr::summarise(freq = sum(freq), .groups = "drop") %>%
    as.data.frame() %>%
    dplyr::mutate(edge = paste0(from, "~", to)) %>%
    tibble::remove_rownames() %>%
    tibble::column_to_rownames("edge")
}


#' Combine DAGs
#'
#' Combine network structures after filtering them by their numbers of arcs.
#'
#' @param dags A list of network structures returned by `DG_grid()`.
#' @param Emin Minimum number of arcs required for a network to be retained.
#' @param Emax Maximum number of arcs allowed for a network to be retained.
#'
#' @return A data frame containing the summarized network structure.
#' @export
combineDAGs <- function(dags, Emin = NULL, Emax = NULL) {
  Efreqs <- foreach::foreach(i = 1:length(dags), .combine = rbind) %do%
    {
      bool1 <- ifelse(is.null(Emin), TRUE, bnlearn::narcs(dags[[i]]) >= Emin)
      bool2 <- ifelse(is.null(Emax), TRUE, bnlearn::narcs(dags[[i]]) <= Emax)
      bool <- bool1 && bool2
      # bool <- (bnlearn::narcs(dags[[i]]) >= Emin) && (bnlearn::narcs(dags[[i]]) <= Emax)
      if (isTRUE(bool)) {
        Efreq <- bnlearn::arcs(dags[[i]]) %>%
          as.data.frame() %>%
          dplyr::mutate(freq = 1)
        Efreq
      } else {
        NULL
      }
    }
  if (is.null(Efreqs)) {
    return(data.frame(from = character(), to = character(), freq = numeric()))
  }
  Efreqs %>%
    dplyr::group_by(from, to) %>%
    dplyr::summarise(freq = sum(freq)) %>%
    as.data.frame() %>%
    dplyr::mutate(edge = paste0(from, "~", to)) %>%
    tibble::remove_rownames() %>%
    tibble::column_to_rownames("edge")
}

#' Trim a DAG using relative absolute regression coefficients
#'
#' Fit each state's original parents together. Once a state's parent count
#' reaches `n_threshold`, retain each edge whose absolute coefficient
#' is at least `beta_threshold` times the sum of all its parents' absolute
#' coefficients (excluding the intercept). When none qualify, retain the
#' strongest parent, breaking exact ties in the input graph's node order.
#' A root stays a root. If all coefficients are zero, all meet the cutoff.
#'
#' @param dat_tmp Numeric feature-by-state matrix or data frame of state means.
#' @param e A directed acyclic graph of class `bn`, with states as nodes.
#' @param n_threshold Minimum number of parents that triggers coefficient-based refinement.
#' @param beta_threshold Minimum share of the total absolute coefficient
#'   required to retain an incoming edge, between 0 and 1 inclusive.
#' @param plot Logical; whether to plot the trimmed DAG.
#' @param trim_from,beta_share_cutoff Former names for `n_threshold` and
#'   `beta_threshold`, respectively, supported for existing calls.
#' @return A `bn` graph with the original nodes and the retained directed edges.
#' @export
trimDAG <- function(dat_tmp, e, n_threshold = 2L,
                    beta_threshold = 0.3, plot = TRUE,
                    trim_from = NULL, beta_share_cutoff = NULL) {
  if (!missing(trim_from)) {
    if (!missing(n_threshold)) stop("Supply only one of n_threshold and trim_from.")
    n_threshold <- trim_from
  }
  if (!missing(beta_share_cutoff)) {
    if (!missing(beta_threshold)) stop("Supply only one of beta_threshold and beta_share_cutoff.")
    beta_threshold <- beta_share_cutoff
  }
  if (!is.numeric(n_threshold) || length(n_threshold) != 1L ||
      !is.finite(n_threshold) || n_threshold < 1 ||
      n_threshold != floor(n_threshold)) {
    stop("n_threshold must be a positive integer.")
  }
  if (!is.numeric(beta_threshold) || length(beta_threshold) != 1L ||
      !is.finite(beta_threshold) || beta_threshold < 0 || beta_threshold > 1) {
    stop("beta_threshold must be a number between 0 and 1.")
  }
  if (!is.logical(plot) || length(plot) != 1L || is.na(plot)) {
    stop("plot must be TRUE or FALSE.")
  }
  nodes <- bnlearn::nodes(e)
  edges <- bnlearn::arcs(e)
  if (nrow(edges)) {
    fit <- bnlearn::bn.fit(e, as.data.frame(dat_tmp, check.names = FALSE))
    keep <- rep(TRUE, nrow(edges))
    for (child in nodes) {
      idx <- which(edges[, "to"] == child)
      if (!length(idx) || length(idx) < n_threshold) next
      beta <- abs(fit[[child]]$coefficients[-1L])
      parents <- edges[idx, "from"]
      if (!setequal(names(beta), parents) || any(!is.finite(beta))) {
        stop("Cannot prune ", child, ": expected a finite fitted slope for every parent.")
      }
      keep[idx] <- beta[parents] >= beta_threshold * sum(beta)
      if (!any(keep[idx])) {
        tied <- parents[beta[parents] == max(beta)]
        strongest <- nodes[nodes %in% tied][1L]
        keep[idx[match(strongest, parents)]] <- TRUE
      }
    }
    bnlearn::arcs(e) <- edges[keep, , drop = FALSE]
  }
  if (plot) bnlearn::graphviz.plot(e, shape = "ellipse")
  e
}

#' Remove cycles using graph layout
#'
#' Remove cycles from a network according to its hierarchical layout.
#'
#' @param dS A summarized network structure.
#'
#' @return A summarized network structure with cycles removed.
#' @export
rmCycL <- function(dS) {
  Es <- dS[c("from", "to")]
  Es[, 1] <- as.character(Es[, 1])
  Es[, 2] <- as.character(Es[, 2])
  # gp <- Es %>% as.matrix %>% graph::ftM2graphNEL
  # lgp <- Rgraphviz::layoutGraph(gp)
  # Ys <- graph::nodeRenderInfo(lgp)$nodeY
  Ys <- Es %>%
    as.matrix() %>%
    (graph::ftM2graphNEL) %>%
    (Rgraphviz::layoutGraph) %>%
    (graph::nodeRenderInfo) %>%
    .$nodeY %>%
    sort() %>%
    rev()
  coords <- Es %>% dplyr::mutate(from = Ys[from], to = Ys[to])
  dS.fltr <- dS[coords$from > coords$to, ]
  dS.fltr
}

#' Reduce undirected edges to directed edges
#'
#' @param dS A summarized network structure.
#'
#' @return A summarized directed network structure.
rmCyc2 <- function(dS) {
  dS <- dS %>% df2mat()
  dS[dS - t(dS) < 0] <- 0
  dS %>% mat2df()
}

#' Reduce undirected edges and normalize edge weight
#'
#' @param N A numeric adjacency matrix.
#'
#' @return A normalized adjacency matrix.
norm_mat <- function(N) {
  M <- N
  for (c in 1:nrow(M)) {
    for (d in 1:ncol(M)) {
      if (c < d) {
        if (M[c, d] + M[d, c] > 0) {
          if (M[c, d] > M[d, c]) {
            M[c, d] <- 1
            M[d, c] <- 0
          } else {
            M[c, d] <- 0
            M[d, c] <- 1
          }
        }
      }
    }
  }
  return(M)
}

#' Generate edge set
#'
#' @param fromSet Character vector of starting nodes.
#' @param toSet Character vector of ending nodes.
#' @param sep Character string used to separate node names.
#'
#' @return A character vector of edge names.
#' @export
setEdges <- function(fromSet, toSet, sep = "~") {
  edges <- paste(rep(fromSet, each = length(toSet)), toSet, sep = sep)
  selfs <- paste(fromSet, fromSet, sep = sep)
  return(setdiff(edges, selfs))
}


#' Summarize a gene-expression matrix
#'
#' Summarize a single-cell expression matrix into a cell-type expression matrix.
#'
#' @param gem A data frame or matrix of single-cell expression values.
#' @param meta A character or factor vector of cell-type labels.
#' @param FUN Character string specifying `"mean"` or `"median"`.
#'
#' @return A data frame of summarized expression values.
#' @export
gem2mem <- function(gem = NULL, meta = NULL, FUN = c("mean", "median")) {
  if (is.null(meta)) {
    warning(
      "Celltypes information is missing, MEM is identical to input GEM ..."
    )
    mem <- gem
  } else {
    celltype <- names(table(meta))
    mem <- data.frame(matrix(0, nrow = nrow(gem), ncol = length(celltype)))
    colnames(mem) <- celltype
    rownames(mem) <- rownames(gem)
    for (c in celltype) {
      if (FUN == "mean") {
        mem[, c] <- Matrix::rowMeans(gem[, meta == c, drop = FALSE])
      } else if (FUN == "median") {
        mem[, c] <- matrixStats::rowMedians(gem[, meta == c])
      }
    }
  }
  return(mem)
}


#' Generate blacklist
#'
#' @param ug An undirected graph represented as a data frame.
#' @param nodes Character vector of node names.
#' @param root Character vector of root nodes.
#' @param blackList An optional data frame or character vector of excluded arcs.
#'
#' @return A data frame containing excluded arcs.
genBList <- function(ug, nodes, root = NULL, blackList = NULL) {
  edgeAll <- setEdges(nodes, nodes, sep = "~")
  edgeCor <- paste0(c(ug$node1, ug$node2), "~", c(ug$node2, ug$node1))
  blacklist <- setdiff(edgeAll, edgeCor) %>%
    union(., setEdges(nodes, root)) %>%
    as.data.frame() %>%
    rlang::set_names("edge") %>%
    tidyr::separate(edge, c("from", "to"), sep = "~")
  blacklist <- rbind(blacklist, parse_edge_list(blackList))
  blacklist
}

#' Combine values into a unique vector
#'
#' @param ... Vectors to combine.
#'
#' @return A vector of unique values.
#' @keywords internal
alter <- function(...) {
  vec <- unique(c(rbind(...)))
  return(vec)
}

#' Get N edges
#'
#' @param dags A list of network structures.
#'
#' @return A named numeric vector containing the number of arcs in each
#'   network.
getNEdges <- function(dags) {
  nEdges <- sapply(
    1:length(dags),
    function(x) bnlearn::narcs(dags[[x]])
  ) %>%
    rlang::set_names(names(dags))
  nEdges
}

#' Convert a network data frame to a matrix
#'
#' Transform a summarized network structure into an adjacency matrix.
#'
#' @param DAG A summarized network structure.
#' @param ctypes Optional character vector of cell types.
#' @export
#'
#' @return An adjacency matrix corresponding to the summarized network.
df2mat <- function(DAG, ctypes = NULL) {
  if (class(DAG)[[1]] != "data.frame") {
    DAG <- DAG %>%
      as.data.frame() %>%
      dplyr::mutate(freq = 1)
  }
  DAG.dm <- tidyr::spread(DAG, key = to, value = freq) %>%
    tibble::remove_rownames() %>%
    tibble::column_to_rownames("from") %>%
    dplyr::mutate(dplyr::across(
      tidyselect::everything(),
      .fns = ~ replace_na(., 0)
    ))

  if (is.null(ctypes)) {
    ctypes <- union(rownames(DAG.dm), colnames(DAG.dm))
  }
  DAG.dm[setdiff(ctypes, rownames(DAG.dm)), ] <- 0
  DAG.dm[, setdiff(ctypes, colnames(DAG.dm))] <- 0
  DAG.dm <- DAG.dm[ctypes, ctypes] %>% as.matrix()
  DAG.dm
}

#' Convert a network matrix to a data frame
#'
#' Transform an adjacency matrix into a summarized network structure.
#'
#' @param DAG.dm A matrix representing a network structure.
#' @export
#'
#' @return A data frame containing the summarized network structure.
mat2df <- function(DAG.dm) {
  DAG <- DAG.dm %>%
    t() %>%
    as.table() %>%
    as.data.frame() %>%
    rlang::set_names(c("to", "from", "freq")) %>%
    subset(freq != 0) %>%
    .[, c("from", "to", "freq")] %>%
    dplyr::mutate(
      from = as.character(from),
      to = as.character(to),
      edge = paste0(from, "~", to)
    ) %>%
    tibble::remove_rownames() %>%
    tibble::column_to_rownames("edge")
  DAG
}

#' Convert a graph data frame to a Bayesian network
#'
#' @param dS A data frame with columns named `from` and `to`.
#' @param node_names Character vector of node names.
#' @param plot Logical; whether to plot the network.
#'
#' @return A `bn` object.
#' @export
df2bn <- function(dS, node_names, plot = TRUE) {
  e <- bnlearn::empty.graph(node_names)
  arcs(e) <- dS[, c("from", "to")]
  if (plot) {
    graphviz.plot(e, shape = "ellipse")
  }
  return(e)
}

#' Extract bn coefficients
#'
#' @param dag A `bn` object.
#' @param data A data frame or matrix used to fit the network.
#'
#' @return A data frame containing arcs and their absolute coefficients.
#' @export
getCoef <- function(dag, data) {
  fit_res <- bnlearn::bn.fit(dag, data)
  Efreq <- bnlearn::arcs(dag) %>%
    as.data.frame() %>%
    dplyr::mutate(freq = 0)
  for (i in 1:nrow(Efreq)) {
    Efreq[i, "freq"] <- abs(fit_res[[Efreq[i, "to"]]][["coefficients"]][[Efreq[
      i,
      "from"
    ]]])
  }
  return(Efreq)
}

#' Filter edges by bn coefficients
#'
#' @param dag A `bn` object.
#' @param data A data frame or matrix used to fit the network.
#' @param ctypes Character vector of node names.
#' @param threshold Minimum absolute coefficient required to retain an edge.
#'
#' @return A filtered `bn` object.
#' @export
edgeFilter <- function(dag, data, ctypes, threshold = .1) {
  return(
    dag %>%
      getCoef(data) %>%
      .[.[, "freq"] > threshold, 1:2] %>%
      df2bn(ctypes, plot = F)
  )
}

#' Parse a whitelist or blacklist
#'
#' @param edges A data frame or character vector of edges.
#'
#' @return A data frame with `from` and `to` columns, or `NULL`.
#' @keywords internal
parse_edge_list <- function(edges) {
  if (is.null(edges)) {
    return(NULL)
  }

  if (is.data.frame(edges)) {
    colnames_needed <- c("from", "to")

    if (!all(colnames_needed %in% names(edges))) {
      # Assume first two columns are from and to
      if (ncol(edges) < 2) {
        stop("Data frame must have at least two columns.")
      }
      edges <- edges[, 1:2]
      names(edges) <- colnames_needed
    }

    return(edges)
  } else if (is.character(edges)) {
    # Expecting strings like "A~B"
    split_edges <- strsplit(edges, "~")
    if (any(sapply(split_edges, length) != 2)) {
      stop(
        "Each string must contain exactly one '~' character separating 'from' and 'to'."
      )
    }
    from_to <- do.call(rbind, split_edges)
    return(data.frame(
      from = from_to[, 1],
      to = from_to[, 2],
      stringsAsFactors = FALSE
    ))
  } else {
    stop("Input must be either a data.frame or a character vector.")
  }
}
