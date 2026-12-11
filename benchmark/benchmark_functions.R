# Generate the same Gaussian expression matrix and state labels as the
# simulation notebook. The additional disconnected controls have no edges.
generateSimulationData <- function(n_nodes, data_type, seed = 42L,
                                   simulation_dir = if (file.exists("benchmark/reference_edges.csv")) "benchmark" else ".") {
  families <- c(discrete = "Disconnected", disconnected = "Disconnected",
                sparse = "Sparse", tree = "Tree", dense = "Dense")
  stopifnot(length(n_nodes) == 1L, n_nodes %in% 3:9,
            length(data_type) == 1L, data_type %in% names(families))
  id <- paste(families[[data_type]], n_nodes, sep = "_")
  reference <- utils::read.csv(file.path(simulation_dir, "reference_edges.csv"))
  edges <- reference[reference$id == id, c("from", "to"), drop = FALSE]
  if (!nrow(edges) && families[[data_type]] != "Disconnected") stop("Missing reference for ", id)
  source(file.path(simulation_dir, "gaussian.R"), local = TRUE)
  sim <- gaussian_graph(id, edges, seed = seed)
  ref <- bnlearn::empty.graph(sim$nodes)
  if (nrow(edges)) bnlearn::arcs(ref) <- as.matrix(edges)

  # Signed continuous expression is already on the analysis scale.
  assay <- SeuratObject::CreateAssayObject(data = sim$x)
  seu <- SeuratObject::CreateSeuratObject(
    counts = assay, meta.data = data.frame(celltype = sim$labels, row.names = colnames(sim$x))
  )
  list(Seurat_obj = seu, ref_net = ref)
}

buildCausFateNet <- function(dag_smpl, node_names, freq_cutoff = NULL, mem) {
  votes <- causfate::combineDAGsmpl(dag_smpl, ncores = 1, model_averaging = "joint")
  if (!is.null(freq_cutoff)) votes <- votes[votes$freq > freq_cutoff, , drop = FALSE]
  kept <- causfate::local_pruning(votes, mem = mem)
  causfate::df2bn(kept, node_names = node_names, plot = FALSE)
}

fitSimulationGraph <- function(sim, cache_dir, id, root, seed, overwrite, ugMethod) {
  seu <- sim$Seurat_obj
  x <- SeuratObject::LayerData(seu, assay = "RNA", layer = "data")
  mem <- causfate::gem2mem(x, seu$celltype, "mean")
  settings <- list(root = root, seed = seed, ugMethod = ugMethod, N_smpl = 10L,
                   resampling_fraction = 1, n_features = NULL, params = NULL,
                   dagMethod = "hc", ncores = 1L, mode = "single_cell")
  root_tag <- if (is.null(root)) "root-free" else paste0("root-", root)
  cache_dir <- file.path(cache_dir, paste0("v", utils::packageVersion("causfate")),
                         ugMethod, root_tag, paste0("seed-", seed))
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_file <- file.path(cache_dir, paste0(id, ".rds"))
  if (file.exists(cache_file) && !overwrite) {
    candidates <- readRDS(cache_file)
  } else {
    candidates <- do.call(causfate::BNLearning, c(list(dat = seu), settings))
    tmp <- tempfile(tmpdir = cache_dir)
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(candidates, tmp)
    if (!file.rename(tmp, cache_file)) stop("Could not store candidate graphs in ", cache_file)
  }
  raw <- buildCausFateNet(candidates, bnlearn::nodes(sim$ref_net), mem = mem)
  dag <- causfate::trimDAG(mem, raw, n_threshold = 2L, beta_threshold = 0.3, plot = FALSE)
  list(dag = dag, mem = mem, settings = settings, candidates = cache_file)
}

benchmarkNets <- function(
    mem,
    root = NULL,
    methods = c("mmhc", "rsmax2", "h2pc"),
    seed = 42
) {
  blacklist <- if (is.null(root)) {
    NULL
  } else {
    data.frame(
      from = setdiff(colnames(mem), root),
      to = root,
      stringsAsFactors = FALSE
    )
  }
  
  out <- lapply(methods, function(method) {
    set.seed(seed)
    getExportedValue("bnlearn", method)(
      mem,
      blacklist = blacklist
    )
  })
  
  names(out) <- methods
  out
}

configureTetrad <- function(
    java_home = Sys.getenv("JAVA_HOME", unset = ""),
    heap = "2g"
) {
  if (nzchar(java_home)) {
    java_home <- normalizePath(
      path.expand(java_home),
      mustWork = TRUE
    )
    
    Sys.setenv(
      JAVA_HOME = java_home,
      PATH = paste(
        file.path(java_home, "bin"),
        Sys.getenv("PATH"),
        sep = .Platform$path.sep
      )
    )
  }
  
  for (pkg in c("causalDisco", "caugi", "rJava")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required.")
    }
  }
  
  status <- causalDisco::verify_tetrad()
  
  if (!isTRUE(status$installed)) {
    stop(
      "Tetrad is not installed. ",
      "Run causalDisco::install_tetrad() first."
    )
  }
  
  if (!isTRUE(status$java_ok)) {
    stop(
      "Java JDK 21 or later is required. Detected: ",
      status$java_version
    )
  }
  
  tetrad_dir <- Sys.getenv(
    "TETRAD_DIR",
    unset = ""
  )
  
  if (!nzchar(tetrad_dir)) {
    tetrad_dir <- getOption(
      "causalDisco.tetrad_cache",
      ""
    )
  }
  
  jars <- if (
    nzchar(tetrad_dir) &&
    dir.exists(tetrad_dir)
  ) {
    list.files(
      tetrad_dir,
      pattern = "^tetrad.*\\.jar$",
      full.names = TRUE,
      ignore.case = TRUE
    )
  } else {
    character()
  }
  
  if (!length(jars)) {
    stop(
      "Cannot locate the Tetrad JAR. ",
      "Run causalDisco::install_tetrad() first."
    )
  }
  
  jars <- normalizePath(
    jars,
    mustWork = TRUE
  )
  
  if (!rJava::.jniInitialized) {
    rJava::.jinit(
      parameters = paste0("-Xmx", heap),
      classpath = jars
    )
  } else {
    current <- normalizePath(
      rJava::.jclassPath(),
      mustWork = FALSE
    )
    
    for (jar in setdiff(jars, current)) {
      rJava::.jaddClassPath(jar)
    }
  }
  
  rJava::.jfindClass(
    "edu/cmu/tetrad/data/Knowledge"
  )
  
  invisible(status)
}

pcalgAmatToBnlearn <- function(amat) {
  amat <- as.matrix(amat)
  labels <- colnames(amat)
  
  if (is.null(labels)) {
    stop("amat must contain column names.")
  }
  
  net <- bnlearn::empty.graph(labels)
  
  if (length(labels) < 2) {
    return(net)
  }
  
  for (i in seq_len(length(labels) - 1L)) {
    for (j in seq.int(i + 1L, length(labels))) {
      if (
        amat[i, j] == 0 &&
        amat[j, i] == 1
      ) {
        net <- bnlearn::set.arc(
          net,
          labels[i],
          labels[j],
          check.cycles = FALSE
        )
      }
      
      if (
        amat[i, j] == 1 &&
        amat[j, i] == 0
      ) {
        net <- bnlearn::set.arc(
          net,
          labels[j],
          labels[i],
          check.cycles = FALSE
        )
      }
      
      if (
        amat[i, j] == 1 &&
        amat[j, i] == 1
      ) {
        net <- bnlearn::set.edge(
          net,
          labels[i],
          labels[j],
          check.cycles = FALSE
        )
      }
    }
  }
  
  net
}

.validateBenchmarkMatrix <- function(mem, root = NULL) {
  X <- as.data.frame(mem)
  X[] <- lapply(X, as.numeric)
  
  if (nrow(X) < 2 || ncol(X) < 2) {
    stop(
      "mem must contain at least two observations ",
      "and two nodes."
    )
  }
  
  if (
    is.null(colnames(X)) ||
    anyDuplicated(colnames(X))
  ) {
    stop("mem must have unique node names.")
  }
  
  if (
    anyNA(X) ||
    any(!is.finite(as.matrix(X)))
  ) {
    stop("mem contains NA, NaN, or infinite values.")
  }
  
  zero_var <- vapply(
    X,
    stats::sd,
    numeric(1)
  ) == 0
  
  if (any(zero_var)) {
    stop(
      "Zero-variance nodes: ",
      paste(
        colnames(X)[zero_var],
        collapse = ", "
      )
    )
  }
  
  if (
    !is.null(root) &&
    !root %in% colnames(X)
  ) {
    stop(
      "root is not present in mem: ",
      root
    )
  }
  
  X
}

# A raw estimated PDAG may not admit a consistent DAG extension. This means
# its remaining edges cannot be oriented while preserving the skeleton,
# existing directions and v-structures without cycles; it is not a plotting
# failure and is not caused merely by the presence of undirected edges.
# Do not invent directions or remove edges to force an extension.
pcExtensionOrRaw <- function(pc_cpdag) {
  extension_error <- NULL
  result <- tryCatch(bnlearn::cextend(pc_cpdag), error = function(e) {
    extension_error <<- conditionMessage(e)
    NULL
  })
  if (is.null(result)) {
    result <- pc_cpdag
    attr(result, "pc_output_type") <- "raw_fallback"
    attr(result, "pc_extension_error") <- extension_error
    warning("PC-stable: using raw output because DAG extension failed: ",
            extension_error, call. = FALSE)
  } else {
    attr(result, "pc_output_type") <- "dag_extension"
  }
  result
}

benchmarkPCFGES <- function(
    mem,
    root = "A",
    alpha = 0.05,
    ges_lambda = NULL,
    num_cores = 1,
    verbose = FALSE,
    continue_on_error = TRUE
) {
  X <- .validateBenchmarkMatrix(
    mem,
    root
  )
  
  labels <- colnames(X)
  
  # causalDisco 1.2.1 defaults to a SEM-BIC penalty discount of 2.
  # Explicit lambda values keep their original BIC parameterization.
  penalty_discount <- if (is.null(ges_lambda)) 2 else 2 * ges_lambda / log(nrow(X))
  
  blacklist <- if (is.null(root)) {
    NULL
  } else {
    data.frame(
      from = setdiff(labels, root),
      to = root,
      stringsAsFactors = FALSE
    )
  }
  
  cluster <- if (num_cores > 1) {
    parallel::makeCluster(num_cores)
  } else {
    NULL
  }
  
  if (!is.null(cluster)) {
    on.exit(
      parallel::stopCluster(cluster),
      add = TRUE
    )
  }
  
  pc_error <- NULL
  pc_cpdag <- NULL
  
  pc <- tryCatch(
    {
      pc_cpdag <- bnlearn::pc.stable(
        X,
        cluster = cluster,
        blacklist = blacklist,
        test = "zf",
        alpha = alpha,
        max.sx = NULL,
        debug = verbose,
        undirected = FALSE
      )
      
      # A raw partially directed graph keeps both directional records for
      # each unresolved pair when no consistent extension exists.
      dag <- pcExtensionOrRaw(pc_cpdag)
      
      if (
        !is.null(root) &&
        any(bnlearn::arcs(dag)[, "to"] == root)
      ) {
        stop(
          "PC-stable violated the root constraint."
        )
      }
      
      dag
    },
    error = function(e) {
      pc_error <<- e
      
      if (!continue_on_error) {
        stop(e)
      }
      
      NULL
    }
  )
  
  ges_error <- NULL
  ges_cpdag <- NULL
  
  ges <- tryCatch(
    {
      knowledge <- causalDisco::knowledge() |>
        causalDisco::add_vars(labels)

      if (!is.null(root)) {
        knowledge <- knowledge |>
          causalDisco::add_exogenous(
            tidyselect::all_of(root)
          )
      }

      method <- causalDisco::ges(
        engine = "tetrad",
        score = "sem_bic",
        penalty_discount = penalty_discount,
        symmetric_first_step = FALSE,
        max_degree = -1,
        parallelized = num_cores > 1,
        faithfulness_assumed = FALSE
      )
      
      fit <- causalDisco::disco(
        data = X,
        method = method,
        knowledge = knowledge
      )
      
      amat <- t(
        caugi::as_adjacency(
          fit$caugi
        )
      )
      
      storage.mode(amat) <- "integer"
      dimnames(amat) <- list(
        labels,
        labels
      )
      
      ges_cpdag <- pcalgAmatToBnlearn(
        amat
      )
      
      dag <- bnlearn::cextend(
        ges_cpdag
      )
      
      if (
        !is.null(root) &&
        any(bnlearn::arcs(dag)[, "to"] == root)
      ) {
        stop(
          "FGES violated the root constraint."
        )
      }
      
      dag
    },
    error = function(e) {
      ges_error <<- e
      
      if (!continue_on_error) {
        stop(e)
      }
      
      NULL
    }
  )
  
  out <- list(
    pc_stable = pc,
    ges = ges
  )
  
  attr(out, "status") <- c(
    pc_stable = if (is.null(pc)) "failed" else attr(pc, "pc_output_type"),
    ges = if (is.null(ges)) "failed" else "completed"
  )
  
  attr(out, "errors") <- list(
    pc_stable = if (is.null(pc_error)) {
      NULL
    } else {
      conditionMessage(pc_error)
    },
    ges = if (is.null(ges_error)) {
      NULL
    } else {
      conditionMessage(ges_error)
    }
  )
  
  attr(out, "cpdag") <- list(
    pc_stable = pc_cpdag,
    ges = ges_cpdag
  )
  attr(out, "pc_extension_error") <- attr(pc, "pc_extension_error")
  
  out
}

configureGradientBenchmark <- function(
    python,
    script_dir
) {
  if (!nzchar(python)) {
    stop(
      "Set CAUSFATE_GRADIENT_PYTHON to the ",
      "gradient environment's Python executable."
    )
  }
  
  # Keep the executable inside its virtual environment. Resolving a venv's
  # python symlink to the base interpreter drops its site-packages.
  python <- path.expand(python)
  if (!file.exists(python) && !grepl("[/\\\\]", python)) python <- Sys.which(python)
  if (!length(python) || !nzchar(python) || file.access(python, 1L) != 0L) {
    stop("Python executable not found: ", python)
  }
  python <- file.path(normalizePath(dirname(python), mustWork = TRUE), basename(python))

  script_dir <- normalizePath(
    path.expand(script_dir),
    mustWork = TRUE
  )
  
  Sys.setenv(
    CAUSFATE_GRADIENT_PYTHON = python,
    CAUSFATE_GRADIENT_SCRIPT_DIR = script_dir,
    PYTHONNOUSERSITE = "1",
    PYTHONPATH = "",
    OMP_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    CUDA_VISIBLE_DEVICES = ""
  )
  
  list(
    python = python,
    script_dir = script_dir
  )
}

defaultGradientConfig <- function() {
  list(
    threshold = 0.3,
    notears = list(
      lambda1 = 0.1,
      loss_type = "l2",
      max_iter = 100,
      h_tol = 1e-8,
      rho_max = 1e16,
      standardize = TRUE
    ),
    golem = list(
      mode = "two-stage",
      lambda1_ev = 0.02,
      lambda1_nv = 0.002,
      lambda2 = 5,
      learning_rate = 1e-3,
      num_iter_ev = 20000,
      num_iter_nv = 20000,
      checkpoint_iter = 5000,
      device = "cpu",
      standardize = TRUE
    ),
    dag_gnn = list(
      encoder_type = "mlp",
      decoder_type = "mlp",
      encoder_hidden = 64,
      decoder_hidden = 64,
      epochs = 300,
      k_max_iter = 100,
      batch_size = 100,
      lr = 3e-3,
      lr_decay = 200,
      gamma = 1,
      tau_a = 0,
      h_tolerance = 1e-8,
      device = "cpu",
      device_id = "0",
      standardize = TRUE
    )
  )
}

.readGradientMatrix <- function(
    file,
    labels,
    binary = FALSE
) {
  if (!file.exists(file)) {
    stop(
      "Expected Python output was not created: ",
      file
    )
  }
  
  x <- as.matrix(
    utils::read.csv(
      file,
      row.names = 1,
      check.names = FALSE
    )
  )
  
  storage.mode(x) <- "double"
  
  if (
    !setequal(rownames(x), labels) ||
    !setequal(colnames(x), labels)
  ) {
    stop(
      "Python output nodes do not match mem."
    )
  }
  
  x <- x[
    labels,
    labels,
    drop = FALSE
  ]
  
  if (binary) {
    x <- 1L * (x != 0)
  }
  
  x
}

.adjacencyToBnlearnDag <- function(
    adjacency,
    root = NULL
) {
  adjacency <- 1L * (
    as.matrix(adjacency) != 0
  )
  
  diag(adjacency) <- 0L
  labels <- colnames(adjacency)
  
  if (
    is.null(labels) ||
    !identical(
      rownames(adjacency),
      labels
    )
  ) {
    stop(
      "adjacency must have matching row ",
      "and column names."
    )
  }
  
  if (
    !is.null(root) &&
    any(adjacency[, root] != 0)
  ) {
    stop(
      "Gradient method violated ",
      "the root constraint."
    )
  }
  
  dag <- bnlearn::empty.graph(
    labels
  )
  
  idx <- which(
    adjacency != 0,
    arr.ind = TRUE
  )
  
  if (nrow(idx) > 0) {
    for (i in seq_len(nrow(idx))) {
      dag <- bnlearn::set.arc(
        dag,
        rownames(adjacency)[idx[i, 1]],
        colnames(adjacency)[idx[i, 2]],
        check.cycles = TRUE
      )
    }
  }
  
  dag
}

.gradientArgs <- function(
    method,
    cfg,
    threshold,
    seed
) {
  switch(
    method,
    notears = c(
      "--lambda1", cfg$lambda1,
      "--loss-type", cfg$loss_type,
      "--max-iter", cfg$max_iter,
      "--h-tol", cfg$h_tol,
      "--rho-max", cfg$rho_max,
      "--threshold", threshold
    ),
    golem = c(
      "--mode", cfg$mode,
      "--lambda1-ev", cfg$lambda1_ev,
      "--lambda1-nv", cfg$lambda1_nv,
      "--lambda2", cfg$lambda2,
      "--learning-rate", cfg$learning_rate,
      "--num-iter-ev", cfg$num_iter_ev,
      "--num-iter-nv", cfg$num_iter_nv,
      "--checkpoint-iter", cfg$checkpoint_iter,
      "--threshold", threshold,
      "--seed", seed,
      "--device", cfg$device
    ),
    dag_gnn = c(
      "--encoder-type", cfg$encoder_type,
      "--decoder-type", cfg$decoder_type,
      "--encoder-hidden", cfg$encoder_hidden,
      "--decoder-hidden", cfg$decoder_hidden,
      "--epochs", cfg$epochs,
      "--k-max-iter", cfg$k_max_iter,
      "--batch-size", cfg$batch_size,
      "--lr", cfg$lr,
      "--lr-decay", cfg$lr_decay,
      "--gamma", cfg$gamma,
      "--tau-a", cfg$tau_a,
      "--h-tolerance", cfg$h_tolerance,
      "--threshold", threshold,
      "--seed", seed,
      "--device", cfg$device,
      "--device-id", cfg$device_id
    )
  ) |>
    as.character()
}

.runGradientMethod <- function(
    mem,
    method,
    root,
    threshold,
    seed,
    cfg,
    python,
    script_dir,
    output_dir,
    verbose = TRUE
) {
  X <- .validateBenchmarkMatrix(
    mem,
    root
  )
  
  script <- c(
    notears = "notears_root.py",
    golem = "golem_root.py",
    dag_gnn = "dag_gnn_root.py"
  )[[method]]
  
  script_file <- normalizePath(
    file.path(
      script_dir,
      script
    ),
    mustWork = TRUE
  )
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  input_file <- file.path(
    output_dir,
    "mem.csv"
  )
  
  utils::write.csv(
    X,
    input_file,
    row.names = FALSE,
    quote = FALSE
  )
  
  args <- c(
    shQuote(script_file),
    "--input",
    shQuote(input_file),
    "--output-dir",
    shQuote(output_dir),
    "--root",
    shQuote(if (is.null(root)) "none" else root),
    .gradientArgs(
      method,
      cfg,
      threshold,
      seed
    )
  )
  
  if (!isTRUE(cfg$standardize)) {
    args <- c(
      args,
      "--no-standardize"
    )
  }
  
  log <- system2(
    python,
    args = args,
    stdout = TRUE,
    stderr = TRUE
  )
  
  status <- attr(
    log,
    "status"
  )
  
  if (
    !is.null(status) &&
    status != 0L
  ) {
    stop(
      toupper(method),
      " failed:\n",
      paste(
        tail(log, 100),
        collapse = "\n"
      )
    )
  }
  
  binary <- .readGradientMatrix(
    file.path(
      output_dir,
      paste0(
        method,
        "_binary.csv"
      )
    ),
    colnames(X),
    binary = TRUE
  )
  
  if (verbose) {
    message(
      "  ",
      toupper(
        gsub(
          "_",
          "-",
          method
        )
      ),
      ": ",
      sum(binary),
      " arcs"
    )
  }
  
  .adjacencyToBnlearnDag(
    binary,
    root
  )
}

benchmarkGradientNets <- function(
    mem,
    root = "A",
    seed = 42,
    config = defaultGradientConfig(),
    python,
    script_dir,
    output_dir,
    verbose = TRUE
) {
  methods <- c(
    "notears",
    "golem",
    "dag_gnn"
  )
  
  out <- lapply(methods, function(method) {
    .runGradientMethod(
      mem = mem,
      method = method,
      root = root,
      threshold = config$threshold,
      seed = seed,
      cfg = config[[method]],
      python = python,
      script_dir = script_dir,
      output_dir = file.path(
        output_dir,
        method
      ),
      verbose = verbose
    )
  })
  
  names(out) <- methods
  out
}

colorEdges <- function(
    net,
    ref,
    node_col,
    main = ""
) {
  node_col <- node_col[
    bnlearn::nodes(net)
  ]
  
  node_col[is.na(node_col)] <- "#D9D9D9"
  
  if (bnlearn::narcs(net) == 0) {
    g <- igraph::make_empty_graph(
      n = length(
        bnlearn::nodes(net)
      ),
      directed = TRUE
    )
    
    igraph::V(g)$name <- bnlearn::nodes(net)
    
    plot(
      g,
      layout = igraph::layout_in_circle(g),
      vertex.color = node_col[igraph::V(g)$name],
      vertex.label = igraph::V(g)$name,
      vertex.size = 35,
      vertex.frame.color = "black",
      edge.arrow.size = 0.5,
      main = main
    )
    
    return(
      invisible(NULL)
    )
  }
  
  ref_arcs <- as.data.frame(
    bnlearn::arcs(ref)
  )
  
  ref_names <- paste0(
    ref_arcs$from,
    "~",
    ref_arcs$to
  )
  
  dist <- igraph::distances(
    bnlearn::as.igraph(ref),
    mode = "out"
  )
  
  learned <- as.data.frame(
    bnlearn::arcs(net)
  )
  
  learned_names <- paste0(
    learned$from,
    "~",
    learned$to
  )
  
  learned_dist <- dist[
    cbind(
      match(
        learned$from,
        rownames(dist)
      ),
      match(
        learned$to,
        colnames(dist)
      )
    )
  ]
  
  edge_col <- ifelse(
    learned_names %in% ref_names,
    "black",
    ifelse(
      is.finite(learned_dist),
      "#C9C9C9",
      "red"
    )
  )
  
  names(edge_col) <- learned_names
  
  graph <- bnlearn::graphviz.plot(
    net,
    shape = "circle",
    render = FALSE,
    main = main
  )
  
  graph::edgeRenderInfo(graph) <- list(
    col = edge_col
  )
  
  graph::nodeRenderInfo(graph) <- list(
    fill = node_col,
    label = setNames(names(node_col), names(node_col))
  )
  
  Rgraphviz::renderGraph(
    graph
  )
}

benchmarkSimulationDataset <- function(
    n_nodes,
    data_type,
    cache_dir,
    gradient_output_dir,
    python,
    script_dir,
    root = "A",
    seed = 42,
    overwrite = FALSE,
    gradient_config = defaultGradientConfig(),
    ugMethod = c("slopcor", "cmi2ni"),
    simulation_dir = if (file.exists("benchmark/reference_edges.csv")) "benchmark" else "."
) {
  ugMethod <- match.arg(ugMethod)
  dataset <- paste(n_nodes, data_type, sep = "_")
  sim <- generateSimulationData(n_nodes, data_type, seed, simulation_dir)
  fitted <- fitSimulationGraph(sim, cache_dir, dataset, root, seed, overwrite, ugMethod)
  ref <- sim$ref_net
  mem <- fitted$mem

  classical <- benchmarkNets(
    mem,
    root,
    seed = seed
  )
  
  pc_fges <- benchmarkPCFGES(
    mem,
    root,
    num_cores = 1,
    verbose = FALSE,
    continue_on_error = TRUE
  )
  
  gradient <- benchmarkGradientNets(
    mem = mem,
    root = root,
    seed = seed,
    config = gradient_config,
    python = python,
    script_dir = script_dir,
    output_dir = file.path(
      gradient_output_dir,
      dataset
    ),
    verbose = TRUE
  )
  
  result <- list(
    ref = ref,
    CausFate = fitted$dag,
    mmhc = classical$mmhc,
    rsmax2 = classical$rsmax2,
    h2pc = classical$h2pc,
    pc_stable = pc_fges$pc_stable,
    ges = pc_fges$ges,
    notears = gradient$notears,
    golem = gradient$golem,
    dag_gnn = gradient$dag_gnn
  )
  
  attr(result, "tetrad_status") <- attr(
    pc_fges,
    "status"
  )
  
  attr(result, "tetrad_errors") <- attr(
    pc_fges,
    "errors"
  )
  
  attr(result, "tetrad_cpdag") <- attr(
    pc_fges,
    "cpdag"
  )
  
  result
}

plotBenchmarkStructures <- function(
    result,
    file,
    dataset,
    method_labels,
    node_col
) {
  grDevices::pdf(
    file,
    width = 7,
    height = 6,
    onefile = TRUE
  )
  
  on.exit(
    grDevices::dev.off(),
    add = TRUE
  )
  
  for (id in names(method_labels)) {
    net <- result[[id]]
    
    if (!inherits(net, "bn")) {
      next
    }
    
    colorEdges(
      net = net,
      ref = result$ref,
      node_col = node_col,
      main = paste(
        dataset,
        method_labels[[id]],
        sep = " - "
      )
    )
  }
  
  invisible(NULL)
}
