# Simulate the continuous benchmark and record the sampled endpoints for each edge.
generateBayesianParams <- function(ref_net, intercept_coef = 5, parent_coef = 2, sd = 1) {
  node_names <- bnlearn::nodes(ref_net)
  out <- lapply(node_names, function(node) {
    parents <- bnlearn::parents(ref_net, node)
    coef <- c(
      as.integer(stats::runif(1) * 10 * intercept_coef) / 10,
      vapply(
        parents,
        function(x) as.integer(stats::runif(1) * 10 * parent_coef) / 10,
        numeric(1)
      )
    )
    names(coef) <- c("(Intercept)", parents)
    list(coef = coef, sd = as.integer(stats::runif(1) * 10 * sd) / 10)
  })
  names(out) <- node_names
  out
}

# The order of transitions determines which random draws each edge receives.
# Index dense transitions by child, then parent, to reproduce the seeded draws.
transition_edges <- function(id, network) {
    edges <- as.data.frame(bnlearn::arcs(network), stringsAsFactors = FALSE)
    edges <- edges[order(edges$to, edges$from, method = "radix"), , drop = FALSE]
    draw_order <- switch(id,
        Dense_3 = c(1, 3, 2),
        Dense_4 = c(1, 3, 5, 2, 4),
        Dense_5 = c(1, 2, 4, 6, 3, 5),
        Dense_6 = c(1, 3, 5, 7, 2, 4, 6, 8),
        Dense_7 = c(1, 2, 4, 8, 6, 10, 3, 7, 5, 9),
        Dense_8 = c(1, 2, 4, 6, 8, 10, 11, 3, 5, 7, 9),
        Dense_9 = c(1, 2, 4, 6, 8, 10, 11, 12, 3, 5, 7, 9),
        seq_len(nrow(edges))
    )
    stopifnot(setequal(draw_order, seq_len(nrow(edges))))
    edges[draw_order, , drop = FALSE]
}

gaussian_graph <- function(id, network, seed = 42L) {
    nodes <- bnlearn::nodes(network)
    edges <- transition_edges(id, network)
    stopifnot(bnlearn::acyclic(network))
    set.seed(seed)
    expressions <- lapply(seq_len(500L), function(i) {
        fitted <- bnlearn::custom.fit(network, dist = generateBayesianParams(network))
        as.matrix(bnlearn::rbn(fitted, n = 50L))
    })
    endpoints <- do.call(cbind, lapply(seq_len(50L), function(i) {
        t(vapply(expressions, function(x) x[i, nodes], numeric(length(nodes))))
    }))
    endpoint_labels <- rep(nodes, times = 50L)
    x <- endpoints
    labels <- endpoint_labels
    transitions <- vector("list", nrow(edges))
    span <- if (startsWith(id, "Dense_")) 1.1 else 1.2
    for (i in seq_len(nrow(edges))) {
        parent <- edges$from[i]
        child <- edges$to[i]
        a <- sample(which(endpoint_labels == parent), 100L, replace = TRUE)
        b <- sample(which(endpoint_labels == child), 100L, replace = TRUE)
        frac <- runif(100L, -(span - 1) / 2, 1 + (span - 1) / 2)
        columns <- ncol(x) + seq_along(frac)
        mixed <- vapply(seq_along(frac), function(j) {
            endpoints[, a[j]] * frac[j] + endpoints[, b[j]] * (1 - frac[j])
        }, numeric(500L))
        x <- cbind(x, mixed)
        labels <- c(labels, ifelse(frac > .5, parent, child))
        transitions[[i]] <- data.frame(column = columns, parent = parent, child = child,
                                       parent_cell = a, child_cell = b, parent_weight = frac)
    }
    dimnames(x) <- list(paste0("Gene-", seq_len(500L)), paste0("Cell_", seq_len(ncol(x))))
    tr <- if (length(transitions)) do.call(rbind, transitions) else
        data.frame(column = integer(), parent = character(), child = character(),
                   parent_cell = integer(), child_cell = integer(), parent_weight = double())
    route <- data.frame(source_site = colnames(x), state = labels, source = NA_character_,
                        target = labels, progress = 1, sampling = "endpoint")
    route$source[tr$column] <- tr$parent
    route$target[tr$column] <- tr$child
    route$progress[tr$column] <- 1 - tr$parent_weight
    route$sampling[tr$column] <- "transition"
    stopifnot(all(table(endpoint_labels) == 50L), nrow(tr) == 100L * nrow(edges))
    list(x = x, labels = labels, nodes = nodes, root = "A", reference = edges,
         transitions = tr, route = route)
}
