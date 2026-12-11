#' Plot branch weights
#'
#' @param brweight A list containing branch and weight information.
#' @param title Optional character string used as the plot title.
#' @param font_size Numeric font size.
#'
#' @return The plotted graph, invisibly.
#' @export
plot_brweight <- function(brweight, title = NULL, font_size = 40) {
  gp <- graph::ftM2graphNEL(as.matrix(brweight$branch))
  eAttrs <- list()
  nAttrs <- list()
  attrs <- list()
  eAttrs$label <- brweight$weight
  labels <- graph::nodes(gp)
  fsize <- rep(font_size, length(labels))
  names(fsize) <- labels
  nAttrs$fontsize <- fsize
  nAttrs$fillcolor <- c("HSC" = "grey")
  attrs$edge$fontsize <- font_size
  # attrs$edge$fontcolor <- 'red'
  Rgraphviz::plot(gp, edgeAttrs = eAttrs, nodeAttrs = nAttrs, attrs = attrs, main = title)
}

#' Plot a directed acyclic graph
#'
#' @param DAG A data frame containing `from`, `to`, and optionally `freq`
#'   columns.
#' @param weight Logical; whether to display edge weights.
#' @param ... Additional arguments passed to `plot()`.
#'
#' @return The plotted graph, invisibly.
#' @export
dagPlot <- function(DAG, weight = FALSE, ...) {
  gp <- DAG[, c("from", "to")] %>%
    as.matrix() %>%
    graph::ftM2graphNEL(., edgemode = "directed")
  eAttrs <- list()
  if (isTRUE(weight)) {
    eAttrs$lwd <- DAG$freq
    names(eAttrs$lwd) <- rownames(DAG)
  }
  Rgraphviz::plot(gp, edgeAttrs = eAttrs, ...)
}

#' Plot an undirected graph
#'
#' @param ug A data frame containing `node1`, `node2`, and optionally `strength`
#'   columns.
#' @param weight Logical; whether to display edge weights.
#' @param ... Additional arguments passed to `plot()`.
#'
#' @param nodes Optional names of all states, including isolated states.
#' @return The plotted graph, invisibly.
#' @export
ugPlot <- function(ug, weight = FALSE, ..., nodes = NULL) {
  gp <- ug[, c("node1", "node2")] %>%
    as.matrix() %>%
    graph::ftM2graphNEL(., V = nodes, edgemode = "undirected")
  eAttrs <- list()
  if (isTRUE(weight)) {
    ug <- ug %>%
      dplyr::mutate(
        edge1 = paste0(ug$node1, "~", ug$node2),
        edge2 = paste0(ug$node2, "~", ug$node1)
      )
    edge <- alter(
      paste0(ug$node1, "~", ug$node2),
      paste0(ug$node2, "~", ug$node1)
    )
    rownames(ug) <- edge[edge %in% graph::edgeNames(gp)]
    eAttrs$lwd <- ug[graph::edgeNames(gp), "strength"]
    names(eAttrs$lwd) <- graph::edgeNames(gp)
  }
  Rgraphviz::plot(gp, edgeAttrs = eAttrs, ...)
}

#' Plot cell-state networks
#'
#' Rgraphviz supplies node positions and edge curves for each reference.
#' Inferred networks share these positions and route their own edges around
#' nodes and overlapping lines. Black edges match direct reference edges,
#' grey edges follow indirect paths and red edges have no directed path.
#' Without a reference, Rgraphviz lays out each network independently and
#' all edges are dark. Undirected links have no arrowhead.
#'
#' @param net A bnlearn network, a named list of networks by method, or a
#'   named list of such comparisons by dataset.
#' @param ref Optional reference network with the same states. For multiple
#'   datasets, supply a named list of reference networks or edge tables with
#'   columns from and to.
#' @param main Title for a single inferred network.
#' @param node_col Named vector of node colours.
#' @param fontsize Maximum label size in points.
#' @param node_size Graphviz node diameter in inches. Defaults to 0.8 for a single dataset and the Graphviz default for a grid.
#' @param sep Graphviz spacing between nodes in inches. Defaults to 0.45 for a single dataset and the Graphviz default for a grid.
#' @param methods Method names in display order.
#' @param graphs Dataset names in display order.
#' @param node_labels Draw state names. Defaults to on for a single dataset.
#' @param show_ref Include a panel for the reference when supplied.
#' @param node_layout Optional reference coordinates with columns node, x, y,
#'   radius and fill. Include a graph column for multiple datasets. With
#'   custom coordinates, all edges are routed at the supplied positions.
#' @return A list of node positions and colours in panel order, invisibly.
#' @examples
#' ref <- bnlearn::model2network("[A][B|A][C|B]")
#' fit <- bnlearn::model2network("[A][B|A][C|A]")
#' plotGraph(fit, ref)
#' plotGraph(fit)
#' @export
plotGraph <- function(net, ref = NULL, main = NULL, node_col = NULL,
                    fontsize = 12, node_size = NULL, sep = NULL,
                    methods = NULL, graphs = NULL, node_labels = NULL,
                    show_ref = !is.null(ref), node_layout = NULL) {
  if (inherits(net, "bn")) net <- stats::setNames(list(net), if (is.null(main)) "Inferred" else main)
  if (!is.list(net) || !length(net)) stop("Supply at least one network.")
  grid <- !inherits(net[[1L]], "bn")
  if (!grid) {
    if (is.null(node_size)) node_size <- 0.8
    if (is.null(sep)) sep <- 0.45
    net <- list(dataset = net)
    if (!is.null(ref)) ref <- list(dataset = ref)
  }
  check_names <- function(x, choices) {
    if (!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(x)) ||
        anyDuplicated(x) || !all(x %in% choices)) {
      stop("Supply distinct dataset and method names present in the inputs.")
    }
  }
  if (is.null(graphs)) graphs <- names(net)
  check_names(graphs, names(net))
  if (!is.null(ref)) check_names(graphs, names(ref))
  if (is.null(methods)) methods <- names(net[[graphs[1L]]])
  if (is.null(node_labels)) node_labels <- !grid
  if (is.null(ref) && show_ref) stop("Supply a reference to show its panel.")
  if (!is.null(node_layout)) {
    fields <- c("node", "x", "y", "radius", "fill", if (grid) "graph")
    if (is.null(ref) || !all(fields %in% names(node_layout))) {
      stop("Supply a reference and a node layout with columns: ", paste(fields, collapse = ", "))
    }
  }
  labels <- c(if (show_ref) "Reference", methods)
  panels <- lapply(graphs, function(id) {
    fits <- net[[id]]
    check_names(methods, names(fits))
    fits <- fits[methods]
    if (!all(vapply(fits, inherits, logical(1), "bn"))) stop("Expected bnlearn networks.")
    states <- bnlearn::nodes(fits[[1L]])
    edges <- lapply(fits, bnlearn::arcs)
    direct <- reach <- NULL
    if (!is.null(ref)) {
      truth <- ref[[id]]
      if (!inherits(truth, "bn")) {
        tab <- as.matrix(truth[, c("from", "to"), drop = FALSE])
        truth <- bnlearn::empty.graph(states)
        if (nrow(tab)) bnlearn::arcs(truth) <- tab
      }
      states <- bnlearn::nodes(truth)
      if (!all(vapply(fits, function(fit) setequal(bnlearn::nodes(fit), states), logical(1)))) {
        stop("The reference and inferred networks must contain the same states.")
      }
      dist <- igraph::distances(bnlearn::as.igraph(truth), mode = "out")
      direct <- dist == 1
      reach <- is.finite(dist)
      if (show_ref) edges <- c(list(bnlearn::arcs(truth)), edges)
      if (is.null(node_layout)) {
        layout <- network_layout(truth, node_size, sep, grid)
      } else {
        nodes <- if (grid) node_layout[node_layout$graph == id, , drop = FALSE] else node_layout
        if (anyDuplicated(nodes$node) || !setequal(nodes$node, states)) {
          stop("The layout must contain one row per reference state for ", id, ".")
        }
        layout <- list(nodes = nodes)
      }
      coords <- rep(list(list(nodes = layout$nodes)), length(edges))
      if (show_ref) coords[[1L]] <- layout
    } else {
      coords <- lapply(fits, network_layout, node_size = node_size, sep = sep, grid = grid)
    }
    list(edges = edges, coords = coords, direct = direct, reach = reach)
  })

  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  n <- length(labels)
  if (grid) {
    graphics::par(mfrow = c(n, length(graphs)), mar = c(.2, .3, .4, .3),
                  oma = c(.2, 4.6, 1.5, .2), xaxs = "i", yaxs = "i", cex = 1)
  } else {
    if (n > 1L) graphics::par(mfrow = if (n <= 3L) c(1L, n) else grDevices::n2mfrow(n))
    graphics::par(mar = c(.3, .4, 2.2, .4), xaxs = "i", yaxs = "i", cex = 1)
  }
  positions <- list()
  for (i in seq_len(n)) for (j in seq_along(graphs)) {
    item <- panels[[j]]
    layout <- item$coords[[i]]
    nodes <- layout$nodes
    if (!is.null(node_col)) nodes$fill <- unname(node_col[nodes$node])
    nodes$fill[is.na(nodes$fill)] <- "#E5E8EB"
    positions[[length(positions) + 1L]] <- nodes
    network_panel(item$edges[[i]], nodes, item$direct, item$reach, node_labels, grid, fontsize,
                  layout$splines)
    if (grid) {
      if (i == 1L) graphics::mtext(sub("_", " ", graphs[j]), side = 3, line = .15, cex = .95)
      if (j == 1L) graphics::mtext(labels[i], side = 2, las = 1, line = .2,
                                   cex = .82, adj = 1, padj = .5)
    } else if (n > 1L || !is.null(main)) {
      graphics::mtext(labels[i], side = 3, line = .4, cex = 1.15, font = 2)
    }
  }
  invisible(positions)
}

network_layout <- function(net, node_size, sep, grid = FALSE) {
  g <- bnlearn::as.graphNEL(net)
  states <- graph::nodes(g)
  named <- function(x) stats::setNames(rep(x, length(states)), states)
  nodes <- list(shape = named("circle"))
  if (!is.null(node_size)) {
    nodes$fixedsize <- named(TRUE)
    nodes$width <- nodes$height <- named(as.character(node_size))
  }
  attrs <- list(graph = list(size = if (grid) "6,6" else "2.8,3.0", ratio = "fill"))
  if (!is.null(sep)) attrs$graph$ranksep <- attrs$graph$nodesep <- as.character(sep)
  layout <- Rgraphviz::layoutGraph(g, layoutType = "dot", attrs = attrs, nodeAttrs = nodes)
  xy <- graph::nodeRenderInfo(layout)
  nodes <- data.frame(node = states, x = xy$nodeX[states], y = -xy$nodeY[states],
                      radius = xy$rWidth[states], fill = "#E5E8EB", row.names = NULL)
  list(nodes = nodes, splines = graph::edgeRenderInfo(layout)$splines)
}

network_panel <- function(edges, nodes, direct, reach, node_labels, grid, fontsize, splines) {
    # Convert six-inch Graphviz layouts to the same drawing scale as single panels.
    scale <- if (grid) .48 else 1
    nodes[c("x", "y", "radius")] <- nodes[c("x", "y", "radius")] * scale
    pos <- stats::setNames(complex(real = nodes$x, imaginary = nodes$y), nodes$node)
    radius <- stats::setNames(nodes$radius, nodes$node)
    graphics::plot.new()
    pad <- max(radius) + 21
    graphics::plot.window(range(nodes$x) + c(-pad, pad),
                          rev(range(nodes$y) + c(-pad, pad)), asp = 1)
    from <- edges[, "from"]
    to <- edges[, "to"]
    reciprocal <- paste(to, from) %in% paste(from, to)
    keep <- which(!reciprocal | from < to)
    keep <- keep[order(reciprocal[keep], Mod(pos[from[keep]] - pos[to[keep]]),
                       from[keep], to[keep])]
    paths <- list()
    t <- seq(0, 1, length.out = 41)
    for (j in keep) {
        a <- from[j]
        b <- to[j]
        cat <- if (is.null(direct) || direct[a, b] || (reciprocal[j] && direct[b, a])) 1L else
               if (reach[a, b] || (reciprocal[j] && reach[b, a])) 2L else 3L
        color <- c("#1D1D1D", "#BFBFBF", "#F01818")[cat]
        spline <- splines[[paste(a, b, sep = "~")]]
        if (is.null(spline) && reciprocal[j]) spline <- splines[[paste(b, a, sep = "~")]]
        if (length(spline)) {
            # Keep dot's entire curve. Its endpoint leaves space for the arrowhead.
            xy <- do.call(rbind, lapply(spline, Rgraphviz::bezierPoints))
            line <- complex(real = xy[, 1L], imaginary = -xy[, 2L]) * scale
            if (!reciprocal[j]) {
                shaft <- line[length(line)]
                v <- shaft - line[length(line) - 1L]
                if (Mod(v) == 0) v <- pos[[b]] - shaft
                v <- v / Mod(v)
                delta <- pos[[b]] - shaft
                along <- Re(delta * Conj(v))
                gap <- along - sqrt(max(0, (radius[[b]] + 1.4)^2 - Im(delta * Conj(v))^2))
                end <- shaft + max(0, gap) * v
            }
        } else {
            route <- network_route(a, b, pos, radius, paths, t)
            paths[[length(paths) + 1L]] <- route$points
            end <- shaft <- route$end
            if (!reciprocal[j]) {
                v <- (end - route$mid) / Mod(end - route$mid)
                shaft <- end - .69 * min(11.8, .75 * Mod(end - route$start)) * v
            }
            line <- (1 - t)^2 * route$start + 2 * t * (1 - t) * route$mid + t^2 * shaft
        }
        graphics::lines(Re(line), Im(line), col = color, lwd = 1.3)
        if (!reciprocal[j]) {
            size <- min(11.8, .75 * Mod(end - line[1L]))
            base <- end - size * v
            head <- c(end, base + .404i * size * v, shaft, base - .404i * size * v)
            graphics::polygon(Re(head), Im(head), col = color, border = NA)
        }
    }
    graphics::symbols(nodes$x, nodes$y, circles = radius, inches = FALSE,
                      add = TRUE, bg = nodes$fill, fg = "#252525", lwd = .8)
    if (node_labels) {
        cex <- if (grid) .7 else min(fontsize / graphics::par("ps"),
                                      1.8 * radius / graphics::strwidth(nodes$node))
        rgb <- grDevices::col2rgb(nodes$fill)
        ink <- ifelse(c(.299, .587, .114) %*% rgb < 116, "white", "#151515")
        graphics::text(nodes$x, nodes$y, nodes$node, cex = cex, col = as.vector(ink))
    }
}

# Route shortest edges first. Bend a quadratic curve only if it would pass
# through another node or run alongside a previously drawn edge.
network_route <- function(a, b, pos, radius, paths, t) {
    start <- pos[[a]]
    end <- pos[[b]]
    normal <- 1i * (end - start) / Mod(end - start)
    others <- setdiff(names(pos), c(a, b))
    best_cost <- Inf
    interior <- seq(5L, 37L, 2L)
    for (bend in c(0, as.vector(rbind(seq(8, 160, 8), -seq(8, 160, 8))))) {
        if (.05 * abs(bend) >= best_cost) break
        mid <- (start + end) / 2 + bend * normal
        p <- start + (mid - start) / Mod(mid - start) * (radius[[a]] + .9)
        q <- end - (end - mid) / Mod(end - mid) * (radius[[b]] + 1.4)
        curve <- (1 - t)^2 * p + 2 * t * (1 - t) * mid + t^2 * q
        clearance <- sum(vapply(others, function(node) {
            max(0, radius[[node]] + 4 - min(Mod(curve - pos[[node]])))^2
        }, numeric(1)))
        cost <- 1000 * clearance + .05 * abs(bend)
        if (cost >= best_cost) next
        for (old in paths) {
            near <- Mod(outer(curve[interior], old[3:39], "-"))
            k <- 2L + max.col(-near, ties.method = "first")
            delta <- curve[interior + 1L] - curve[interior - 1L]
            direction <- old[k + 1L] - old[k - 1L]
            parallel <- abs(Re(Conj(delta) * direction)) / pmax(1e-9, Mod(delta * direction))
            cost <- cost + 8 * sum(pmax(0, 3.8 - Mod(curve[interior] - old[k]))[parallel > .91]^2)
        }
        if (cost < best_cost) {
            best <- list(start = p, mid = mid, end = q, points = curve)
            best_cost <- cost
        }
    }
    best
}
