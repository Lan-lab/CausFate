#' Compare inferred and reference simulation networks
#'
#' Plots one column per reference graph and one row per method. Nodes retain
#' their positions and colors across methods. Black arrows match a reference
#' edge, gray arrows follow an indirect reference path, and red arrows have
#' no reference path in that direction. Undirected edges have no arrowhead.
#'
#' @param networks Named list indexed by simulation graph ID (e.g. Tree_3).
#'   Each entry is a named list of bnlearn networks, with the same method names.
#' @param references Named list of reference edge tables with from and to
#'   columns. Layouts cover Sparse, Tree and Dense networks with 3 to 9 nodes.
#' @param node_labels Draw the state letters inside nodes.
#' @param methods Method names in display order. Defaults to all fitted methods.
#' @param graphs Simulation graph IDs in display order. Defaults to all supplied graphs.
#' @return Invisibly returns NULL. The comparison is drawn on the current device.
#' @export
plotSimuNets <- function(networks, references, node_labels = FALSE,
                         methods = NULL, graphs = names(networks)) {
    layouts <- utils::read.csv(system.file("extdata", "simulation_node_layouts.csv",
                                           package = "causfate", mustWork = TRUE))
    if (!is.character(graphs) || !length(graphs) || anyNA(graphs) || anyDuplicated(graphs) ||
        !all(graphs %in% names(networks)) || !all(graphs %in% names(references)) ||
        !all(graphs %in% layouts$graph)) {
        stop("Choose distinct simulation graph IDs with fitted networks and references.")
    }
    if (is.null(methods)) methods <- names(networks[[graphs[1L]]])
    if (!is.character(methods) || !length(methods) || anyNA(methods) ||
        any(!nzchar(methods)) || anyDuplicated(methods)) {
        stop("Choose at least one method and supply distinct method names.")
    }
    for (id in graphs) {
        missing <- setdiff(methods, names(networks[[id]]))
        if (length(missing)) stop("Missing methods for ", id, ": ", paste(missing, collapse = ", "))
    }

    old <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old), add = TRUE)
    graphics::par(mfrow = c(length(methods) + 1L, length(graphs)), mar = c(.2, .3, .4, .3),
                  oma = c(.2, 4.6, 1.5, .2), xaxs = "i", yaxs = "i", cex = 1)
    for (row in seq_along(c("Reference", methods))) {
        for (id in graphs) {
            nodes <- layouts[layouts$graph == id, ]
            states <- nodes$node
            ref <- as.matrix(references[[id]][, c("from", "to"), drop = FALSE])
            if (!all(ref %in% states)) stop("Unknown reference state in ", id)
            a <- matrix(FALSE, length(states), length(states), dimnames = list(states, states))
            if (nrow(ref)) a[ref] <- TRUE
            reach <- a
            for (k in states) reach <- reach | outer(reach[, k], reach[k, ], "&")
            edges <- ref
            if (row > 1L) {
                fit <- networks[[id]][[methods[row - 1L]]]
                if (!setequal(bnlearn::nodes(fit), states)) stop("Network states differ for ", id)
                edges <- bnlearn::arcs(fit)
            }
            simulation_panel(edges, nodes, a, reach, node_labels)
            if (row == 1L) graphics::mtext(sub("_", " ", id), side = 3, line = .15, cex = .95)
            if (id == graphs[1L]) {
                graphics::mtext(c("Reference", methods)[row], side = 2, las = 1,
                                line = .2, cex = .82, adj = 1, padj = .5)
            }
        }
    }
    invisible(NULL)
}

simulation_panel <- function(edges, nodes, direct, reach, node_labels) {
    pos <- stats::setNames(complex(real = nodes$x, imaginary = nodes$y), nodes$node)
    radius <- stats::setNames(nodes$radius, nodes$node)
    graphics::plot.new()
    pad <- max(radius) + 7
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
        cat <- if (direct[a, b] || (reciprocal[j] && direct[b, a])) 1L else
               if (reach[a, b] || (reciprocal[j] && reach[b, a])) 2L else 3L
        color <- c("#1D1D1D", "#BFBFBF", "#F01818")[cat]
        route <- simulation_route(a, b, pos, radius, paths, t)
        paths[[length(paths) + 1L]] <- route$points
        end <- route$end
        if (!reciprocal[j]) {
            v <- (end - route$mid) / Mod(end - route$mid)
            size <- min(11.8, .36 * Mod(end - route$start))
            base <- end - size * v
            shaft <- end - .69 * size * v
            head <- c(end, base + .404i * size * v, shaft, base - .404i * size * v)
            graphics::polygon(Re(head), Im(head), col = color, border = NA)
            end <- shaft
        }
        line <- (1 - t)^2 * route$start + 2 * t * (1 - t) * route$mid + t^2 * end
        graphics::lines(Re(line), Im(line), col = color, lwd = 1.3)
    }
    graphics::symbols(nodes$x, nodes$y, circles = radius, inches = FALSE,
                      add = TRUE, bg = nodes$fill, fg = "#252525", lwd = .8)
    if (node_labels) graphics::text(nodes$x, nodes$y, nodes$node, cex = .7)
}

# Route shortest edges first. Bend a quadratic curve only if it would pass
# through another node or run alongside a previously drawn edge.
simulation_route <- function(a, b, pos, radius, paths, t) {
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
