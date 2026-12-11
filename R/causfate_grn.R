# State means for single-gene knockouts on a fitted CellOracle network.
# Rows of weights are regulators, columns are targets. Expression is cells by genes.
state_means <- function(weights, expression, targets, steps) {
  x <- as.matrix(expression)
  genes <- colnames(x)
  if (!is.numeric(x) || !nrow(x) || !ncol(x) || any(!is.finite(x))) {
    stop("Expected finite cell-by-gene propagation input.")
  }
  if (is.null(genes) || anyNA(genes) || anyDuplicated(genes) ||
      !identical(dim(weights), rep.int(ncol(x), 2L)) ||
      !setequal(genes, rownames(weights)) || !setequal(genes, colnames(weights))) {
    stop("Fitted GRN axes must match the propagation genes.")
  }
  if (length(steps) != 1L || !is.numeric(steps) || !is.finite(steps) ||
      steps < 1L || steps > 5L || steps != floor(steps)) {
    stop("'steps' must be an integer from 1 to 5.")
  }
  target_ids <- match(targets, genes)
  if (anyNA(target_ids)) stop("Unknown KO target on propagation axis.")
  if (!identical(rownames(weights), genes) || !identical(colnames(weights), genes)) {
    weights <- weights[genes, genes, drop = FALSE]
  }
  if (!inherits(weights, "sparseMatrix")) weights <- Matrix::Matrix(weights, sparse = TRUE)
  weights <- Matrix::drop0(methods::as(weights, "generalMatrix"))
  edges <- Matrix::summary(weights)
  if (any(!is.finite(edges$x))) stop("Expected finite GRN coefficients.")
  outgoing <- split(edges$j, factor(edges$i, levels = seq_along(genes)))
  active <- which(lengths(outgoing) > 0L)

  # Share the unedited trajectory across knockouts. Before the last step,
  # only regulators with outgoing edges can pass a change to another gene.
  allowed <- rep(list(active), steps)
  allowed[[steps]] <- seq_along(genes)
  before <- baseline <- vector("list", steps)
  for (s in seq_len(steps)) {
    cols <- allowed[[s]]
    z <- x[, cols, drop = FALSE]
    if (s > 1L && length(active)) {
      z <- z + as.matrix(baseline[[s - 1L]] %*% weights[active, cols, drop = FALSE])
    }
    before[[s]] <- z
    baseline[[s]] <- pmax(z, 0) - x[, cols, drop = FALSE]
  }
  result <- matrix(colMeans(pmax(before[[steps]], 0)), nrow = length(genes),
                   ncol = length(targets), dimnames = list(genes, targets))

  for (j in seq_along(target_ids)) {
    target <- target_ids[j]
    edited <- x[, target] != 0
    # Cells already at zero can receive input from other genes.
    if (!length(outgoing[[target]])) {
      post <- pmax(before[[steps]][, target], 0)
      post[edited] <- 0
      result[target, j] <- mean(post)
      next
    }
    rows <- target
    change <- -x[, rows, drop = FALSE]
    for (s in seq_len(steps)) {
      cols <- sort(unique(c(target, unlist(outgoing[rows], use.names = FALSE))))
      if (s < steps) cols <- intersect(cols, active)
      pos <- match(cols, allowed[[s]])
      z <- before[[s]][, pos, drop = FALSE] +
        as.matrix(change %*% weights[rows, cols, drop = FALSE])
      z[edited, match(target, cols)] <- 0
      change <- pmax(z, 0) - x[, cols, drop = FALSE] - baseline[[s]][, pos, drop = FALSE]
      rows <- cols
    }
    result[rows, j] <- result[rows, j] + colMeans(change)
  }
  result
}
