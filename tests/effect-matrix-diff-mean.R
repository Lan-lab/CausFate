library(causfate)

edges <- c("A~B", "A~C")
features <- c("gene1", "gene2", "gene3")
reference <- lapply(list(c(2, 8), c(6, 4)), function(x)
  data.frame(coef = x, row.names = edges))
perturbed <- lapply(list(c(0, 7, 5, 4, 3, 8), c(2, 5, 3, 6, 5, 8),
                         c(2, 7, 9, 8, 3, 4), c(4, 5, 7, 6, 5, 4)),
                    function(x) as.data.frame(matrix(x, 2, dimnames = list(edges, features))))
input <- list(ref = reference, perturb = perturbed, n_sample = 2L, n_permutation = 2L)

# Reference means are (4, 6). The three perturbed means are (2, 6),
# (6, 6) and (4, 6), including signed differences that cancel across runs.
expected <- matrix(c(2, -2, 0, 0, 0, 0), 3, dimnames = list(features, edges))
check_effect <- function(x, expected) {
  observed <- EffectMatrix(x, dist_metric = "diff_mean")
  stopifnot(is.data.frame(observed), identical(as.matrix(observed), expected))
}
check_effect(input, expected)
check_effect(input[c("ref", "perturb")], expected)
check_effect(list(ref = rev(reference), raw = rev(perturbed)), expected)
input$perturb <- rep(perturbed, each = 2L)
input$n_permutation <- 4L
check_effect(input, expected)

# The two empirical distributions may have different sizes without pairing.
unequal <- list(ref = reference, raw = perturbed[1:3])
means <- vapply(1:3, function(gene) rowMeans(vapply(
  unequal$raw, function(run) run[, gene], numeric(2))), numeric(2))
dimnames(means) <- list(edges, features)
check_effect(unequal, t(c(4, 6) - means))

# A single reference and KO keep their signed coefficient difference.
one <- list(ref = reference[1L], perturb = perturbed[1L])
expected_one <- matrix(c(2, -3, -1, 1, 4, 0), 3, dimnames = list(features, edges))
check_effect(one, expected_one)

# One gene on one edge still has both axes, and a missing coefficient
# propagates only to its own gene and edge.
scalar <- list(ref = lapply(reference, function(x) x[1L, , drop = FALSE]),
               perturb = lapply(perturbed, function(x) x[1L, 1L, drop = FALSE]))
check_effect(scalar, expected[1L, 1L, drop = FALSE])
input$perturb[[1L]][1L, 1L] <- NA_real_
expected[1L, 1L] <- NA_real_
check_effect(input, expected)

# Equal dimensions alone cannot identify a gene or a DAG edge.
shifted <- list(ref = reference, perturb = perturbed)
shifted$ref[[2]] <- shifted$ref[[2]][2:1, , drop = FALSE]
shifted$perturb[[2]] <- shifted$perturb[[2]][2:1, 3:1]
wasserstein <- if (requireNamespace("transport", quietly = TRUE)) c("W1", "W2")
for (metric in c("diff_mean", wasserstein)) {
  canonical <- EffectMatrix(list(ref = reference, perturb = perturbed), metric)
  stopifnot(identical(EffectMatrix(shifted, metric), canonical))
}
shifted$perturb[[2]][["another_gene"]] <- shifted$perturb[[2]][["gene1"]]
shifted$perturb[[2]][["gene1"]] <- NULL
stopifnot(inherits(try(EffectMatrix(shifted), silent = TRUE), "try-error"))

# An unestimable coefficient must not mask a different feature's MMD,
# and scoring must leave the caller's seeded resampling stream intact.
na_run <- list(ref = list(matrix(0, 1)), perturb = list(matrix(c(NA_real_, 7), 1)))
set.seed(2)
initial_seed <- .Random.seed
for (metric in c(wasserstein, "energy", "mmd")) {
  score <- EffectMatrix(na_run, metric)
  stopifnot(is.na(score[1, 1]), is.finite(score[2, 1]), score[2, 1] > 0,
            identical(.Random.seed, initial_seed))
}
