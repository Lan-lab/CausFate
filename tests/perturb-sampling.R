library(causfate)

set.seed(17)
expression <- as.data.frame(matrix(rnorm(24 * 30), nrow = 24))
states <- rep(c("A", "B"), c(12, 18))
graph <- bnlearn::model2network("[A][B|A]")

# Independently replay the default 30% sample within each state.
set.seed(43)
indices <- replicate(3, c(sample(1:12, 3), sample(13:30, 5)), simplify = FALSE)
named_states <- setNames(states, colnames(expression))
set.seed(43)
expected_named <- lapply(indices, function(i) setNames(i, names(named_states)[i]))
stopifnot(identical(bootstrap_index(named_states, 3, .3), expected_named))
expected <- lapply(indices, function(i) {
  means <- data.frame(A = rowMeans(expression[, i[states[i] == "A"]]),
                      B = rowMeans(expression[, i[states[i] == "B"]]))
  ref <- unname(coef(bnlearn::bn.fit(graph, means))$B["A"])
  means[1, ] <- 0
  ko <- unname(coef(bnlearn::bn.fit(graph, means))$B["A"])
  c(ref, ko)
})
set.seed(43)
result <- PerturbResult(dag = graph, data = expression, meta = states, n_sample = 3)
set.seed(43)
legacy <- PerturbResult(net_struc = graph, data = expression, meta = states, n_sample = 3)
stopifnot(identical(result, legacy))
for (i in seq_along(expected)) {
  observed <- c(result$ref[[i]][1, 1], result$perturb[[i]][1, 1])
  stopifnot(isTRUE(all.equal(observed, expected[[i]])))
}

set.seed(43)
permuted <- PerturbResult(graph, expression, states, n_sample = 3,
                          perturb = "permutation", n_permutation = 2)
stopifnot(length(permuted$perturb) == 6L,
          identical(unname(permuted$ref), unname(result$ref)))

# Keep the rare state even when its only cell is the last column.
rare <- c(rep("A", 29), "B")
full <- PerturbResult(graph, expression, rare, resampling_fraction = 1)
means <- data.frame(A = rowMeans(expression[, 1:29]), B = expression[, 30])
stopifnot(isTRUE(all.equal(full$ref[[1]][1, 1],
                           unname(coef(bnlearn::bn.fit(graph, means))$B["A"]))))
stopifnot(is.finite(PerturbResult(graph, expression, rare)$ref[[1]][1, 1]))

# For a child with two parents, compare every KO coefficient to an explicit
# bn.fit, including the small-variance case where bnlearn returns NA.
two_parents <- bnlearn::model2network("[A][B][C|A:B]")
three_states <- rep(c("A", "B", "C"), each = 10)
for (scale_factor in c(1, 1e-6)) {
  data <- expression * scale_factor
  result <- PerturbResult(dag = two_parents, data = data, meta = three_states,
                          resampling_fraction = 1)
  means <- as.data.frame(sapply(unique(three_states), function(state)
    rowMeans(data[, three_states == state])))
  for (gene in seq_len(nrow(means))) {
    ko <- means
    ko[gene, ] <- 0
    expected <- coef(bnlearn::bn.fit(two_parents, ko))$C[c("A", "B")]
    actual <- result$perturb[[1]][c("A~C", "B~C"), gene]
    stopifnot(isTRUE(all.equal(unname(expected), actual, tolerance = 1e-10)))
  }
}
