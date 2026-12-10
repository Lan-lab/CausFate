library(causfate)

set.seed(37)
expr <- matrix(rnorm(8 * 24), 8,
               dimnames = list(c("from", "to", "g-1", "g.1", letters[1:4]), paste0("c", 1:24)))
meta <- setNames(rep(c("A", "B"), each = 12), colnames(expr))
dag <- bnlearn::model2network("[A][B|A]")
call <- function(...) PerturbResult(dag, expr, meta, resampling_fraction = 1, ...)
fails <- function(fn, pattern) {
  msg <- tryCatch({ fn(); "" }, error = conditionMessage)
  stopifnot(grepl(pattern, msg, ignore.case = TRUE))
}
fails(function() call(oracle = "only.oracle"), "Oracle.*Links")
fails(function() call(links = "only.links", grn_prior = "prior"), "Oracle.*Links")
fails(function() call(links = "links", oracle = "oracle", grn_prior = "prior"), "prior")
grn_interfaces <- list(ref_grn, PrepareCellOracle, GRNPerturbResult, PerturbResult)
stopifnot(all(vapply(grn_interfaces, function(f) !"k" %in% names(formals(f)), logical(1))))
fails(function() call(grn_prior = "prior.parquet", k = 17L), "k.*automatically")
spec <- ref_grn(prior = "prior.parquet", threshold_number = 20L)
fails(function() call(grn = spec, grn_prior = "other.parquet"), "either grn")
fails(function() call(grn = spec, alpha = 5), "alpha")
fails(function() call(grn = spec, oracle = "oracle", links = "links"), "prior")
fails(function() call(grn = list(prior = 1)), "ref_grn")
fails(function() call(perturb = "permutation", n_permutation = 0), "n_permutation")
fails(function() call(perturb = "permutation", n_permutation = 1.5), "n_permutation")
for (mode in c("KO", "deletion", "knockup", "knockdown", "permutation")) {
  set.seed(47)
  a <- call(perturb = mode)
  set.seed(47)
  b <- PerturbResult(dag, expr, rev(meta), resampling_fraction = 1, perturb = mode)
  stopifnot(identical(a, b), identical(rownames(a$perturb[[1L]]), "A~B"),
            identical(colnames(a$perturb[[1L]]), rownames(expr)))
  if (mode != "permutation") {
    means <- data.frame(A = rowMeans(expr[,1:12]), B = rowMeans(expr[,13:24]))
    expected <- vapply(seq_len(nrow(means)), function(i) {
      modified <- means
      if (mode == "deletion") modified <- modified[-i, , drop = FALSE]
      else modified[i, ] <- modified[i, ] * switch(mode, KO = 0, knockup = 2, knockdown = 0.5)
      unname(coef(bnlearn::bn.fit(dag, modified))$B["A"])
    }, numeric(1))
    stopifnot(isTRUE(all.equal(as.numeric(a$perturb[[1L]][1, ]), expected)))
  }
}
fails(function() PerturbResult(dag, expr, setNames(meta, rev(seq_along(meta)))), "cell")
fails(function() PerturbResult(dag, expr, rep("A", ncol(expr))), "DAG")
bulk <- as.data.frame(cbind(A = rowMeans(expr[,1:12]), B = rowMeans(expr[,13:24])))
stopifnot(identical(PerturbResult(dag, bulk, mode = "bulk"), PerturbResult(dag, as.matrix(bulk), mode = "bulk")))
# Reproduce the same individual gene permutations independently of the number of workers.
perm <- function(cores) {
  set.seed(574)
  call(perturb = "permutation", n_permutation = 2, n_sample = 2, ncores = cores)
}
stopifnot(identical(perm(1), perm(2)))
empty <- PerturbResult(bnlearn::empty.graph(c("A","B")), expr, meta)
stopifnot(identical(dim(EffectMatrix(empty)), c(nrow(expr), 0L)))
