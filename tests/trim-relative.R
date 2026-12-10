library(causfate)
# Centered, orthogonal parents give known signed slopes and exact cutoff ties.
d <- expand.grid(A=c(-1,1), B=c(-1,1), C=c(-1,1), D=c(-1,1))
d$Y <- 16 + 4*d$A - 3*d$B + d$C
d$Z <- 2 + d$Y
g <- bnlearn::empty.graph(names(d))
bnlearn::arcs(g) <- rbind(c("A","Y"),c("B","Y"),c("C","Y"),c("Y","Z"))
parents_y <- function(...) bnlearn::parents(trimDAG(d, g, ..., plot=FALSE), "Y")
stopifnot(setequal(parents_y(n_threshold=2L, beta_threshold=.30), c("A","B")),
          identical(parents_y(beta_threshold=.80), "A"),
          setequal(parents_y(n_threshold=4L), c("A","B","C")),
          setequal(parents_y(beta_threshold=0), c("A","B","C")))
trimmed <- trimDAG(d,g,plot=FALSE)
stopifnot(identical(bnlearn::parents(trimmed,"Z"),"Y"), identical(bnlearn::nodes(trimmed),names(d)))
# Compare to the cutoff in the actual fit, including equality in floating point.
b <- abs(bnlearn::bn.fit(g,d)[["Y"]]$coefficients[-1])
stopifnot("B" %in% parents_y(beta_threshold=unname(b["B"]/sum(b))))
empty <- bnlearn::empty.graph(names(d))
stopifnot(identical(trimDAG(d,empty,plot=FALSE),empty))
for (bad in list(-.1,1.1,NA_real_,c(.1,.2)))
  stopifnot(inherits(try(parents_y(beta_threshold=bad),silent=TRUE),"try-error"))
for (bad in list(0,-1,2.5,Inf))
  stopifnot(inherits(try(parents_y(n_threshold=bad),silent=TRUE),"try-error"))

# Archived named calls and the original positional signature yield the same DAG.
by_name <- trimDAG(d, g, n_threshold=2L, beta_threshold=0.8, plot=FALSE)
stopifnot(identical(by_name, trimDAG(d, g, trim_from=2L, beta_share_cutoff=0.8, plot=FALSE)),
          identical(by_name, trimDAG(d, g, 2L, 0.8, FALSE)),
          inherits(try(parents_y(n_threshold=2L, trim_from=2L), silent=TRUE), "try-error"),
          inherits(try(parents_y(beta_threshold=0.3, beta_share_cutoff=0.8), silent=TRUE), "try-error"))
