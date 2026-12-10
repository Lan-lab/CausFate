library(causfate)
library(bnlearn)
set.seed(204)
# At the first reciprocal tie the two one-edge graphs are score-equivalent.
# The lower-vote parent P makes the full collider Z -> B <- P distinguishable.
n <- 200L
p <- rnorm(n)
z <- rnorm(n)
mem <- data.frame(B=p + z + rnorm(n,sd=.2), P=p, R=rnorm(n), S=rnorm(n), Z=z)
votes <- data.frame(from=c("B","Z","R","S","P","B"),to=c("Z","B","S","R","B","P"),
                    freq=c(6,6,4,4,2,1))
expected <- c("Z~B","R~S","P~B")
key <- function(x) paste(x[,1],x[,2],sep="~")
answer <- local_pruning(votes,mem=mem)
stopifnot(setequal(key(answer),expected),
          identical(answer,local_pruning(votes[6:1,],mem=mem[,5:1])),
          identical(local_pruning(votes[FALSE,],mem=mem),votes[FALSE,]))
warned <- FALSE
old <- withCallingHandlers(local_pruning(votes),warning=function(w) {
  warned <<- grepl("without mem",conditionMessage(w))
  invokeRestart("muffleWarning")
})
stopifnot(warned, "B~Z" %in% key(old))
# Both public aggregation modes take the full learning matrix, keep isolates
# and resolve the same implicit reciprocal votes as the edge-table API.
make_vote <- function(i) {
  d <- empty.graph(names(mem))
  arcs(d) <- as.matrix(votes[i,c("from","to"),drop=FALSE])
  d
}
grid <- lapply(rep(seq_len(nrow(votes)), votes$freq), make_vote)
for (mode in c("bulk","single_cell")) {
  grids <- if (mode == "bulk") grid else list(grid)
  g <- combineAndRmCyc(grids, mode=mode, mem=mem, plot=FALSE)
  stopifnot(setequal(key(arcs(g)), expected), identical(nodes(g),names(mem)))
}

# Case-sensitive node names make UTF-8 byte order distinguishable from
# locale collation. Reversing rows and columns must still give A -> a.
pair <- data.frame(from=c("a","A"),to=c("A","a"),freq=c(1,1))
values <- data.frame(a=z,A=p)
stopifnot(identical(key(local_pruning(pair,mem=values)), "A~a"),
          identical(key(local_pruning(pair[2:1,],mem=values[2:1])), "A~a"))
values$a <- 0
err <- tryCatch(local_pruning(pair,mem=values),error=conditionMessage)
stopifnot(is.character(err), grepl("All complete candidate DAGs",err,fixed=TRUE))
