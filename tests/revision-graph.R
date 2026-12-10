library(causfate)
set.seed(19)
x <- matrix(rnorm(80L*19L),80,19,dimnames=list(paste0("g",1:80),paste0("c",1:19)))
labels <- rep(c("A","B","C"),c(1,8,10))
input <- list(x=x, labels=labels)
params <- c(.25,.5,1)
groups <- split(seq_along(labels),labels)
set.seed(42)
subseed <- runif(3L,1,42)
# Reconstruct each expected with-replacement draw, including the singleton.
expected <- lapply(subseed,function(seed) {
  set.seed(seed)
  idx <- lapply(groups,function(v) v[sample.int(length(v),length(v),replace=TRUE)])
  mem <- vapply(idx,function(i) rowMeans(x[,i,drop=FALSE]),numeric(nrow(x)))
  BNLearning(mem, mode="bulk", params=params, root="A", n_features=NULL)
})
get_arcs <- function(grids) lapply(grids,function(g) lapply(g,bnlearn::arcs))
set.seed(113)
before <- .Random.seed
single <- BNLearning(input, N_smpl=3L, params=params, root="A", n_features=NULL)
stopifnot(identical(.Random.seed,before),identical(get_arcs(single),get_arcs(expected)))
parallel_fit <- BNLearning(input, N_smpl=3L, params=params, root="A", n_features=NULL, ncores=2L)
stopifnot(identical(get_arcs(single),get_arcs(parallel_fit)),
          all(vapply(single,function(g) identical(names(g),paste0("param_",params)),TRUE)))
mem <- sapply(groups,function(i)rowMeans(x[,i,drop=FALSE]))
extra <- BNLearning(mem, mode="bulk", params=c(0,1), whiteList="A~B",
                    blackList=data.frame(from="C",to="B",reason="excluded"), root="A", n_features=NULL)
for(g in extra) {
  stopifnot("A" %in% bnlearn::parents(g,"B"), !("C" %in% bnlearn::parents(g,"B")),
            length(bnlearn::parents(g,"A"))==0L)
}
# A full randomized graph can be root-free; zero-budget candidates preserve all nodes.
empty <- learnDAG(mem, mode="bulk", params=0, n_features=NULL)
stopifnot(identical(bnlearn::nodes(empty),colnames(mem)),bnlearn::narcs(empty)==0L)
raw <- learnDAG(input, params=params, N_smpl=3L, n_features=NULL, trim=FALSE)
final <- learnDAG(input, params=params, N_smpl=3L, n_features=NULL)
native <- if(bnlearn::narcs(raw)) trimDAG(as.data.frame(mem),raw,plot=FALSE) else raw
stopifnot(identical(bnlearn::arcs(final),bnlearn::arcs(native)))
# State ordering follows the benchmark when the caller uses bytewise collation.
original_locale <- Sys.getlocale("LC_COLLATE")
Sys.setlocale("LC_COLLATE","C")
input$labels <- c("b","A","a")[match(labels,c("A","B","C"))]
reordered <- learnDAG(input,N_smpl=1L,params=0,n_features=NULL)
stopifnot(identical(bnlearn::nodes(reordered),c("a","A","b")),Sys.getlocale("LC_COLLATE")=="C")
Sys.setlocale("LC_COLLATE",original_locale)

# The single-skeleton helper and public learners accept the same two methods.
set.seed(17)
parent <- rnorm(60)
states <- cbind(A=parent, B=parent+rnorm(60,sd=.25), C=rnorm(60), D=parent+rnorm(60,sd=.45))
ug <- causfate:::UG_methods
skeleton <- ug(states,.5)
stopifnot(identical(skeleton,ug(states,.5,ugMethod="slopcor")),
          identical(skeleton,ug(as.data.frame(states),.5,ugMethod="slopcor")),
          nrow(skeleton)==3L, all(skeleton$strength>0), nrow(ug(states,0))==0L,
          identical(ug(states,.1,ugMethod="cmi2ni"),causfate:::network.cmi2ni(states,.1)))
for (method in c("H1","minLOPCor","SLOPcor","GeneNet","ns","glasso","glassosf","pcacmi","space","bayesianglasso")) {
  for (grid in list(NULL,.2)) {
    err <- tryCatch(BNLearning(states,mode="bulk",ugMethod=method,params=grid), error=conditionMessage)
    stopifnot(is.character(err), grepl('Use "slopcor" or "cmi2ni"',err,fixed=TRUE))
  }
}
