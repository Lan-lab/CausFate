\name{plotSimuNets}
\alias{plotSimuNets}
\title{Compare inferred and reference simulation networks}
\usage{
plotSimuNets(networks, references, node_labels = FALSE,
  methods = NULL, graphs = names(networks))
}
\arguments{
\item{networks}{Named list indexed by simulation graph ID (e.g. Tree_3).
Each entry is a named list of bnlearn networks, with the same method names.}
\item{references}{Named list of reference edge tables with from and to
columns. Layouts cover Sparse, Tree and Dense networks with 3 to 9 nodes.}
\item{node_labels}{Draw the state letters inside nodes.}
\item{methods}{Method names in display order. Defaults to all fitted methods.}
\item{graphs}{Simulation graph IDs in display order. Defaults to all supplied graphs.}
}
\description{
Plots one column per reference graph and one row per method. Nodes retain
their positions and colors across methods. Black arrows match a reference
edge, gray arrows follow an indirect reference path, and red arrows have
no reference path in that direction. Undirected edges have no arrowhead.
}
\value{Invisibly returns NULL. The comparison is drawn on the current device.}
