% Please edit documentation in R/EffectMat_func.R
\name{ref_grn}
\alias{ref_grn}
\title{Set CellOracle training parameters for a GRN perturbation}
\usage{
ref_grn(prior, n_pca_dims = 50, alpha = 10,
        bagging_number = 20, threshold_number = NULL, n_jobs = -1)
}
\arguments{
\item{prior}{CellOracle promoter prior data frame or parquet path.}
\item{n_pca_dims}{Number of principal components used by CellOracle to select neighbouring cells.}
\item{alpha}{Ridge regularization strength for learning Links and propagation coefficients.}
\item{bagging_number}{Number of bagging estimators.}
\item{threshold_number}{Maximum retained edges per state. The default delegates to CellOracle.}
\item{n_jobs}{Number of CPU workers for CellOracle.}
}
\value{A training specification for the \code{grn} argument of \code{PerturbResult()}.}
\description{Group the promoter prior and CellOracle settings used to train a GRN.}
