\name{cv.chireg}
\alias{cv.chireg}
\title{
K-fold cross-validation for the chiPower regression
}

\description{
K-fold cross-validation for the chiPower regression.
}

\usage{
cv.chireg(y, x, a = seq(0.1, 1, by = 0.1), nfolds = 10, folds = NULL, ncores = 1)
}

\arguments{
\item{y}{
A matrix with compositional data. zero values are allowed.
}
\item{x}{
A matrix with the continuous predictor variables or a data frame including categorical predictor variables.
}
\item{a}{
The value of the power transformation, it has to be between -1 and 1. If zero values are present it has to be greater than 0. If \eqn{\alpha=0} the isometric log-ratio transformation is applied.
}
\item{nfolds}{
The number of folds to split the data.
}
\item{folds}{
If you have the list with the folds supply it here. You can also leave it NULL and it will create folds.
}
\item{ncores}{
The number of cores to use. These are OpenMP threads, one per value of \eqn{\alpha}, used inside
\code{\link{chi.reg2}}, hence more cores than values of \eqn{\alpha} offer no benefit. If OpenMP is
not available, the computations are serial.
}
}

\details{
Tuning the value of \eqn{\alpha} in the chiPower regression takes place using K-fold cross-validation. For every fold, the
regressions for all values of \eqn{\alpha} are fitted with a single call to \code{\link{chi.reg2}}.
}

\value{
A list including:
\item{runtime}{
The runtime required by the cross-validation.
}
\item{perf}{
A vector with the average Kullback-Leibler divergence, for every value of \eqn{\alpha}.
}
\item{opt}{
A vector with the minimum Kullback-Leibler divergence and the optimal value of \eqn{\alpha}.
}
}

\references{
Greenacre, M. (2024). The chiPower transformation: a valid alternative to logratio transformations
in compositional data analysis: Advances in Data Analysis and Classification, 18(3): 769--796.

Tsagris M. and Pantazis Y. (2026). The \eqn{\alpha}--regression for compositional data:
a unified framework for standard, temporal and spatial regression models including compositional predictors.
https://arxiv.org/pdf/2510.12663
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

%\note{
%%  ~~further notes~~
%}

\seealso{
\code{ \link{chi.reg}
}
}

\examples{
y <- as.matrix(iris[, 1:3])
y <- y / rowSums(y)
x <- iris[, 4]
mod <- cv.chireg(y, x, a = c(0.5, 1))
}

