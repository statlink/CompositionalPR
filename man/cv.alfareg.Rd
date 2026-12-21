\name{cv.alfareg}
\alias{cv.alfareg}
\title{
K-fold cross-validation for the \eqn{\alpha}-regression
}

\description{
K-fold cross-validation for the \eqn{\alpha}-regression.
}

\usage{
cv.alfareg(y, x, a = seq(0.1, 1, by = 0.1), nfolds = 10, folds = NULL, nc = 1)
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
\item{nc}{
The number of cores to use. These are OpenMP threads, one per value of \eqn{\alpha}, used inside
\code{\link{alfa.reg2}}, hence more cores than values of \eqn{\alpha} offer no benefit. If OpenMP is
not available, the computations are serial.
}
}

\details{
Tuning the value of \eqn{\alpha} in the \eqn{\alpha}-regression takes place using K-fold cross-validation. For every fold, the
regressions for all values of \eqn{\alpha} are fitted with a single call to \code{\link{alfa.reg2}}.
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
Tsagris M., Alharbi N., Alenazi A. and Pantazis Y. (2026). The \eqn{\alpha}--regression for compositional data:
a unified framework for standard, temporal and spatial regression models including compositional predictors.
Statistics and Computing (Accepted for publication).
https://arxiv.org/pdf/2510.12663

Tsagris M. (2015). Regression analysis with compositional data containing zero values.
Chilean Journal of Statistics, 6(2): 47-57.
https://arxiv.org/pdf/1508.01913v1.pdf

Tsagris M.T., Preston S. and Wood A.T.A. (2011). A data-based power transformation for compositional data.
In Proceedings of the 4th Compositional Data Analysis Workshop, Girona, Spain.
https://arxiv.org/pdf/1106.1451.pdf
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

%\note{
%%  ~~further notes~~
%}

\seealso{
\code{ \link{alfa.reg}, \link{bc.reg}
}
}

\examples{
y <- as.matrix(iris[, 1:3])
y <- y / rowSums(y)
x <- iris[, 4]
mod <- cv.alfareg(y, x, a = c(0.5, 1))
}

