\name{ait.reg}
\alias{ait.reg}
\alias{ait.reg2}
\alias{ait.reg3}

\title{
Regression with compositional data using the \eqn{\alpha}-IT transformation
}

\description{
Regression with compositional data using the \eqn{\alpha}-IT transformation.
}

\usage{
ait.reg(y, x, a, xnew = NULL, yb = NULL)
ait.reg2(y, x, a, xnew = NULL, ncores = 1)
ait.reg3(y, x, a = c(-1, 1), xnew = NULL)
}

\arguments{
\item{y}{
A matrix with the compositional data.
}
\item{x}{
A matrix with the continuous predictor variables or a data frame including categorical predictor
variables.
}
\item{a}{
The value of the power transformation, it has to be between -1 and 1. If zero values are present it
has to be greater than 0. If \eqn{\alpha=0} the logarithimc transformation is applied and the
solution exists in a closed form, since it the classical mutivariate regression. For the ait.reg2()
this should be a vector of \eqn{\alpha} values and the function call repeatedly the ait.reg() function.
For the ait.reg3() function it should be a vector with two values, the endpoints of the
interval of \eqn{\alpha}. This function searches for the optimal vaue of \eqn{\alpha} that minimizes
the Kullback-Leibler between the observed and fitted compositions. Using the \code{\link{optimize}}
function it searches for the optimal value of \eqn{\alpha}. Instead of choosing the value of
\eqn{\alpha} using \code{\link{cv.aitreg}} (that uses cross-validation) one can select it this way.
}
\item{xnew}{
If you have new data use it, otherwise leave it NULL.
}
\item{ncores}{
The number of cores to use for parallel computations. These are OpenMP threads, one per
value of \eqn{\alpha}. If OpenMP is not available, the computations are serial.
}
\item{yb}{
If you have already transformed the data using the \eqn{\alpha}-transformation with the same
\eqn{\alpha} as given in the argument "a", put it here. Othewrise leave it NULL.
}
}

\details{
The \eqn{\alpha}-transformation is applied to the compositional data first and then multivariate
regression is applied. This involves numerical optimisation. The ait.reg2() function accepts a
vector with many values of \eqn{\alpha}, while the the ait.reg3() function searches for the
value of \eqn{\alpha} that minimizes the Kulback-Leibler divergence between the observed and
the fitted compositional values. The functions are highly optimized.

The ait.reg2() function is written in C++ and uses the Levenberg-Marquardt algorithm of the Eigen library.
}

\value{
For the ait.reg() function a list including:
\item{runtime}{
The time required by the regression.
}
\item{be}{
The beta coefficients.
}
\item{dev}{
The sum of the squared residuals, as produced by the function \bold{minpack.lm::nls.lm()}.
}
\item{est}{
The fitted values for xnew if xnew is not NULL.
}

For the ait.reg2() function a list with the time required by all regressions and, for each value of
\eqn{\alpha}, a list with the regression coefficients ("be"), the fitted values for xnew ("est", NULL if
xnew is NULL) and the sum of the squared residuals ("dev").

For the ait.reg3() function a list with the previous elements plus an output "theta",
the optimal value of \eqn{\alpha},and the minimum KLD, "kld".
}

\references{
Clarotto L., Allard D. and Menafoglio A. (2022). A new class of
\eqn{\alpha}-transformations for the spatial analysis of Compositional
Data. Spatial Statistics, 47.

Tsagris M., Alharbi N., Alenazi A. and Pantazis Y. (2026). The \eqn{\alpha}--regression for compositional data:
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
\code{\link{cv.aitreg}, \link{alfa.reg}, \link{bc.reg}, \link{chi.reg}
}
}

\examples{
y <- as.matrix(iris[, 1:3])
y <- y / rowSums(y)
x <- iris[, 4]
mod <- ait.reg(y, x, 0.2)
mod2 <- ait.reg2(y, x, c(0.2, 0.5, 1))
}

