\name{chi.reg}
\alias{chi.reg}
\alias{chi.reg2}
\alias{chi.reg3}

\title{
Regression with compositional data using the chiPower transformation
}

\description{
Regression with compositional data using the chiPower transformation.
}

\usage{
chi.reg(y, x, a, xnew = NULL, yb = NULL)
chi.reg2(y, x, a, xnew = NULL, ncores = 1)
chi.reg3(y, x, a = c(-1, 1), xnew = NULL)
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
solution exists in a closed form, since it the classical mutivariate regression. For the chi.reg2()
this should be a vector of \eqn{\alpha} values and the function call repeatedly the chi.reg() function.
For the chi.reg3() function it should be a vector with two values, the endpoints of the
interval of \eqn{\alpha}. This function searches for the optimal vaue of \eqn{\alpha} that minimizes
the Kullback-Leibler between the observed and fitted compositions. Using the \code{\link{optimize}}
function it searches for the optimal value of \eqn{\alpha}. Instead of choosing the value of
\eqn{\alpha} using \code{\link{cv.chireg}} (that uses cross-validation) one can select it this way.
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
regression is applied. This involves numerical optimisation. The chi.reg2() function accepts a
vector with many values of \eqn{\alpha}, while the the chi.reg3() function searches for the
value of \eqn{\alpha} that minimizes the Kulback-Leibler divergence between the observed and
the fitted compositional values. The functions are highly optimized.

The chi.reg2() function is written in C++ and uses the Levenberg-Marquardt algorithm of the Eigen library.
}

\value{
For the chi.reg() function a list including:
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

For the chi.reg2() function a list with the time required by all regressions and, for each value of
\eqn{\alpha}, a list with the regression coefficients ("be"), the fitted values for xnew ("est", NULL if
xnew is NULL) and the sum of the squared residuals ("dev").

For the chi.reg3() function a list with the previous elements plus an output "alpha",
the optimal value of \eqn{\alpha}, and the minimum KLD, "kld".
}

\references{
Greenacre, M. (2024). The chiPower transformation: a valid alternative to logratio transformations
in compositional data analysis: Advances in Data Analysis and Classification, 18(3): 769--796.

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
\code{\link{cv.chireg}, \link{alfa.reg}, \link{bc.reg}
}
}

\examples{
y <- as.matrix(iris[, 1:3])
y <- y / rowSums(y)
x <- iris[, 4]
mod <- chi.reg(y, x, 0.2)
mod2 <- chi.reg2(y, x, c(0.2, 0.5, 1))
}

