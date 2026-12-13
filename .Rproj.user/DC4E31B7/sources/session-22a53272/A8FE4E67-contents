\name{bc}
\alias{bc}
\title{
Greenacre's Box-Cox power transformation
}

\description{
Greenacre's Box-Cox power transformation.
}

\usage{
bc(x, a)
}

\arguments{
\item{x}{
A matrix with the compositional data.
}
\item{a}{
The value of the power transformation, it has to be between -1 and 1. If zero values are present it has to
be greater than 0. If \eqn{\alpha=0} the log transformation is applied.
}
}

\details{
Greenacre's Box-Cox transformation is applied to the compositional data.
}

\value{
A matrix with the power transformed data.
}

\references{
Greenacre, M. (2009). Power transformations in correspondence analysis.
Computational Statistics & Data Analysis, 53(8): 3107-3116.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

%\note{
%%  ~~further notes~~
%}

\seealso{
\code{\link{alfa}, \link{chi}, \link{ait}, \link{bc.reg}
}
}

\examples{
x <- as.matrix(iris[, 1:3])
x <- x / rowSums(x)
y <- bc(x, 0.1)
}

