\name{chi}
\alias{chi}
\title{
The chiPower transformation
}

\description{
The chiPower transformation.
}

\usage{
chi(x, a)
}

\arguments{
\item{x}{
A matrix with the compositional data.
}
\item{a}{
The value of the power transformation, it has to be between -1 and 1. If zero values are present it has to
be greater than 0. If \eqn{\alpha=0} the shifted centered log-ratio transformation is applied.
}
}

\details{
The chiPower transformation is applied to the compositional data.
}

\value{
A matrix with the power transformed data.
}

\references{
Greenacre, M. (2024). The chiPower transformation: a valid alternative to logratio transformations
in compositional data analysis: Advances in Data Analysis and Classification, 18(3): 769--796.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

%\note{
%%  ~~further notes~~
%}

\seealso{
\code{\link{alfa}, \link{bc}, \link{chi}
}
}

\examples{
x <- as.matrix(iris[, 1:3])
x <- x / rowSums(x)
y <- chi(x, 0.1)
}

