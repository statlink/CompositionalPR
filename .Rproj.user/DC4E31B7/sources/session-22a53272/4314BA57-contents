\name{ait}
\alias{ait}
\title{
The \eqn{\alpha}-IT transformation
}

\description{
The \eqn{\alpha}-IT transformation.
}

\usage{
ait(x, a)
}

\arguments{
\item{x}{
A matrix with the compositional data.
}
\item{a}{
The value of the power transformation, it has to be between -1 and 1. If zero
values are present it has to be greater than 0. If \eqn{\alpha=0} the
isometric log-ratio transformation is applied.
}
}

\details{
The \eqn{\alpha}-IT transformation is applied to the compositional data.
}

\value{
A matrix with the \eqn{\alpha}-IT transformed data.
}

\references{
Clarotto L., Allard D. and Menafoglio A. (2022). A new class of
\eqn{\alpha}-transformations for the spatial analysis of Compositional
Data. Spatial Statistics, 47.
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
x <- as.matrix(iris[, 1:4])
x <- x / rowSums(x)
y <- ait(x, 0.2)
}

