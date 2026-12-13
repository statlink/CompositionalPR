alfa <- function(x, a) {
  x <- as.matrix(x)
  n <- dim(x)[1]   ;   D <- dim(x)[2]   ;   d <- D - 1
  if ( D == 1 )   x <- t(x)
  lx <- Rfast::Log(x)

  if ( abs(a) > 1e-6 ) {
    z <- x^a
    ta <- Rfast::rowsums(z)
    z <- D / a * z / ta - 1/a
    z <- tcrossprod(z, Compositional::helm(D) ) ## multiply by the Helmert sub-matrix
  } else {  ## if a = 0 the ilr is calculated
    z <- lx - Rfast::rowmeans( lx )   ## this is the clr
    z <- tcrossprod(z, Compositional::helm(D) ) ## multiply by the Helmert sub-matrix
  }

  z
}
