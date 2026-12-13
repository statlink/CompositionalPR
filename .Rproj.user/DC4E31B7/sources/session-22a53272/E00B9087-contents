ait <- function(x, a) {

  x <- as.matrix(x)
  D <- dim(x)[2]
  if (D == 1)  x <- t(x)
  D <- dim(x)[2] ## number of components

  if ( abs(a) >= 1e-6 ) {
    z <- x^a
    z <- 1/a * z - Rfast::rowmeans(z) / a
  } else {
    z <- Rfast::Log(x)
    z <- z - Rfast::rowmeans(z)
  }

  tcrossprod( z, Compositional::helm(D) )
}

