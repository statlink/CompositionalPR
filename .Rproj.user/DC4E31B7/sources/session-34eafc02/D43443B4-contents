chi <- function(x, a) {

  x <- as.matrix(x)
  D <- dim(x)[2] ## number of components
  if ( D == 1 )   x <- t(x)
  D <- dim(x)[2]

  if ( abs(a) <= 1e-6 ) {     ## limiting case: CLR - 0.5 * column means of the CLR
    lx <- log(x)
    z <- lx - Rfast::rowmeans(lx)
    z <- Rfast::eachrow(z, 0.5 * Rfast::colmeans(z), oper = "-")
  } else {
    y <- x^a
    y <- y / Rfast::rowsums(y)                 ## closure after powering
    cy <- sqrt( D / Rfast::colmeans(y) )       ## chi-square standardization (times sqrt(D))
    z <- ( Rfast::eachrow(y, cy, oper = "*") - 1 ) / a   ## Box-Cox form
  }

  z
}
