bc <- function(x, a) {
  x <- as.matrix(x)
  D <- dim(x)[2] ## number of components
  if ( D == 1 )   x <- t(x)
  if ( abs(a) > 1e-6 ) {
    z <- ( x^a - 1 ) / a
  } else  z <- Rfast::Log(x)
  z
}
