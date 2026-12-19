chi.reg2c <- function(y, x, a, xnew = NULL, ncores = 1) {

  runtime <- proc.time()
  mod <- .reg2c(y, x, a, xnew, ncores, type = 3)
  if ( any(mod$info < 1) )  warning("The algorithm did not converge for a = ",
                                  paste(mod$a[mod$info < 1], collapse = ", "), ".")
  res <- mod$res
  names(res) <- paste("alfa=", mod$a, sep = "")
  res$runtime <- proc.time() - runtime

  res
}
