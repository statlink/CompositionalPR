alfa.reg2c <- function(y, x, a, xnew = NULL, ncores = 1) {

  runtime <- proc.time()
  mod <- .reg2c(y, x, a, xnew, ncores, type = 0)
  res <- mod$res
  res$runtime <- proc.time() - runtime

  res
}
