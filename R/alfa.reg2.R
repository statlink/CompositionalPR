alfa.reg2 <- function(y, x, a, xnew = NULL, ncores = 1) {

  runtime <- proc.time()
  mod <- .reg2(y, x, a, xnew, ncores, type = 0)
  res <- mod$res
  res$runtime <- proc.time() - runtime

  res
}
