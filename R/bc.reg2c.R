bc.reg2c <- function(y, x, a, xnew = NULL, ncores = 1) {

  runtime <- proc.time()
  mod <- .reg2c(y, x, a, xnew, ncores, type = 2)
  res <- mod$res
  names(res) <- paste("alfa=", mod$a, sep = "")
  res$runtime <- proc.time() - runtime

  res
}
