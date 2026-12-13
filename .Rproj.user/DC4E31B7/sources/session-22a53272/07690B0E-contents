bc.reg2 <- function(y, x, a, xnew = NULL, ncores = 1) {

  ## residuals  r = z(y) - z(mu),  stacked column-wise (n*D vector)
  reg <- function(para, ya, x, a, d) {
    be <- matrix(para, ncol = d)
    zz <- cbind( 1, exp(x %*% be) )
    mu <- zz / rowSums(zz)
    ma <- if ( a == 0 )  log(mu)  else  mu^a / a
    as.vector(ya - ma)
  }

  ## analytical Jacobian of reg():  (n*D) x (p*d)
  ## d z(mu_i) / d beta_k = mu_i^a * ( 1{i = k+1} - mu_{k+1} ) * x
  jac <- function(para, ya, x, a, d) {
    n <- dim(x)[1]   ;   p <- dim(x)[2]   ;   D <- d + 1
    be <- matrix(para, ncol = d)
    zz <- cbind( 1, exp(x %*% be) )
    mu <- zz / rowSums(zz)
    mua <- mu^a
    J <- matrix(0, nrow = n * D, ncol = p * d)
    for (i in 1:D) {
      ri <- ( (i - 1) * n + 1 ):(i * n)
      for (k in 1:d) {
        w <- mua[, i] * ( (i == k + 1) - mu[, k + 1] )
        J[ri, ( (k - 1) * p + 1 ):(k * p) ] <-  -w * x
      }
    }
    J
  }

  runtime <- proc.time()

  if ( min(y) == 0 )  a <- a[a > 0]   ## y^a / a (or log y) is undefined at zero for a <= 0
  la <- length(a)

  D <- dim(y)[2]
  d <- D - 1  ## dimensionality of the simplex
  x <- model.matrix( ~., data.frame(x) )
  namx <- c( "constant", colnames(x)[-1] )
  namy <- paste("Y", 2:D, sep = "")
  xxinv <- solve( crossprod(x) )

  if ( is.null( colnames(x) ) ) {
    p <- dim(x)[2] - 1
    namx <- c("constant", paste("X", 1:p, sep = "") )
  } else  namx <- c("constant", colnames(x)[-1] )
  if ( is.null( colnames(y) ) ) {
    namy <- paste("Y", 2:D, sep = "")
  } else  namy <- colnames(y)[-1]

  ## fit a single alpha value
  fit_alpha <- function(i) {
    ai <- a[i]
    if ( abs(ai) <= 1e-6 )  ai <- 0
    ya <- if ( ai == 0 )  log(y)  else  y^ai / ai
    ini <- as.vector( xxinv %*% crossprod(x, ya[, -1]) )
    suppressWarnings({
      mod <- minpack.lm::nls.lm(par = ini, fn = reg, jac = jac, ya = ya, x = x, a = ai, d = d,
                                control = minpack.lm::nls.lm.control(maxiter = 1024) )
    })
    be <- matrix(mod$par, ncol = d)
    est <- NULL
    if ( !is.null(xnew) ) {
      if ( is.vector(xnew) )  xnew <- matrix(xnew, ncol = dim(x)[2] - 1)
      xnew <- model.matrix(~., data = as.data.frame(xnew) )
      est <- cbind( 1, exp(xnew %*% be) )
      est <- est / Rfast::rowsums(est)
    }
    dimnames(be) <- list(namx, namy)
    list(be = be, est = est)
  }

  ## parallel or serial execution
  if ( ncores > 1 ) {
    cl <- parallel::makeCluster(ncores)
    parallel::clusterExport(cl, varlist = c( "y", "x", "xxinv", "a", "xnew_prepared", "d", "namx",
                                             "namy", "reg", "jac", "fit_alpha"), envir = environment() )
    parallel::clusterEvalQ(cl, {
      library(minpack.lm)
      library(Rfast)
    })
    res <- parallel::parLapply(cl, 1:la, fit_alpha)
    parallel::stopCluster(cl)
  } else  res <- lapply(1:la, fit_alpha)

  names(res) <- paste("alfa=", a, sep = "")
  runtime <- proc.time() - runtime
  res$runtime <- runtime

  res
}
