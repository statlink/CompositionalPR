bc.reg <- function(y, x, a, xnew = NULL, yb = NULL) {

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
  ## (the same formula covers a = 0, where mu_i^0 = 1)
  jac <- function(para, ya, x, a, d) {
    n <- dim(x)[1]   ;   p <- dim(x)[2]   ;   D <- d + 1
    be <- matrix(para, ncol = d)
    zz <- cbind( 1, exp(x %*% be) )
    mu <- zz / rowSums(zz)
    mua <- mu^a
    J <- matrix(0, nrow = n * D, ncol = p * d)
    for ( i in 1:D ) {
      ri <- ( (i - 1) * n + 1 ):(i * n)
      for ( k in 1:d ) {
        w <- mua[, i] * ( (i == k + 1) - mu[, k + 1] )
        J[ri, ( (k - 1) * p + 1 ):(k * p) ] <-  -w * x
      }
    }
    J
  }

  runtime <- proc.time()

  if ( abs(a) <= 1e-5 )  a <- 0
  if ( min(y) == 0  &  a <= 0 )  stop("With zero values in y, the value of a must be positive.")
  if ( is.null(yb) ) {
    ya <- if ( a == 0 )  log(y)  else  y^a / a
  } else  ya <- yb   ## must be on the same scale: y^a / a (or log(y) for a = 0)
  x <- model.matrix( ~., data.frame(x) )
  D <- dim(y)[2]
  d <- D - 1  ## dimensionality of the simplex

  if ( is.null( colnames(x) ) ) {
    p <- dim(x)[2] - 1
    namx <- c("constant", paste("X", 1:p, sep = "") )
  } else  namx <- c("constant", colnames(x)[-1] )
  if ( is.null( colnames(y) ) ) {
    namy <- paste("Y", 2:D, sep = "")
  } else  namy <- colnames(y)[-1]

  ## a = 0: log(mu) keeps the log-sum-exp term (no Helmert to remove it), so there is
  ## no closed form and nls.lm is still needed. The alr-OLS fit is a good starting value.
  if ( all(y > 0) ) {
    ini <- as.vector( solve(crossprod(x), crossprod(x, log(y[, -1] / y[, 1]) ) ) )
  } else  ini <- as.vector( solve(crossprod(x), crossprod(x, ya[, -1]) ) )
  suppressWarnings({
    mod <- minpack.lm::nls.lm(par = ini, fn = reg, jac = jac, ya = ya, x = x, a = a, d = d,
                              control = minpack.lm::nls.lm.control(maxiter = 1024) )
  })
  be <- matrix(mod$par, ncol = d)
  dev <- mod$deviance

  runtime <- proc.time() - runtime

  est <- NULL
  if ( !is.null(xnew) ) {
    if ( is.vector(xnew) )  xnew <- matrix(xnew, ncol = dim(x)[2] - 1)
    xnew <- model.matrix(~., data = as.data.frame(xnew) )
    est <- cbind( 1, exp(xnew %*% be) )
    est <- est / Rfast::rowsums(est)
  }

  rownames(be) <- namx
  colnames(be) <- namy

  list(runtime = runtime, be = be, dev = dev, est = est)
}
