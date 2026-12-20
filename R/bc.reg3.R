bc.reg3 <- function(y, x, a = c(-1, 1), xnew = NULL) {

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

  ## BC-regression fit for a given alpha (returns the nls.lm object)
  fit <- function(a, y, x, xxinv, d) {
    if ( abs(a) <= 1e-5 )  a <- 0
    ya <- if ( a == 0 )  log(y)  else  y^a / a
    if ( all(y > 0) ) {   ## the alr-OLS fit is a good starting value
      ini <- as.vector( xxinv %*% crossprod(x, log(y[, -1] / y[, 1]) ) )
    } else  ini <- as.vector( xxinv %*% crossprod(x, ya[, -1]) )
    suppressWarnings({
      minpack.lm::nls.lm(par = ini, fn = reg, jac = jac, ya = ya, x = x, a = a, d = d,
                         control = minpack.lm::nls.lm.control(maxiter = 1024) )
    })
  }

  ## Kullback-Leibler divergence of the fitted compositions for a given alpha
  ## sum( y * log(y / est) ) = sum( y * log(y) ) - sum( y * log(est) )
  reg2 <- function(a, y, x, xxinv, d, ylogy) {
    be <- matrix( fit(a, y, x, xxinv, d)$par, ncol = d )
    est <- cbind( 1, exp(x %*% be) )
    est <- est / Rfast::rowsums(est)
    kl <- sum( ( y * log(est) )[y > 0] )
    if ( !is.finite(kl) )  kl <-  -1e+100   ## the fit failed, so this alpha must not be selected
    ylogy - kl
  }

  x <- model.matrix( ~., data.frame(x) )
  D <- dim(y)[2]
  d <- D - 1  ## dimensionality of the simplex
  xxinv <- solve( crossprod(x) )
  ylogy <- sum( y * log(y), na.rm = TRUE )   ## constant part of the KL, computed once
  if ( min(y) == 0 ) a <- c(0.0001, a[2])

  if ( is.null( colnames(x) ) ) {
    p <- dim(x)[2] - 1
    namx <- c("constant", paste("X", 1:p, sep = "") )
  } else  namx <- c("constant", colnames(x)[-1] )
  if ( is.null( colnames(y) ) ) {
    namy <- paste("Y", 2:D, sep = "")
  } else  namy <- colnames(y)[-1]

  runtime <- proc.time()
  opt <- optimize(reg2, a, y = y, x = x, xxinv = xxinv, d = d, ylogy = ylogy)
  a <- opt$minimum
  kld <- opt$objective
  mod <- fit(a, y, x, xxinv, d)
  be <- matrix(mod$par, ncol = d)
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

  list(runtime = runtime, be = be, dev = mod$deviance, est = est, alfa = a, kld = kld)
}
