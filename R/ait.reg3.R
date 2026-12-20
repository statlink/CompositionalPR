ait.reg3 <- function(y, x, a = c(-1, 1), xnew = NULL) {

  ## residuals  r = z(y) - z(mu),  z(.) = alpha-transformation,  stacked column-wise (n*d vector)
  ## ha is not used in reg(), but nls.lm passes the same ... to fn and jac
  reg <- function(para, ya, x, a, d, ha) {
    be <- matrix(para, ncol = d)
    zz <- cbind( 1, exp(x %*% be) )
    mu <- zz / rowSums(zz)
    ma <- CompositionalPR::ait(mu, a)
    as.vector(ya - ma)
  }

  ## analytical Jacobian of reg():  (n*d) x (p*d)
  ## d z_j(mu) / d beta_k = - sum_i H[j, i] * mu_i^a * ( 1{i = k+1} - mu_{k+1} ) * x
  jac <- function(para, ya, x, a, d, ha) {
    n <- dim(x)[1]   ;   p <- dim(x)[2]
    be <- matrix(para, ncol = d)
    zz <- cbind( 1, exp(x %*% be) )
    mu <- zz / rowSums(zz)
    mua <- mu^a
    J <- matrix(0, nrow = n * d, ncol = p * d)
    for ( k in 1:d ) {
      w <-  -mua * mu[, k + 1]
      w[, k + 1] <- w[, k + 1] + mua[, k + 1]
      w <- tcrossprod(w, ha)   ## n x d
      ck <- ( (k - 1) * p + 1 ):(k * p)
      for ( j in 1:d ) {
        rj <- ( (j - 1) * n + 1 ):(j * n)
        J[rj, ck] <-  -w[, j] * x
      }
    }
    J
  }

  ## alpha-regression fit for a given alpha (returns the nls.lm object)
  fit <- function(a, y, x, xxinv, d, ha) {
    if ( abs(a) <= 1e-5 )  a <- 0
    ya <- CompositionalPR::ait(y, a)
    if ( all(y > 0) ) {   ## the alr-OLS fit is a good starting value
      ini <- as.vector( xxinv %*% crossprod(x, as.matrix( log(y[, -1] / y[, 1]) ) ) )
    } else  ini <- as.vector( xxinv %*% crossprod(x, ya) )
    suppressWarnings({
      minpack.lm::nls.lm(par = ini, fn = reg, jac = jac, ya = ya, x = x, a = a, d = d, ha = ha,
                         control = minpack.lm::nls.lm.control(maxiter = 1024) )
    })
  }

  ## Kullback-Leibler divergence of the fitted compositions for a given alpha
  ## sum( y * log(y / est) ) = sum( y * log(y) ) - sum( y * log(est) )
  reg2 <- function(a, y, x, xxinv, d, ha, ylogy) {
    be <- matrix( fit(a, y, x, xxinv, d, ha)$par, ncol = d )
    est <- cbind( 1, exp(x %*% be) )
    est <- est / Rfast::rowsums(est)
    kl <- sum( ( y * log(est) )[y > 0] )
    if ( !is.finite(kl) )  kl <-  -1e+100   ## the fit failed, so this alpha must not be selected
    ylogy - kl
  }

  runtime <- proc.time()

  x <- model.matrix( ~., data.frame(x) )
  D <- dim(y)[2]
  d <- D - 1  ## dimensionality of the simplex
  ha <- Compositional::helm(D)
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

  opt <- optimize(reg2, a, y = y, x = x, xxinv = xxinv, d = d, ha = ha, ylogy = ylogy)
  a <- opt$minimum
  kld <- opt$objective
  mod <- fit(a, y, x, xxinv, d, ha)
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
