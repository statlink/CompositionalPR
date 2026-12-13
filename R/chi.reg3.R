chi.reg3 <- function(y, x, a = c(-1, 1), xnew = NULL) {

  ## residuals  r = z(y) - z(mu),  stacked column-wise (n*D vector)
  reg <- function(para, ya, x, a, d) {
    be <- matrix(para, ncol = d)
    zz <- cbind( 1, exp(x %*% be) )
    mu <- zz / rowSums(zz)
    ma <- chi(mu, a)
    as.vector(ya - ma)
  }

  ## Jacobian of the residuals: an (n*D) x (p*d) matrix, d r / d para.
  jac <- function(para, ya, x, a, d) {
    n <- dim(x)[1]   ;   p <- dim(x)[2]   ;   D <- d + 1
    be <- matrix(para, ncol = d)
    eta <- cbind( 0, x %*% be ) * a
    mu <- exp( eta - Rfast::rowMaxs(eta, value = TRUE) )
    mu <- mu / Rfast::rowsums(mu)                ## closure of mu^a (equals 1/D when a = 0)
    mubar <- Rfast::colmeans(mu)
    cmu <- sqrt(D / mubar)
    xr <- x[ rep(1:n, D), , drop = FALSE ]       ## x stacked D times
    idk <- rep(1:D, each = n)
    w2 <- as.vector( Rfast::eachrow(mu, cmu / (2 * n * mubar), oper = "*") )
    J <- matrix(0, n * D, p * d)
    for ( j in 2:D ) {
      G <- - mu * mu[, j]
      G[, j] <- G[, j] + mu[, j]                 ## G_ikj = mu_ik (delta_kj - mu_ij)
      M <- crossprod(G, x)                       ## D x p, row k = sum_m G_mkj x_m
      Gc <- as.vector( Rfast::eachrow(G, cmu, oper = "*") )
      J[, (j - 2) * p + 1:p] <- - ( Gc * xr - w2 * M[idk, , drop = FALSE] )
    }
    J
  }

  ## chiPower-regression fit for a given alpha (returns the nls.lm object)
  fit <- function(a, y, x, xxinv, d) {
    if ( abs(a) <= 1e-5 )  a <- 0
    ya <- CompositionalPR::chi(y, a)
    ini <- as.vector( xxinv %*% crossprod(x, ya[, -1]) )
    minpack.lm::nls.lm(par = ini, fn = reg, jac = jac, ya = ya, x = x, a = a, d = d,
                       control = minpack.lm::nls.lm.control(maxiter = 1024) )
  }

  ## Kullback-Leibler divergence of the fitted compositions for a given alpha
  ## sum( y * log(y / est) ) = sum( y * log(y) ) - sum( y * log(est) )
  reg2 <- function(a, y, x, xxinv, d, ylogy) {
    be <- matrix( fit(a, y, x, xxinv, d)$par, ncol = d )
    est <- cbind( 1, exp(x %*% be) )
    est <- est / Rfast::rowsums(est)
    kl <- sum( y * log(est) )
    kl[is.infinite(kl)] <- NA
    ylogy - sum(kl, na.rm = TRUE)
  }

  n <- dim(x)
  x <- model.matrix( ~., data.frame(x) )
  D <- dim(y)[2]
  d <- D - 1  ## dimensionality of the simplex
  xxinv <- solve( crossprod(x) )
  ylogy <- sum( y * log(y), na.rm = TRUE )   ## constant part of the KL, computed once
  if ( min(y) == 0 )  a <- c(0.0001, 1)   ## y^a / a (or log y) is undefined at zero for a <= 0

  if ( is.null( colnames(x) ) ) {
    p <- dim(x)[2] - 1
    namx <- c("constant", paste("X", 1:p, sep = "") )
  } else  namx <- c("constant", colnames(x)[-1] )
  if ( is.null( colnames(y) ) ) {
    namy <- paste("Y", 2:D, sep = "")
  } else  namy <- colnames(y)[-1]

  runtime <- proc.time()
  opt <- optimize(reg2, a, y = y, x = x, xxinv = xxinv, d = d, ylogy = ylogy)$minimum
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
