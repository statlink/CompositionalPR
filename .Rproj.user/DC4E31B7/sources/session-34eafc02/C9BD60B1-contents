alfa.reg3 <- function(y, x, a = c(-1, 1), xnew = NULL) {

  reg <- function(para, ya, ax, a, ha, d, D) {
    be <- matrix(para, ncol = d)
    zz <- cbind( 1, exp(ax %*% be) )
    ta <- rowSums(zz)
    za <- zz / ta
    ma <- ( D / a * za - 1/a ) %*% ha
    as.vector(ya - ma)
  }

 ## Analytical Jacobian of reg()
  jac <- function(para, ya, ax, a, ha, d, D) {
    n <- dim(ax)[1]   ;   p <- dim(ax)[2]
    beta_idx  <- lapply(1:d, function(k) ((k - 1L) * p + 1L):(k * p))
    resid_idx <- lapply(1:d, function(j) ((j - 1L) * n + 1L):(j * n))
    be <- matrix(para, ncol = d)
    zz <- cbind(1, exp(ax %*% be))
    za <- zz / rowSums(zz)    # n x D
    zh <- za %*% ha           # n x d
    J <- matrix(0, nrow = n * d, ncol = d * p)
    Da <- D / a
    for ( j in 1:d ) {
      for ( k in 1:d ) {
        w <- Da * za[, k + 1L] * (ha[k + 1L, j] - zh[, j])
        J[ resid_idx[[j]], beta_idx[[k]] ] <-  -w * ax
      }
    }
    J
  }

  reg2 <- function(a, y, ha, x, xxinv, d, D, ylogy) {
    ya <- CompositionalPR::alfa(y, a)
    ax <- a * x
    ini <- as.vector( xxinv %*% crossprod(x, ya) )
    suppressWarnings({
      mod <- minpack.lm::nls.lm(par = ini, fn = reg, jac = jac, ya = ya, ax = ax, a = a, ha = ha, d = d, D = D,
                                control = minpack.lm::nls.lm.control(maxiter = 1024) )
    })
    be <- matrix(mod$par, ncol = d)
    est <- cbind( 1, exp(x %*% be) )
    est <- est/Rfast::rowsums(est)
    kl <- sum( ( y * log(est) )[y > 0] )
    if ( !is.finite(kl) )  kl <-  -1e+100   ## the fit failed, so this alpha must not be selected
    ylogy - kl
  }

  x <- model.matrix(y ~., data.frame(x) )
  D <- dim(y)[2]
  d <- D - 1  ## dimensionality of the simplex
  ha <- t( Compositional::helm(D) )
  if ( min(y) == 0 ) a <- c(0.0001, a[2])

  ha <- t( Compositional::helm(D) )
  xxinv <- solve( crossprod(x) )
  ylogy <- sum( y * log(y), na.rm = TRUE )   ## constant part of the KL, computed once

  runtime <- proc.time()
  opt <- optimize(reg2, a, y = y, ha = ha, x = x, xxinv = xxinv, d = d, D = D, ylogy = ylogy)
  a <- opt$minimum
  kld <- opt$objective
  runtime <- proc.time() - runtime
  res <- CompositionalPR::alfa.reg(y = y, x = x[, -1, drop = FALSE], a = a, xnew = xnew)
  res$runtime <- res$runtime + runtime
  res$alfa <- a
  res$kld <- kld
  res
}



