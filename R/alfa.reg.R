alfa.reg <- function(y, x, a, xnew = NULL, yb = NULL) {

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

  runtime <- proc.time()

  if ( abs(a) <= 1e-5 )  a <- 0
  if ( min(y) == 0  &  a <= 0 )  stop("With zero values in y, the value of a must be positive.")
  x <- model.matrix( ~., data.frame(x) )
  ax <- a * x
  D <- dim(y)[2]
  d <- D - 1  ## dimensionality of the simplex

  if ( is.null( colnames(x) ) ) {
    p <- dim(x)[2] - 1
    namx <- c("constant", paste("X", 1:p, sep = "") )
  } else  namx <- c("constant", colnames(x)[-1] )
  if ( is.null( colnames(y) ) ) {
    namy <- paste("Y", 2:D, sep = "")
  } else  namy <- colnames(y)[-1]

  if ( a == 0 ) {
    ## z(mu) = ilr(mu) = [0, x %*% be] %*% t(H) is linear in be, so the least
    ## squares fit is the OLS of alr(y) on x (exact, no iterations)
    if ( is.null(yb) ) {
      ya <- Compositional::alfa(y, 0)$aff
    } else  ya <- yb   ## must be alfa(y, 0)$aff, i.e. the ilr
    y0 <- ya %*% Compositional::helm(D)   ## back to clr
    y0 <- y0[, -1] - y0[, 1]              ## alr
    be <- solve( crossprod(x), crossprod(x, y0) )
    be <- matrix(be, ncol = d)
    est <- cbind( 1, exp(x %*% be) )
    est <- est / rowSums(est)
    dev <- sum( ( ya - Compositional::alfa(est, 0)$aff )^2 )

  } else {
    if ( is.null(yb) )  {
      ya <- Compositional::alfa(y, a)$aff
    } else  ya <- yb
    ha  <- t( Compositional::helm(D) )
    ini <- as.vector( solve(crossprod(x), crossprod(x, ya) ) )
    suppressWarnings({
      mod <- minpack.lm::nls.lm(par = ini, fn = reg, jac = jac, ya = ya, ax = ax, a = a, ha = ha,
                                d = d, D = D, control = minpack.lm::nls.lm.control(maxiter = 1024) )
    })
    be <- matrix(mod$par, ncol = d)
    dev <- mod$deviance
  }  ## end if (a == 0)

  runtime <- proc.time() - runtime

  est <- NULL
  if ( !is.null(xnew) ) {
    if ( is.vector(xnew) )  xnew <- matrix(xnew, ncol = dim(x)[2] - 1)
    xnew <- model.matrix(~., data = as.data.frame(xnew) )
    est <- cbind( 1, exp(xnew %*% be) )
    est <- est/Rfast::rowsums(est)
  }

  colnames(be) <- namy
  rownames(be) <- namx

  list(runtime = runtime, be = be, dev = dev, est = est)
}
