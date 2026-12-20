chi.reg <- function(y, x, a, xnew = NULL, yb = NULL) {

  ## residuals  r = z(y) - z(mu),  stacked column-wise (n*D vector)
  reg <- function(para, ya, x, a, d) {
    be <- matrix(para, ncol = d)
    zz <- cbind( 1, exp(x %*% be) )
    mu <- zz / rowSums(zz)
    ma <- CompositionalPR::chi(mu, a)
    as.vector(ya - ma)
  }

  ## Jacobian of the residuals: an (n*D) x (p*d) matrix, d r / d para.
  ## With mu = closure(mu^a) = softmax(a * eta), mubar = colmeans(mu), c_k = sqrt(D / mubar_k)
  ## and G_ikj = mu_ik (delta_kj - mu_ij):
  ##   d z_ik / d beta_lj = c_k * [ G_ikj x_il - mu_ik / (2 n mubar_k) * sum_m G_mkj x_ml ]
  ## The second term comes from the dependence of the column means on beta.
  ## For a = 0, mu = 1/D and this is the derivative of clr(mu) - 0.5 * colmeans( clr(mu) ).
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

  runtime <- proc.time()

  if ( abs(a) <= 1e-5 )  a <- 0
  if ( min(y) == 0  &  a <= 0 )  stop("With zero values in y, the value of a must be positive.")
  if ( is.null(yb) ) {
    ya <- CompositionalPR::chi(y, a)
  } else  ya <- yb   ## must be CompositionalPR::chi(y, a)

  n <- dim(x)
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

  if ( a == 0 ) {
    ## z(mu) = c * P %*% clr(mu), P = I - 0.5 * J / n, is linear in be. The least squares
    ## problem is then a GLS with weight P'P = I + k * 1 1', and since 1 is in the column
    ## space of x (intercept), GLS = OLS: the fit is the OLS of alr(y) on x (exact).
    ## alr is computed from y, as P acts on the rows and cannot be undone from yb by
    ## column operations.
    be <- solve( crossprod(x), crossprod(x, Compositional::alr(y) ) )
    be <- matrix(be, ncol = d)
    zz <- cbind( 1, exp(x %*% be) )
    dev <- sum( ( ya - CompositionalPR::chi(zz / rowSums(zz), 0) )^2 )

  } else {
    ini <- as.vector( solve(crossprod(x), crossprod(x, ya[, -1]) ) )
    mod <- minpack.lm::nls.lm(par = ini, fn = reg, jac = jac, ya = ya, x = x, a = a, d = d,
                              control = minpack.lm::nls.lm.control(maxiter = 1024) )
    be <- matrix(mod$par, ncol = d)
    dev <- mod$deviance
  }  ## end if (a == 0)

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
