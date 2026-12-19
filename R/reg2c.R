## Internal function behind alfa.reg2c(), ait.reg2c(), bc.reg2c() and chi.reg2c()
## type: 0 = alfa, 1 = ait, 2 = bc, 3 = chi
.reg2c <- function(y, x, a, xnew = NULL, ncores = 1, type) {

  if ( min(y) == 0 )  a <- a[a > 0]   ## the transformations are undefined at zero for a <= 0
  if ( length(a) == 0 )  stop("With zero values in y, at least one value of a must be positive.")

  D <- dim(y)[2]
  if ( type == 0 ) {
    x <- model.matrix(y ~., data.frame(x) )
  } else  x <- model.matrix( ~., data.frame(x) )
  xxinv <- solve( crossprod(x) )

  namx <- c("constant", colnames(x)[-1] )
  if ( is.null( colnames(y) ) ) {
    namy <- paste("Y", 2:D, sep = "")
  } else  namy <- colnames(y)[-1]

  if ( !is.null(xnew) ) {
    if ( is.vector(xnew) )  xnew <- matrix(xnew, ncol = dim(x)[2] - 1)
    xnew <- model.matrix(~., data = as.data.frame(xnew) )
    if ( dim(xnew)[2] != dim(x)[2] )  stop("xnew and x have different numbers of columns.")
    xn <- xnew
  } else  xn <- matrix(0, 0, dim(x)[2])

  ## values this close to zero are treated as zero
  ai <- a
  ai[ abs(a) <= ifelse(type <= 1, 1e-5, 1e-6) ] <- 0

  Y <- as.matrix(y)
  storage.mode(Y) <- "double"
  mod <- .reg2c_cpp(type, Y, x, xxinv, Compositional::helm(D), as.double(ai), xn, as.integer(ncores) )
  info <- sapply(mod, function(m) m$info)
  if ( any(info == -10) )  stop("Non-finite starting values. Check y and x.")
  if ( any(info == -11) )  stop("The C++ code failed, possibly because of insufficient memory.")

  res <- lapply(1:length(a), function(i) {
    be <- mod[[ i ]]$be
    dimnames(be) <- list(namx, namy)
    est <- NULL
    if ( !is.null(xnew) ) {
      est <- mod[[ i ]]$est
      dimnames(est) <- list( rownames(xnew), NULL )
    }
    list(be = be, est = est, dev = mod[[ i ]]$dev)
  })

  list(res = res, a = a, info = info)
}
