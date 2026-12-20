cv.alfareg <- function( y, x, a = seq(0.1, 1, by = 0.1), nfolds = 10, folds = NULL, ncores = 1 ) {
  ## y is the compositional data (dependent variable)
  ## x is the independent variables
  ## a is a range of values of alpha
  ## nfolds is the number of folds for the K-fold cross validation
  ## nc is how many cores you want to use, default value is 1. They are used inside alfa.reg2()
  if ( min(y) == 0 )  a <- a[a > 0]
  la <- length(a)
  n <- dim(y)[1]
  ina <- 1:n
  x <- model.matrix( y~., data = as.data.frame(x) )
  x <- x[, -1, drop = FALSE]
  if ( is.null(folds) )  folds <- Compositional::makefolds(ina, nfolds = nfolds, stratified = FALSE)
  nfolds <- length(folds)
  kula <- matrix(nrow = nfolds, ncol = la)

  apa <- proc.time()
  for ( i in 1:nfolds ) {
    xtest <- x[ folds[[ i ]], , drop = FALSE]
    ytest <- y[ folds[[ i ]], , drop = FALSE]
    xtrain <- x[ -folds[[ i ]], , drop = FALSE]
    ytrain <- y[ -folds[[ i ]], , drop = FALSE]
    ## all values of alpha at once, in parallel if nc > 1
    mod <- CompositionalPR::alfa.reg2(ytrain, xtrain, a, xnew = xtest, ncores = ncores)
    for ( j in 1:la ) {
      yest <- mod[[ j ]]$est
      kl <- ytest * log(ytest / yest)
      kl[ is.infinite(kl) ] <- NA
      kula[i, j] <- sum(kl, na.rm = TRUE) / dim(yest)[1]
    }
  }

  kl <- Rfast::colmeans(kula)
  opt <- c( min(kl), a[ which.min(kl) ] )
  names(opt) <- c( "KLD", "alpha")
  apa <- proc.time() - apa

  list(runtime = apa, perf = kl, opt = opt)
}
