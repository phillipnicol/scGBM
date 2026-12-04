#' @export
#'
#' @title scGBM: Model-based dimensionality reduction for single-cell
#' RNA-seq with generalized bilinear models
#'
#' @description Fit a Poisson bilinear model to the single-cell
#' count matrix.
#'
#' @param Y A matrix of UMI counts with genes on rows and cells on columns.
#' @param M The number of latent factors to estimate
#' @param max.iter The maximum number of iterations
#' @param tol The tolerance for convergence (relative difference in objective function)
#' @param subset If NULL, use the entire data to fit the model. If an integer, take a
#' random subsample of cells to fit the loadings. Then project the remaining
#' cells onto those loadings. If a non-random sample is desired, subset can
#' be an integer vector corresponding to the columns that should be used to
#' fit the loadings.
#' @param ncores If subset is not NULL, then ncores specifies the number of cores to use
#' during the projection step.
#' @param infer.beta If FALSE, beta is set to the log of the number of counts per cell.
#' @param return.W If TRUE, the matrix of weights (which is equal to the estimated mean) is returned. This should
#' be FALSE for large datasets since it requires a lot of memory.
#' @param batch An optional factor containing the assignment of cells to known batches.
#' @param time.by.iter If TRUE, the elapsed time (in seconds) is given at each iteration of the algorithm.
#' @param min.iter The minimum number of iterations.
#' @param oos.Y An optional out-of-sample count matrix to compute the log-likelihood on.
#' @param sigma The prior mean for the singular values (this is equivalent to 1/tau in the article).
#' @param order.by.deviance If TRUE, the factors are ordered by the deviance explained by each factor.
#' @param factor.init The initialization method for the factors. Can be either "pearson" (default) or "near-zero".
#'
#' @return A list with components
#' \itemize{
#' \item \code{scores} - A matrix containing the factor scores (weight of each cell for each factor).
#' \item \code{loadings} - A matrix (genes x factors) containing the factor loadings (weight of each cell for each factor).
#' \item \code{V} - A matrix containing the unscaled factor scores.
#' \item \code{U} - Factor loadings. This matrix is identical to \code{loadings} and is included
#' for reverse compatibility.
#' \item \code{D} - A vector containing the singular values (scaling factors)
#' \item \code{alpha} - A matrix containing gene-specific intercepts. The number of columns
#' is set to be equal to the number of batches (by default there are no batches so this is 1).
#' \item \code{beta} - A vector of cell-specific intercepts.
#' \item \code{I} - The number of genes.
#' \item \code{J} - The number of cells.
#' \item \code{W} - The estimated mean (and by properties of the Poisson distribution, also the variance)
#' for each entry of the count matrix.
#' \item \code{obj} - Poisson log-likelihood (up to a constant) at each accepted iteration.
#' \item \code{penalized.obj} - Log-likelihood minus the singular-value penalty at each accepted iteration.
#' }
#'
#' @details scGBM fits the following model to the \eqn{I \times J} count matrix \eqn{Y}:
#' \deqn{Y \sim \text{Poisson}(\mu)}
#' \deqn{\log \mu = \alpha 1_J^T + 1_I \beta^T + U \Sigma V^T}
#' Here \eqn{\alpha} are gene-specific intercepts, \eqn{\beta_j} are cell-specific intercepts, \eqn{U} are the \eqn{I \times M} factor loadings
#' (linear combinations of genes that define factors), and \eqn{V \Sigma} are the \eqn{J \times M} scores for each cell.
#'
#' @author Phillip B. Nicol <philnicol740@gmail.com>
gbm.sc <- function(Y,
                   M,
                   max.iter=100,
                   tol=10^{-4},
                   subset=NULL,
                   ncores=1,
                   infer.beta=FALSE,
                   return.W = TRUE,
                   batch=as.factor(rep(1,ncol(Y))),
                   time.by.iter = FALSE,
                   min.iter=30,
                   oos.Y=NULL,
                   sigma=10,
                   order.by.deviance=TRUE,
                   factor.init = "pearson") {

  #Check validity of input
  gbm.sc.check.valid.input(as.list(environment()))
  if (length(sigma) != 1L || is.na(sigma) || sigma <= 0) stop("sigma must be positive")

  if(!is.null(subset)) {
    out <- gbm.proj.parallel(Y,M,subsample=subset,ncores=ncores,tol=tol,
                             max.iter=max.iter, sigma=sigma,
                             order.by.deviance=order.by.deviance)
    ##Message for users of new version about scores
    message("For users of newer versions (1.0.1+): the `scores` matrix now contains factor scores.")
    return(out)
  }


  I <- nrow(Y); J <- ncol(Y)
  objective <- numeric()
  loglik <- c()
  if(time.by.iter) {
    time <- c()
    start.time <- Sys.time()
  }

  if(!is.null(oos.Y)) {
    ll.oos <- numeric()
  }

  lr <- 1 #Default learning rate is set to 1

  if(!is.factor(batch)) {
    stop("Batch must be encoded as factor.")
  }
  batch <- as.integer(batch)
  nbatch <- max(batch)

  #Precompute relevant quantities
  nz <- which(Y != 0)
  log.csY <- log(colSums(Y))

  #Starting estimate for alpha and W
  betas <- log.csY

  W <- matrix(0, nrow=I, ncol=J)
  log.rsy <- matrix(0,nrow=nbatch,ncol=I)
  for(j in 1:nbatch) {
    log.rsy[j,] <- log(rowSums(Y[,batch==j,drop=FALSE]))
  }
  alphas <- vapply(1:nbatch, FUN.VALUE=numeric(I), function(j) {
    log.rsy[j,]-log(sum(exp(betas[batch==j])))
  })
  betas <- betas + mean(alphas)
  alphas <- alphas - mean(alphas) #Ensure alphas sum to 0
  W <- exp(sweep(alphas[,batch], 2, betas, "+"))

  if(factor.init == "pearson") {
    #Starting estimate of X
    #Z <- (Y-W)/sqrt(W)
    LRA <-  irlba::irlba((Y-W)/sqrt(W),nv=M,nu=M)
    X <- LRA$u %*%(LRA$d*t(LRA$v))
    X <- sqrt(1/W)*X
    #X[X > 8] <- 8
    #X[X < -8] <- -8
    LRA <- irlba::irlba(X,nv=M)
    LRA$d <- sort(rexp(n=M,rate=1/10))
    X <- LRA$u %*% (LRA$d * t(LRA$v))
  } else if(factor.init == "near-zero") {
    LRA <- list()
    LRA$d <- rep(1, M)
    LRA$v <- matrix(rnorm(J*M, sd=10^{-5}), nrow=J, ncol=M)
    LRA$u <- matrix(rnorm(I*M, sd=10^{-5}), nrow=I, ncol=M)
    # Recover the singular values of the tiny random starting matrix.
    qu <- qr(LRA$u)
    qv <- qr(LRA$v)
    core <- svd(qr.R(qu) %*% t(qr.R(qv)))
    LRA <- list(u=qr.Q(qu) %*% core$u, v=qr.Q(qv) %*% core$v, d=core$d)
    X <- LRA$u %*% (LRA$d * t(LRA$v))
  }

  previous.X <- X
  # Keep the weights consistent with the initialization even for max.iter = 0.
  W <- exp(sweep(alphas[,batch,drop=FALSE] + X, 2, betas, "+"))
  for (i in seq_len(max.iter)) {
    alphas <- vapply(seq_len(nbatch), FUN.VALUE=numeric(I), function(j) {
      cells <- batch == j
      log.rsy[j,] - log(rowSums(exp(sweep(X[,cells,drop=FALSE], 2, betas[cells], "+"))))
    })
    shift <- mean(alphas)
    betas <- betas + shift
    alphas <- alphas - shift
    if (infer.beta) {
      betas <- log.csY - log(colSums(exp(alphas[,batch,drop=FALSE] + X)))
    }
    offset <- sweep(alphas[,batch,drop=FALSE], 2, betas, "+")
    W <- exp(offset + X)
    base.ll <- sum(Y[nz] * (offset[nz] + X[nz])) - sum(W)
    base.obj <- base.ll - sum(LRA$d) / sigma
    if (!is.finite(base.obj)) stop("Non-finite objective before the SVD update")

    momentum <- (i - 1) / (i + 2)
    stalled <- FALSE
    repeat {
      step <- lr / max(W)
      candidate <- pgd_irlba(X, previous.X, momentum, step, W, Y, M, sigma)
      next.W <- exp(offset + candidate$X)
      ll <- sum(Y[nz] * (offset[nz] + candidate$X[nz])) - sum(next.W)
      next.obj <- ll - sum(candidate$LRA$d) / sigma
      if (is.finite(next.obj) && next.obj >= base.obj) break

      # Retry at the accepted point before backtracking the step length.
      if (momentum > 0) {
        momentum <- 0
      } else {
        lr <- lr / 2
        if (lr < .Machine$double.eps) {
          # The intercept update was accepted, but no latent update improved it.
          stalled <- TRUE
          candidate <- list(X=X, LRA=LRA)
          next.W <- W
          next.obj <- base.obj
          ll <- base.ll
          warning("SVD line search stalled; retaining the current factors")
          break
        }
      }
    }
    previous.X <- X
    X <- candidate$X
    LRA <- candidate$LRA
    W <- next.W
    loglik[i] <- ll
    objective[i] <- next.obj
    cat("Iteration: ", i, ". Penalized objective=", next.obj, "\n")
    if (time.by.iter) {
      time <- c(time, as.numeric(difftime(Sys.time(), start.time, units="secs")))
      start.time <- Sys.time()
    }
    if (!is.null(oos.Y)) ll.oos[i] <- sum(oos.Y * (offset + X)) - sum(W)
    if (stalled) break
    if (i >= max(2, min.iter) &&
        abs(next.obj - objective[i-1]) <= tol * max(1, abs(objective[i-1]))) break
    lr <- lr * 1.05
    if (i == max.iter) warning("Maximum number of iterations reached; possible non-convergence")
  }

  out <- list(W=W)
  out$V <- LRA$v; rownames(out$V) <- colnames(Y); colnames(out$V) <- 1:M
  out$D <- LRA$d; names(out$D) <- 1:M
  out$U <- LRA$u; rownames(out$U) <- rownames(Y); colnames(out$U) <- 1:M
  out$alpha <- alphas; rownames(out$alpha) <- rownames(Y)
  out$beta <- betas; names(out$beta) <- colnames(Y)
  out$M <- M
  out$I <- nrow(out$W); out$J <- ncol(out$W)
  out$obj <- loglik
  out$penalized.obj <- objective
  if(time.by.iter) {
    out$time <- cumsum(time)
  }

  if(!is.null(oos.Y)) {
    out$ll.oos <- ll.oos
  }

  out <- process.results(out,Y, order.by.deviance)
  if (!return.W) out$W <- NULL

  ##Message for users of new version about scores
  message("For users of newer versions (1.0.1+): the `scores` matrix now contains factor scores, the `V` matrix is UNSCALED scores.")
  return(out)
}

gbm.proj.parallel <- function(Y,M,subsample=2000,min.counts=5,
                              ncores,tol=10^{-4},max.iter=max.iter,
                              order.by.deviance=TRUE, sigma=10) {

  J <- ncol(Y); I <- nrow(Y)
  alphas.full <- log(Matrix::rowSums(Y))
  if(length(subsample)==1) {
    jxs <- sample(1:J,size=subsample,replace=FALSE)
    Y.sub <- Y[,jxs]
  } else {
    Y.sub <- Y[,subsample]
  }
  Y.sub <- as.matrix(Y.sub)
  ixs <- which(rowSums(Y.sub) > 5)
  Y.sub <- Y.sub[ixs,]
  out <- gbm.sc(Y.sub,M=M,tol=tol,max.iter=max.iter,sigma=sigma,
                order.by.deviance = order.by.deviance)

  U <- out$U
  #U <- as.data.frame(U)
  U <- cbind(rep(1,length(ixs)),U)
  colnames(U) <- c("intercept",paste0("U",1:M))
  #alpha <- alphas.full
  alpha <- out$alpha[,1]
  #alpha <- alphas.full[ixs]

  Y <- Y[ixs,]
  V <- matrix(0,nrow=J,ncol=2*M+1)
  split.len <- 200000
  max.iter <- ceiling(J/split.len)
  for(i in 1:max.iter) {
    start <- (i-1)*split.len + 1
    if(i == max.iter) {
      stop <- J
    } else {
      stop <- i*split.len
    }
    V.sub <- parallel::mclapply(start:stop, function(j) {
      cell <- as.vector(Y[,j])
      o <- alpha#+log(sum(cell))
      val <- matrix(rep(0,2*M+1),nrow=1)
      try({
        fit <- fastglm::fastglm(x=U,y=cell,offset=o,
                                family=poisson(),
                                method=3)
        #fit <- glm(cell~0+offset(o)+.,
        #data=U,
        #family=poisson(link="log"))
        val <- matrix(c(fit$coefficients,fit$se[-1]),
                      nrow=1)
      })
      val
    },
    mc.cores = ncores)
    V.sub <- matrix(unlist(V.sub),nrow=stop-start+1,ncol=2*M+1,byrow=TRUE)
    V[start:stop,] <- V.sub
  }
  out$se_scores <- V[,(M+2):(2*M+1)]
  out$scores <- V[,2:(M+1)]
  out$beta <- V[,1]

  alpha <- rep(0, I)
  alpha[ixs] <- out$alpha[,1]
  alpha[-ixs] <- alphas.full[-ixs] - log(sum(exp(out$beta)))
  out$beta <- out$beta + mean(alpha)
  alpha <- alpha - mean(alpha)
  out$alpha <- alpha
  U <- matrix(0, nrow=I,ncol=M)
  U[ixs,] <- out$U
  out$U <- U
  out$V <- NULL #In projection method, don't return V.
  out$loadings <- out$U

  return(out)
}

gbm.sc.check.valid.input <- function(my.args) {
  ### Check count matrix for NA or negative values
  if(sum(is.na(my.args$Y))) {
    stop("Count matrix Y cannot contain NA values.")
  }
  else if(min(my.args$Y) < 0) {
    stop("Count matrix Y cannot contain negative values.")
  }
  ### Check M
  if(my.args$M < 1) {
    stop("M must be >= 1")
  }
}

process.results <- function(gbm,Y,
                            order.by.deviance=TRUE) {
  #Multiplicative identifiability in U, V
  M <- gbm$M
  for(m in 1:M) {
    if(gbm$U[1,m] < 0) {
      gbm$U[,m] <- -1*gbm$U[,m]
      gbm$V[,m] <- -1*gbm$V[,m]
    }
  }

  # Absorb factor means in the intercepts while preserving the fitted means.
  u.mean <- colMeans(gbm$U)
  gbm$beta <- as.vector(gbm$beta + gbm$V %*% (gbm$D * u.mean))
  names(gbm$beta) <- colnames(Y)
  gbm$U <- sweep(gbm$U, 2, u.mean)
  v.mean <- colMeans(gbm$V)
  gbm$alpha <- sweep(gbm$alpha, 1, as.vector(gbm$U %*% (gbm$D * v.mean)), "+")
  gbm$V <- sweep(gbm$V, 2, v.mean)
  shift <- mean(gbm$alpha)
  gbm$beta <- gbm$beta + shift
  gbm$alpha <- gbm$alpha - shift

  if (order.by.deviance) {
    # Likelihood loss from deleting one factor, with other parameters fixed.
    loss <- vapply(seq_len(M), function(m) {
      contribution <- outer(gbm$U[,m], gbm$D[m] * gbm$V[,m])
      sum(Y * contribution + gbm$W * expm1(-contribution))
    }, numeric(1))
    index <- order(loss, decreasing=TRUE)
    gbm$dev.diff <- loss[index]
    gbm$U <- gbm$U[,index,drop=FALSE]
    gbm$V <- gbm$V[,index,drop=FALSE]
    gbm$D <- gbm$D[index]
  }
  gbm$loadings <- gbm$U
  gbm$scores <- sweep(gbm$V, 2, gbm$D, "*")
  return(gbm)
}

pgd_irlba <- function(X, previous.X, momentum, step, W, Y, M, sigma) {
  # Gradient of the local weighted quadratic at the extrapolated point.
  input <- X + step * (Y - W)
  if (momentum > 0) {
    input <- input + momentum * (1 - step * W) * (X - previous.X)
  }
  LRA <- irlba::irlba(input, nv=M)
  LRA$d <- pmax(LRA$d - step / sigma, 0)
  list(X=LRA$u %*% (LRA$d * t(LRA$v)), LRA=LRA)
}
