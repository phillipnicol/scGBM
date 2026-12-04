library(scGBM)

# Compare an accelerated step with an exact, independently formed weighted SVD.
set.seed(47)
Y <- matrix(rpois(120, 3), 12, 10)
X <- matrix(rnorm(120, sd=0.1), 12, 10)
previous <- X + matrix(rnorm(120, sd=0.1), 12, 10)
W <- exp(X)
step <- 0.27 / max(W)
momentum <- 0.6
sigma <- 1.5
Q <- X + momentum * (X - previous)
Z <- X + (Y - W) / W
s <- svd(Q + step * W * (Z - Q))
expected <- s$u[,1:3] %*% (pmax(s$d[1:3] - step/sigma, 0) * t(s$v[,1:3]))
actual <- scGBM:::pgd_irlba(X, previous, momentum, step, W, Y, 3, sigma)
stopifnot(max(abs(expected - actual$X)) < 1e-8)

# The returned parameters, losses, and objective must describe the same fit.
batch <- factor(rep(1:2, each=5))
set.seed(17)
fit <- suppressWarnings(gbm.sc(Y, 3, batch=batch, max.iter=12, infer.beta=TRUE))
eta <- sweep(fit$alpha[,batch], 2, fit$beta, "+") + tcrossprod(fit$U, fit$scores)
ll <- function(x) sum(Y*x - exp(x))
loss <- vapply(1:3, function(k) ll(eta) - ll(eta - outer(fit$U[,k],fit$scores[,k])), numeric(1))
stopifnot(max(abs(eta - log(fit$W))) < 1e-9,
          max(abs(loss - fit$dev.diff)) < 1e-8,
          abs(ll(eta) - tail(fit$obj,1)) < 1e-8,
          abs(ll(eta) - sum(fit$D)/10 - tail(fit$penalized.obj,1)) < 1e-8,
          all(diff(fit$penalized.obj) >= -1e-9),
          all(diff(loss) <= 1e-9), identical(fit$loadings, fit$U))

single <- suppressWarnings(gbm.sc(Y, 1, max.iter=2, order.by.deviance=FALSE,
                                   return.W=FALSE, factor.init="near-zero"))
stopifnot(is.null(single$W), identical(dim(single$scores), c(10L,1L)))

# At the rank-one optimum the Poisson residual equals the nuclear-norm
# subgradient (1/sigma) * v v' / 8. Equal row and column totals fix the offset.
v <- rep(c(-1, 1), each=4)
Y <- 5 + 4 * outer(v,v)
sigma <- 0.5
target <- Y - outer(v,v) / (sigma * length(v))
set.seed(4)
fit <- gbm.sc(Y, 1, sigma=sigma, tol=1e-13, max.iter=600)
stopifnot(max(abs(fit$W - target)) < 1e-5)
