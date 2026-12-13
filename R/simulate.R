# Simulated data.

# threshold
# Sets to zero the entries of a compositional matrix below t and renormalises
# the rows, mimicking the detection limit of a sequencing experiment. Reports
# the resulting proportion of zeros.
# @param X: compositional matrix, rows summing to one
# @param t: detection threshold
threshold <- function(X, t){
  n <- nrow(X)
  p <- ncol(X)

  X <- diag(1/apply(X, 1, sum), n, n)%*%X
  if((sum(t> apply(X, 1, max)) != 0)){
    stop("Threshold too large, some rows will be truncated to a zero row.")
  }
  if((sum(t > apply(X, 1, min)) == 0)){
    stop("Threshold too small, no zero entries.")
  }
  if(min(X) < 0){
    stop("Input is not non-negative")
  }
  X_t <- X*as.numeric(X >= t)
  X_t <- diag(1/apply(X_t, 1, sum), n, n)%*%X_t

  prop <- mean(apply(matrix(X_t==0, n, p), 1, sum)/p)
  return(X_t)
}

#' Simulate data from the scenarios of the paper
#'
#' Generates compositions on a synthetic tree with 100 leaves and four levels
#' (10 genera, 5 families, 3 orders) and a response from one of the three
#' simulation scenarios of the paper. The compositions are logistic-normal,
#' and the observed ones are truncated at a detection threshold and
#' renormalised; the response is generated from the true compositions.
#'
#' @param n Number of observations (training plus test).
#' @param p Number of leaves; only `p = 100` is supported.
#' @param t Detection threshold applied to the observed compositions.
#' @param prop Proportion of observations in the training set.
#' @param scenario 1, 2 or 3: the true coefficient vector.
#' @param family `"gaussian"` or `"binomial"`.
#' @return A list with the training data (`y`, `x`: observed compositions),
#'   the test data (`ytest`, `xtest`), the true leaf coefficients (`beta`),
#'   the tree (`tree`, as returned by [brs_tree()], and its matrices `A` and
#'   `M2`, the latter with the root column) and the true tree (`true_tree`,
#'   one 0/1 entry per node).
#' @examples
#' set.seed(1)
#' sim <- gendata_scenario(n = 100, scenario = 1)
#' sim$tree
#' @export
gendata_scenario <- function(n = 500, p = 100, t = 0.005, prop = 0.8, scenario = 1,
                             family = "gaussian") {
  if (p != 100) stop("only p = 100 is supported")
  temp <- matrix(stats::rnorm(n*(p-1)), nrow = n, ncol = (p-1))
  temp <- cbind(exp(temp), rep(1, n))
  X_true <- temp/apply(temp, 1, sum)
  X_obs <- threshold(X_true, t)
  X_tree <- NULL
  A <- NULL
  TT <- NULL
  a <- 1:10
  b <- rep(1, 10)
  c <- 1:5
  d <- rep(1, 20)
  taxonomy <- cbind(c(1:100),
                    a%x%b,
                    c%x%d,
                    c(rep(1, 40), rep(2, 40), rep(3, 20)))
  if (scenario == 1) {
    beta <- c(rep(2, 40), rep(-2, 20), rep(1, 20),
              c(1,2,3,4,5,1,2,3,4,5,1,2,3,4,5,1,2,3,4,5))
    binary_true_tree <- c(
      rep(0, 80),
      rep(1, 20),
      rep(0, 8),
      1, 1,
      0, 0, 1, 1, 1,
      1, 1, 1
    )
  } else if (scenario == 2) {
    beta <- c(rep(c(1,2,3,4,5), 4), rep(2, 10),
              rep(c(1,2,3,4,5), 6), rep(-2, 10),
              rep(c(1,2,3,4,5), 6))
    binary_true_tree <- c(
      rep(1, 20),
      rep(0, 10),
      rep(1, 30),
      rep(0, 10),
      rep(1, 48)
    )
  } else if (scenario == 3) {
    beta <- c(rep(0.5, 20), rep(c(0.5,0.6,0.7,0.8,0.9), 2),
              rep(0.2, 10), rep(0.3, 20),
              rep(0.4, 20), rep(c(0.5,0.6,0.7,0.8,0.9), 4))
    binary_true_tree <- c(rep(0, 20), rep(1, 10), rep(0, 10),
                          rep(0, 40), rep(1, 20),
                          0, 0, 1, 1, 0, 0, 0, 0, 1, 1,
                          rep(1, 8))
  } else {
    stop("Invalid scenario number. Choose 1, 2, or 3.")
  }
  A <- expmat(taxonomy)$A
  M2 <- matnode(taxonomy)$M2
  tree <- brs_tree(taxonomy)
  TT <- treemat(M2)
  d <- ncol(TT)
  X_tree <- X_true%*%A
  if (family == "gaussian") {
    signal <- X_true %*% beta
    sigma2 <- stats::var(signal)
    err <- stats::rnorm(n, 0, sqrt(sigma2))
    y <- X_true%*%beta + stats::rnorm(n, 0, sqrt(sigma2))
  } else if (family == "binomial") {
    eta <- X_true %*% beta
    p_y <- 1 / (1 + exp(-eta))
    y <- stats::rbinom(n, size = 1, prob = p_y)
  }
  num_to_select <- round(n * prop)
  random_sample <- sample(1:n, num_to_select)
  return(list(y=y[random_sample], x=X_obs[random_sample,], beta = beta, xnc=temp[random_sample,],
              xt = X_tree[random_sample,], TT = TT, A = A, M2 = M2, ytest=y[-random_sample],
              xtest=X_obs[-random_sample,], xnctest=temp[-random_sample,],
              xttest = X_tree[-random_sample,], true_tree = binary_true_tree,
              tree = tree, taxonomy = taxonomy))
}
