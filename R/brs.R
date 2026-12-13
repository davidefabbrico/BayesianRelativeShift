# R interfaces to the samplers of MCMC.cpp.

#' Default hyperparameters of BRS
#'
#' Computes the hyperparameters used in the paper from the tree and the sample
#' size. They are the defaults of [BRS_Gaussian()] and [BRS_Binary()].
#'
#' * Leaf coefficients: \eqn{\beta \sim N(0, \sigma^2 c_\beta I)}{beta ~ N(0,
#'   sigma^2 c_beta I)} with \eqn{c_\beta = n/2}{c_beta = n/2} for a continuous
#'   response, \eqn{\beta \sim N(0, c_\beta I)}{beta ~ N(0, c_beta I)} with
#'   \eqn{c_\beta = 150}{c_beta = 150} for a binary response.
#' * Other covariates: \eqn{\theta \sim N(0, \sigma^2 c_\theta I)}{theta ~ N(0,
#'   sigma^2 c_theta I)} (\eqn{\sigma^2 = 1}{sigma^2 = 1} for a binary
#'   response), \eqn{c_\theta = 10}{c_theta = 10}.
#' * Error variance (continuous response): \eqn{\sigma^2 \sim IG(1, 1)}{sigma^2
#'   ~ IG(1, 1)}.
#' * Tree: an active node is split (all its children become active) with
#'   probability \eqn{\pi_l}{pi_l}, \eqn{l} the depth of its children, and
#'   \eqn{\pi_l \sim Beta(\kappa_0 e^{-\tau l}, \kappa_0 (1 - e^{-\tau l}))}{pi_l ~
#'   Beta(kappa_0 exp(-tau l), kappa_0 (1 - exp(-tau l)))}, with
#'   \eqn{\tau = -\log(p_0) / L}{tau = -log(p0) / L} (prior mean \eqn{p_0} for
#'   the splits into the deepest level) and \eqn{\kappa_0}{kappa_0} the number of
#'   leaves divided by the number of internal non-root nodes (with
#'   `chain_aware = TRUE`, only those with at least two children).
#'
#' @param M Node index matrix (see [brs_tree()]).
#' @param n Number of observations used to fit the model.
#' @param family `"gaussian"` or `"binomial"`.
#' @param p0 Prior mean of the splitting probability of the deepest level.
#' @param chain_aware Logical, see [BRS_Gaussian()].
#' @return A list with `priors` (the vector passed to the sampler), `tau` and
#'   `kappa`.
#' @examples
#' tax <- data.frame(species = paste0("s", 1:6),
#'                   genus   = c("g1", "g1", "g2", "g2", "g3", "g3"),
#'                   family  = c("f1", "f1", "f1", "f1", "f2", "f2"))
#' tree <- brs_tree(tax)
#' brs_hyperparameters(tree$M, n = 100, family = "gaussian")
#' @export
brs_hyperparameters <- function(M, n, family = c("gaussian", "binomial"),
                                p0 = 0.15, chain_aware = TRUE) {
  family <- match.arg(family)
  tree <- node_structure(M)
  internal <- unique(as.vector(M[, -1]))
  if (chain_aware) internal <- internal[lengths(tree$children)[internal] >= 2]
  if (length(internal) == 0) stop("the tree has no internal node to split")
  kappa <- nrow(M) / length(internal)
  tau <- -log(p0) / ncol(M)
  priors <- if (family == "gaussian") c(c_beta = n / 2, c_theta = 10, a_sigma = 1,
                                        b_sigma = 1, alpha0 = 1, beta0 = 1)
            else c(c_beta = 150, c_theta = 10, alpha0 = 1, beta0 = 1)
  list(priors = priors, tau = tau, kappa = kappa)
}

# Node-level design matrix: X can be given as leaf compositions (p columns,
# multiplied by A here) or already as X %*% A (d columns).
node_design <- function(X, A, what = "X") {
  X <- as.matrix(X)
  if (ncol(X) == nrow(A)) {
    rs <- rowSums(X)
    if (any(X < 0) || any(abs(rs - 1) > 1e-6))
      warning("the rows of ", what, " do not look like compositions (non-negative, ",
              "summing to one)")
    return(X %*% A)
  }
  if (ncol(X) == ncol(A)) return(X)
  stop(what, " must have one column per leaf (", nrow(A), ") or per node (", ncol(A), ")")
}

check_mcmc <- function(num_iter, num_burn, num_thin) {
  if (num_burn >= num_iter) stop("num_burn must be smaller than num_iter")
  if (num_thin < 1 || (num_iter - num_burn) %/% num_thin < 1)
    stop("no draw would be saved: check num_iter, num_burn and num_thin")
}

#' Bayesian relative-shift regression
#'
#' Fits the Bayesian relative-shift regression model with a continuous
#' (`BRS_Gaussian`) or binary (`BRS_Binary`) response. The covariates are
#' compositions (non-negative, summing to one) placed on the leaves of a
#' taxonomic tree; the model selects, together with the regression
#' coefficients, the resolution at which every part of the tree enters the
#' model. The leaves of the selected tree are groups of taxa that share the
#' same coefficient.
#'
#' The sampler is a Metropolis-within-Gibbs algorithm. At every iteration a
#' split (all the children of a leaf of the current tree become active) or a
#' merge (the inverse move) is proposed and accepted with a Metropolis-Hastings
#' step in which the coefficients are integrated out (given the Polya-Gamma
#' latent variables for a binary response); the coefficients, the error
#' variance and the splitting probabilities are then drawn from their full
#' conditionals.
#'
#' The model has no intercept: since the compositions sum to one, an
#' intercept is absorbed by the leaf coefficients. For a continuous response,
#' `center = TRUE` (default) centres `y` before fitting and adds its mean back
#' to the predictions and to the leaf coefficients returned by
#' [summary.brs()] and [predict.brs()].
#'
#' @param y Response: numeric vector for `BRS_Gaussian`, 0/1 vector for
#'   `BRS_Binary`.
#' @param X Compositions, \eqn{n \times p}{n x p} with rows summing to one, in
#'   the order of the leaves of the tree. The node-level matrix `X %*% A`
#'   (\eqn{n \times d}{n x d}) is also accepted.
#' @param Z Optional matrix of other (non-compositional) covariates, for
#'   instance clinical variables. Standardising them is advisable.
#' @param A,M Ancestral-path matrix and node index matrix of the tree, as
#'   returned by [brs_tree()]. The tree must be uncompacted.
#' @param num_iter,num_burn,num_thin Number of iterations, burn-in and
#'   thinning. The draws saved are those of iterations `num_burn + 1, ...,
#'   num_iter` every `num_thin`.
#' @param Xnew,Znew Optional test matrices; when given, posterior predictive
#'   draws are returned in `ypred`. Predictions can also be computed later with
#'   [predict.brs()].
#' @param priors Prior hyperparameters: for `BRS_Gaussian`
#'   `c(c_beta, c_theta, a_sigma, b_sigma, alpha0, beta0)`, for `BRS_Binary`
#'   `c(c_beta, c_theta, alpha0, beta0)`; `alpha0`, `beta0` are used only when
#'   `adaptive_levels = FALSE`. `NULL` (default) uses the values of the paper,
#'   see [brs_hyperparameters()].
#' @param tau,kappa Parameters of the prior on the splitting probabilities
#'   (\eqn{\tau}{tau} and \eqn{\kappa_0}{kappa_0}). `NULL` (default) uses the
#'   values of the paper, see [brs_hyperparameters()].
#' @param p0 Prior mean of the splitting probability of the deepest level, used
#'   when `tau = NULL`.
#' @param chain_aware Logical. If `TRUE` (default) nodes with a single child are
#'   always split: splitting them does not change the groups of taxa, so the
#'   data carry no information on them; they do not enter the prior on the
#'   splitting probabilities. Equivalent to compacting the chains of the tree
#'   while keeping the taxonomic depths.
#' @param init_minimal Logical. Start from the coarsest tree (only the children
#'   of the root active, default) or, if `FALSE`, from the full tree.
#' @param center Logical (`BRS_Gaussian` only). Centre the response.
#' @param store_trees Logical (`BRS_Gaussian` only). Keep the matrices `A` and
#'   `M` of every saved draw; the active nodes are always in `model`.
#' @param method_ols,gprior,g (`BRS_Gaussian` only) Update of the coefficients
#'   and optional g-prior on the compositional block (`g` defaults to `n`).
#' @param adaptive_levels Logical. Use the level-dependent prior on the tree
#'   (default). If `FALSE`, every splitting probability has a
#'   `Beta(alpha0, beta0)` prior.
#' @param adaptive_moves,lambda Depth-dependent probabilities of proposing a
#'   split (off by default).
#' @param N Number of nodes changed by a move; must be 1.
#' @param pb Logical. Show a progress bar.
#'
#' @return An object of class `brs`, a list with, among others,
#' \describe{
#'   \item{model}{draws of the active nodes, one row per saved draw and one
#'     column per node; its column means are the tree-constrained posterior
#'     probabilities of inclusion (TCPPI).}
#'   \item{beta}{draws of the coefficients of the leaves of the current tree,
#'     one column per node (zero for the nodes that are not leaves of the
#'     current tree); the coefficient of the original leaf \eqn{i} is
#'     `(A %*% beta)[i]`.}
#'   \item{theta}{draws of the coefficients of `Z` (`NULL` without `Z`).}
#'   \item{sigma}{draws of the error variance (`BRS_Gaussian`).}
#'   \item{pi}{draws of the splitting probabilities, one column per level.}
#'   \item{ll}{log-likelihood at every iteration.}
#'   \item{ypred}{posterior predictive draws for `Xnew`, one column per draw.}
#'   \item{acceptance_rate}{proportion of accepted tree moves.}
#'   \item{hyper, A, M, family, ybar}{settings of the fit, used by the methods.}
#' }
#' @seealso [brs_tree()], [summary.brs()], [brs_effects()], [predict.brs()],
#'   [run_multiple_chains()].
#' @references Fabbrico, D., Pedone, M., Argiento, R., Di Renzo, L., Amedei, A.
#'   and Stingo, F. C. Bayesian Relative-Shift Regression.
#' @examples
#' \donttest{
#' set.seed(1)
#' sim <- gendata_scenario(n = 100, scenario = 1, family = "gaussian")
#' fit <- BRS_Gaussian(sim$y, sim$x, A = sim$tree$A, M = sim$tree$M,
#'                     num_iter = 2000, num_burn = 1000, num_thin = 2, pb = FALSE)
#' summary(fit)
#' }
#' @export
BRS_Gaussian <- function(y, X, Z = NULL, A, M, num_iter, num_burn, num_thin = 1,
                         Xnew = NULL, Znew = NULL, priors = NULL, tau = NULL,
                         kappa = NULL, p0 = 0.15, chain_aware = TRUE,
                         init_minimal = TRUE, center = TRUE, store_trees = FALSE,
                         method_ols = TRUE, gprior = FALSE, g = NULL,
                         adaptive_levels = TRUE, adaptive_moves = FALSE, lambda = 1,
                         N = 1, pb = interactive()) {
  cl <- match.call()
  check_tree(A, M)
  check_mcmc(num_iter, num_burn, num_thin)
  storage.mode(A) <- "integer"
  storage.mode(M) <- "integer"
  y <- as.numeric(y)
  Xn <- node_design(X, A)
  n <- nrow(Xn)
  if (length(y) != n) stop("y and X must have the same number of observations")
  if (anyNA(y) || anyNA(Xn)) stop("missing values are not allowed")
  hp <- brs_hyperparameters(M, n, "gaussian", p0, chain_aware)
  if (is.null(priors)) priors <- hp$priors
  if (is.null(tau)) tau <- hp$tau
  if (is.null(kappa)) kappa <- hp$kappa
  if (is.null(g)) g <- n
  ybar <- if (center) mean(y) else 0
  Z <- if (is.null(Z)) matrix(0, n, 0) else as.matrix(Z)
  if (nrow(Z) != n) stop("Z must have one row per observation")
  Xnew <- if (is.null(Xnew)) matrix(0, n, 0) else node_design(Xnew, A, "Xnew")
  Znew <- if (is.null(Znew)) matrix(0, nrow(Xnew), 0) else as.matrix(Znew)

  res <- relativeShiftMCMC_gaussian_cpp(
    y = as.matrix(y - ybar), X = Xn, Z = Z, A = A, M = M, priors = as.numeric(priors),
    N = N, num_iter = num_iter, num_burn = num_burn, num_thin = num_thin,
    Xnew = Xnew, Znew = Znew, use_method_ols = method_ols, gprior = gprior, g = g,
    adaptive_levels = adaptive_levels, tau = tau, kappa = kappa,
    adaptive_moves = adaptive_moves, lambda = lambda, pb = pb,
    init_minimal = init_minimal, store_trees = store_trees,
    chain_aware = chain_aware)
  if (!is.null(res$ypred)) res$ypred <- res$ypred + ybar
  new_brs(res, cl, "gaussian", A, M, ybar,
          list(priors = priors, tau = tau, kappa = kappa, chain_aware = chain_aware),
          colnames(Z))
}

#' @rdname BRS_Gaussian
#' @param rpg_func Function drawing Polya-Gamma variables, with the interface
#'   of `BayesLogit::rpg`.
#' @export
BRS_Binary <- function(y, X, Z = NULL, A, M, num_iter, num_burn, num_thin = 1,
                       Xnew = NULL, Znew = NULL, priors = NULL, tau = NULL,
                       kappa = NULL, p0 = 0.15, chain_aware = TRUE,
                       init_minimal = TRUE, adaptive_levels = TRUE,
                       adaptive_moves = FALSE, lambda = 1, N = 1,
                       pb = interactive(), rpg_func = BayesLogit::rpg) {
  cl <- match.call()
  check_tree(A, M)
  check_mcmc(num_iter, num_burn, num_thin)
  storage.mode(A) <- "integer"
  storage.mode(M) <- "integer"
  y <- as.numeric(y)
  if (!all(y %in% c(0, 1))) stop("y must be coded 0/1")
  Xn <- node_design(X, A)
  n <- nrow(Xn)
  if (length(y) != n) stop("y and X must have the same number of observations")
  if (anyNA(y) || anyNA(Xn)) stop("missing values are not allowed")
  hp <- brs_hyperparameters(M, n, "binomial", p0, chain_aware)
  if (is.null(priors)) priors <- hp$priors
  if (is.null(tau)) tau <- hp$tau
  if (is.null(kappa)) kappa <- hp$kappa
  Z <- if (is.null(Z)) matrix(0, n, 0) else as.matrix(Z)
  if (nrow(Z) != n) stop("Z must have one row per observation")
  Xnew <- if (is.null(Xnew)) matrix(0, n, 0) else node_design(Xnew, A, "Xnew")
  Znew <- if (is.null(Znew)) matrix(0, nrow(Xnew), 0) else as.matrix(Znew)

  res <- relativeShiftMCMC_binary_cpp(
    y = y, X = Xn, Z = Z, A = A, M = M, priors = as.numeric(priors),
    N = N, num_iter = num_iter, num_burn = num_burn, num_thin = num_thin,
    Xnew = Xnew, Znew = Znew, adaptive_levels = adaptive_levels, tau = tau,
    kappa = kappa, adaptive_moves = adaptive_moves, lambda = lambda,
    details = TRUE, pb = pb, rpg_func = rpg_func, init_minimal = init_minimal,
    chain_aware = chain_aware)
  new_brs(res, cl, "binomial", A, M, 0,
          list(priors = priors, tau = tau, kappa = kappa, chain_aware = chain_aware),
          colnames(Z))
}

new_brs <- function(res, call, family, A, M, ybar, hyper, z_names) {
  res$call <- call
  res$family <- family
  res$A <- A
  res$M <- M
  res$ybar <- ybar
  res$hyper <- hyper
  if (!is.null(colnames(A))) colnames(res$model) <- colnames(res$beta) <- colnames(A)
  if (!is.null(res$theta) && !is.null(z_names)) colnames(res$theta) <- z_names
  class(res) <- "brs"
  res
}
