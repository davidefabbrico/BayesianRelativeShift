#' BRS_Gaussian
#' R interface to the Gaussian sampler. Fills in the empty matrices that the
#' C++ code expects when Z, Xnew or Znew are absent, then calls the compiled
#' sampler.
#' @param y: response vector
#' @param X: node level design matrix, that is the leaf compositions times A
#' @param Z: non-compositional covariates, NULL when there are none
#' @param A: leaf-to-node expansion matrix
#' @param M: node index matrix, root column removed
#' @param priors: c(c_beta, c_theta, a_sigma, b_sigma, alpha0, beta0); when
#'   adaptive_levels = FALSE every level splitting probability has prior
#'   Beta(alpha0, beta0); alpha0 and beta0 are ignored otherwise
#' @param N: number of nodes moved at each tree proposal; must be 1
#' @param num_iter, num_burn, num_thin: chain length, burn-in and thinning
#' @param Xnew, Znew: design matrices of the test set, NULL for no prediction
#' @param method_ols: use the OLS based update of the regression coefficients
#' @param gprior, g: use a g-prior on the compositional block, with factor g;
#'   g defaults to the sample size
#' @param adaptive_levels, tau, kappa: depth dependent prior on the subtree. An
#'   active node is split (all its children active) with probability pi_l, l the
#'   depth of its children (l = 1 for the children of the root, which are always
#'   active); pi_l is shared by all the splits into level l and
#'   pi_l ~ Beta(kappa exp(-tau l), kappa (1 - exp(-tau l))). kappa is kappa_0 of
#'   the paper and tau = -log(p0) / l_max. pi is integrated out in the tree update.
#' @param adaptive_moves, lambda: depth dependent probability of a split move
#' @param pb: show the progress bar
#' @param init_minimal: start the chain from the coarsest tree (only the
#'   children of the root active) instead of the full tree
#' @param store_trees: keep the matrices A and M of every saved draw (Gaussian
#'   only; set to FALSE for large trees, the draws of the tree are in model)
#' @return a list; besides the draws of the tree (model), of the coefficients
#'   on the leaves of the current tree (beta), of theta and sigma, it contains
#'   pi (draws of the level splitting probabilities from their full conditional
#'   given the tree, one column per level), level (depth of every node) and parent
#'   (parent of every node, -1 for the children of the root). M must describe
#'   an uncompacted tree: nodes with a single child are kept.
BRS_Gaussian <- function(y, X, Z = NULL, A, M, priors = c(5.0, 10.0, 2.0, 2.0, 1.0, 1.0), 
                         N = 1, num_iter, num_burn, num_thin, 
                         Xnew = NULL, Znew = NULL, method_ols = TRUE,
                         gprior = FALSE, g = NULL,
                         adaptive_levels = TRUE, tau = 0.5, kappa = 1,
                         adaptive_moves = TRUE, lambda = 1, pb = TRUE,
                         init_minimal = FALSE, store_trees = TRUE) {
  
  n <- dim(X)[1]
  
  if (is.null(g)) g <- n
  
  if (is.null(Z)) {
    Z <- matrix(0, n, 0)
  }
  if (is.null(Xnew)) {
    Xnew <- matrix(0, n, 0)
  }
  if (is.null(Znew)) {
    Znew <- matrix(0, n, 0)
  }
  
  results <- relativeShiftMCMC_gaussian_cpp(y = y, X = X, Z = Z, A, M, priors = priors, 
                                            N = N, num_iter = num_iter, num_burn = num_burn, 
                                            num_thin = num_thin, 
                                            Xnew = Xnew, Znew = Znew, use_method_ols = method_ols,
                                            gprior = gprior, g = g,
                                            adaptive_levels = adaptive_levels, tau = tau, 
                                            kappa = kappa, adaptive_moves = adaptive_moves, 
                                            lambda = lambda, pb = pb,
                                            init_minimal = init_minimal,
                                            store_trees = store_trees)
  return(results)
}


#' BRS_Binary
#' R interface to the binary sampler, which augments the model with
#' Polya-Gamma latent variables. Arguments match BRS_Gaussian, except that the
#' prior vector is shorter because there is no error variance, and that the
#' Polya-Gamma sampler is passed in from R.
#' @param priors: c(c_beta, c_theta, a_pi, b_pi); a_pi and b_pi are used only
#'   when adaptive_levels = FALSE (Beta(a_pi, b_pi) prior of every level splitting
#'   probability). The output has the same structure as BRS_Gaussian (beta on
#'   the leaves of the current tree, pi per level).
#' @param details: store the full posterior draws instead of their means
#' @param rpg_func: function drawing the Polya-Gamma variables
BRS_Binary <- function(y, X, Z = NULL, A, M, priors = c(5.0, 10.0, 2.0, 2.0, 1.0, 1.0), 
                       N = 1, num_iter, num_burn, num_thin, 
                       Xnew = NULL, Znew = NULL, adaptive_levels = TRUE, tau = 0.5, kappa = 1,
                       adaptive_moves = TRUE, lambda = 1, details = TRUE, pb = TRUE, rpg_func = BayesLogit::rpg,
                       init_minimal = FALSE) {
  
  n <- dim(X)[1]
  if (is.null(Z)) {
    Z <- matrix(0, n, 0)
  }
  if (is.null(Xnew)) {
    Xnew <- matrix(0, n, 0)
  }
  if (is.null(Znew)) {
    Znew <- matrix(0, n, 0)
  }
  
  results <- relativeShiftMCMC_binary_cpp(y = y, X = X, Z = Z, A, M, priors = priors, 
                                          N = N, num_iter = num_iter, num_burn = num_burn, 
                                          num_thin = num_thin, 
                                          Xnew = Xnew, Znew = Znew,
                                          adaptive_levels = adaptive_levels, tau = tau, 
                                          kappa = kappa, adaptive_moves = adaptive_moves, 
                                          lambda = lambda, details = details, pb = pb, rpg_func = rpg_func,
                                          init_minimal = init_minimal)
  return(results)
}