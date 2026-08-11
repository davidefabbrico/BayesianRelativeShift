
BRS_Gaussian <- function(y, X, Z = NULL, A, M, priors = c(5.0, 10.0, 2.0, 2.0, 1.0, 1.0), 
                         N = 1, num_iter, num_burn, num_thin, 
                         Xnew = NULL, Znew = NULL, method_ols = TRUE,
                         gprior = FALSE, g = NULL,
                         adaptive_levels = TRUE, tau = 0.5, kappa = 1,
                         adaptive_moves = TRUE, lambda = 1, pb = TRUE) {
  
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
                                            lambda = lambda, pb = pb)
  return(results)
}


BRS_Binary <- function(y, X, Z = NULL, A, M, priors = c(5.0, 10.0, 2.0, 2.0, 1.0, 1.0), 
                       N = 1, num_iter, num_burn, num_thin, 
                       Xnew = NULL, Znew = NULL, adaptive_levels = TRUE, tau = 0.5, kappa = 1,
                       adaptive_moves = TRUE, lambda = 1, details = TRUE, pb = TRUE, rpg_func = BayesLogit::rpg) {
  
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
                                          lambda = lambda, details = details, pb = pb, rpg_func = rpg_func)
  return(results)
}