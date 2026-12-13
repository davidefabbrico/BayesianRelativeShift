# Convergence diagnostics.

#' Run several chains and check their convergence
#'
#' Runs several chains of [BRS_Gaussian()] or [BRS_Binary()] on the same data,
#' alternately started from the coarsest tree and from the full tree, and
#' compares them. Chains started from opposite trees that reach the same
#' posterior probabilities of inclusion are a strong sign of convergence.
#'
#' @param family `"gaussian"` or `"binomial"`.
#' @param n_chains Number of chains (at least 2).
#' @param seed Base seed; chain \eqn{k} uses `seed + k`.
#' @param starts Starting trees, recycled over the chains: `"minimal"` (only
#'   the children of the root active) or `"full"` (every node active).
#' @param ... Arguments passed to [BRS_Gaussian()] or [BRS_Binary()] (`y`, `X`,
#'   `A`, `M`, `num_iter`, `num_burn`, ...). `init_minimal` is set by this
#'   function.
#' @return A list with the fits (`chains`), the starting tree of each chain,
#'   the TCPPI pooled over the chains and the diagnostics: acceptance rates,
#'   R-hat of the log-likelihood, of the number of active nodes and of the
#'   number of groups of taxa (and of the error variance for a continuous
#'   response), the largest difference of a TCPPI between two chains and the
#'   mean difference between the chains started from the two trees.
#' @export
run_multiple_chains <- function(family = c("gaussian", "binomial"), n_chains = 4,
                                seed = 1, starts = c("minimal", "full"), ...) {
  family <- match.arg(family)
  if (n_chains < 2) stop("at least two chains are needed")
  starts <- rep(match.arg(starts, several.ok = TRUE), length.out = n_chains)
  minimal <- starts == "minimal"
  fit <- if (family == "gaussian") BRS_Gaussian else BRS_Binary
  chains <- lapply(seq_len(n_chains), function(k) {
    set.seed(seed + k)
    fit(..., init_minimal = minimal[k])
  })
  args <- list(...)
  keep <- (args$num_burn + 1):args$num_iter
  tree <- node_structure(chains[[1]]$M)
  n_groups <- function(model) apply(model, 1, function(g) length(selected_groups(g, tree)))
  tcppi <- sapply(chains, function(ch) colMeans(ch$model))
  diag <- list(
    acceptance = sapply(chains, `[[`, "acceptance_rate"),
    rhat_loglik = compute_rhat(lapply(chains, function(ch) as.numeric(ch$ll)[keep])),
    rhat_n_active = compute_rhat(lapply(chains, function(ch) rowSums(ch$model))),
    rhat_n_groups = compute_rhat(lapply(chains, function(ch) n_groups(ch$model))),
    tcppi_max_abs_diff = max(apply(tcppi, 1, function(v) diff(range(v)))),
    tcppi_mean_abs_diff_minimal_vs_full =
      if (any(minimal) && any(!minimal))
        mean(abs(rowMeans(tcppi[, minimal, drop = FALSE]) -
                 rowMeans(tcppi[, !minimal, drop = FALSE]))) else NA_real_)
  if (family == "gaussian")
    diag$rhat_sigma2 <- compute_rhat(lapply(chains, function(ch) as.numeric(ch$sigma)))
  list(chains = chains, starts = starts, tcppi = rowMeans(tcppi), diagnostics = diag)
}

#' Potential scale reduction factor (R-hat)
#'
#' R-hat of a scalar quantity across chains, computed with
#' `posterior::rhat()`. Values close to 1 (below about 1.05) indicate that the
#' chains agree. Returns 1 for a quantity that is zero in every draw of every
#' chain (for instance the coefficient of a node that is never selected).
#'
#' @param samples List of chains, one numeric vector each (same length).
#' @return The R-hat value.
#' @examples
#' set.seed(1)
#' compute_rhat(list(rnorm(500), rnorm(500)))
#' @export
compute_rhat <- function(samples) {
  if (!is.list(samples)) stop("samples must be a list of MCMC chains")
  if (all(vapply(samples, function(ch) all(ch == 0), logical(1)))) return(1.0)
  r <- posterior::rhat(do.call(cbind, lapply(samples, as.numeric)))
  if (!is.finite(r)) return(1.0)
  r
}

# Effective sample size of one scalar quantity across chains (posterior
# package). Returns the total number of draws for a quantity that is zero in
# every draw.
compute_ess <- function(samples, method = c("bulk", "tail", "mean", "sd", "median")) {
  method <- match.arg(method)
  if (!is.list(samples)) stop("samples must be a list of MCMC chains")
  n_total <- sum(lengths(samples))
  if (all(vapply(samples, function(ch) all(ch == 0), logical(1)))) return(n_total)
  x <- do.call(cbind, lapply(samples, as.numeric))
  e <- switch(method, bulk = posterior::ess_bulk(x), tail = posterior::ess_tail(x),
              mean = posterior::ess_mean(x), sd = posterior::ess_sd(x),
              median = posterior::ess_median(x))
  if (!is.finite(e)) n_total else e
}
