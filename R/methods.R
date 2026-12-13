# Methods for the fits of BRS_Gaussian and BRS_Binary.

#' @export
print.brs <- function(x, ...) {
  cat("Bayesian relative-shift regression (", x$family, " response)\n", sep = "")
  cat(nrow(x$model), "saved draws;", nrow(x$M), "leaves,", ncol(x$A), "nodes\n")
  cat("Acceptance rate of the tree moves:", format(x$acceptance_rate, digits = 3), "\n")
  tcppi <- colMeans(x$model)
  tree <- node_structure(x$M)
  cat("Groups of taxa in the median probability tree:",
      length(selected_groups(as.integer(tcppi >= 0.5), tree)), "\n")
  invisible(x)
}

#' Summary of a BRS fit
#'
#' Summarises the selected tree and the coefficients. The selected tree is the
#' median probability tree: the nodes whose tree-constrained posterior
#' probability of inclusion (TCPPI, the posterior probability that the node is
#' active) is at least `threshold`. Since a node can be active only if its
#' parent is, these nodes always form a tree; its leaves are the groups of
#' taxa.
#'
#' @param object A fit returned by [BRS_Gaussian()] or [BRS_Binary()].
#' @param threshold Inclusion threshold of the median probability tree.
#' @param level Probability of the credible intervals.
#' @param ... Unused.
#' @return An object of class `summary.brs`, a list with
#' \describe{
#'   \item{tcppi}{TCPPI of every node.}
#'   \item{groups}{data frame with one row per group of the selected tree:
#'     node, label, depth, number of leaves and TCPPI.}
#'   \item{partition}{group (node index) of every original leaf.}
#'   \item{leaf_coef}{posterior mean and credible interval of the coefficient
#'     of every original leaf (including the mean of `y` for a centred
#'     continuous response).}
#'   \item{theta}{posterior summaries of the coefficients of `Z`.}
#'   \item{sigma2}{posterior summary of the error variance (continuous
#'     response).}
#' }
#' @export
summary.brs <- function(object, threshold = 0.5, level = 0.95, ...) {
  tree <- node_structure(object$M)
  labels <- colnames(object$A)
  if (is.null(labels)) labels <- as.character(seq_len(ncol(object$A)))
  tcppi <- colMeans(object$model)
  names(tcppi) <- labels
  gamma <- as.integer(tcppi >= threshold)
  grp <- selected_groups(gamma, tree)
  groups <- data.frame(node = grp, label = labels[grp], depth = tree$depth[grp],
                       n_leaves = lengths(tree$leaves_of)[grp], tcppi = tcppi[grp],
                       row.names = NULL)
  q <- c((1 - level) / 2, 1 - (1 - level) / 2)
  B <- object$beta %*% t(object$A) + object$ybar
  leaf_coef <- data.frame(leaf = seq_len(nrow(object$A)),
                          label = if (is.null(rownames(object$A))) NA else rownames(object$A),
                          group = leaf_partition(gamma, tree),
                          mean = colMeans(B),
                          lower = apply(B, 2, stats::quantile, q[1], names = FALSE),
                          upper = apply(B, 2, stats::quantile, q[2], names = FALSE),
                          row.names = NULL)
  summ <- function(D) {
    D <- as.matrix(D)
    data.frame(mean = colMeans(D),
               lower = apply(D, 2, stats::quantile, q[1], names = FALSE),
               upper = apply(D, 2, stats::quantile, q[2], names = FALSE))
  }
  theta <- if (is.null(object$theta)) NULL else {
    s <- summ(object$theta)
    rownames(s) <- if (is.null(colnames(object$theta)))
      paste0("Z", seq_len(ncol(object$theta))) else colnames(object$theta)
    s
  }
  sigma2 <- if (object$family == "gaussian") {
    s <- summ(as.numeric(object$sigma)); rownames(s) <- "sigma2"; s
  } else NULL
  out <- list(family = object$family, n_draws = nrow(object$model),
              acceptance_rate = object$acceptance_rate, threshold = threshold,
              level = level, tcppi = tcppi, groups = groups,
              partition = leaf_partition(gamma, tree), leaf_coef = leaf_coef,
              theta = theta, sigma2 = sigma2)
  class(out) <- "summary.brs"
  out
}

#' @export
print.summary.brs <- function(x, digits = 3, ...) {
  cat("Bayesian relative-shift regression (", x$family, " response), ",
      x$n_draws, " saved draws\n", sep = "")
  cat("Acceptance rate of the tree moves:", format(x$acceptance_rate, digits = digits), "\n\n")
  cat("Median probability tree (TCPPI >= ", x$threshold, "): ", nrow(x$groups),
      " groups of taxa\n", sep = "")
  print(utils::head(x$groups[order(x$groups$depth, x$groups$node), ], 20),
        digits = digits, row.names = FALSE)
  if (nrow(x$groups) > 20) cat("... (", nrow(x$groups) - 20, " more)\n", sep = "")
  if (!is.null(x$theta)) {
    cat("\nCoefficients of Z (", 100 * x$level, "% credible intervals):\n", sep = "")
    print(x$theta, digits = digits)
  }
  if (!is.null(x$sigma2)) {
    cat("\nError variance:\n")
    print(x$sigma2, digits = digits)
  }
  cat("\nUse brs_effects() for the relative-shift effects of the groups.\n")
  invisible(x)
}

#' Relative-shift effects of groups of taxa
#'
#' Posterior distribution of the effect of increasing the abundance of a group
#' of taxa by one percentage point while all the other taxa decrease in
#' proportion to their mean abundance. For a group \eqn{G} with mean abundance
#' \eqn{\bar x_G}{xbar_G} the effect is
#' \deqn{\Delta_G = 0.01 \left(\beta_G - \sum_{j \notin G} w_j \beta_j\right),
#' \quad w_j = \bar x_j / (1 - \bar x_G),}{Delta_G = 0.01 (beta_G - sum_{j not
#' in G} w_j beta_j), w_j = xbar_j / (1 - xbar_G),}
#' where \eqn{\beta_G}{beta_G} is the abundance-weighted mean of the leaf
#' coefficients in \eqn{G} (they coincide when \eqn{G} is a group of the
#' current tree). For a continuous response \eqn{\Delta_G}{Delta_G} is a change
#' in the mean of the response, for a binary response a change in the
#' log-odds.
#'
#' @param object A fit returned by [BRS_Gaussian()] or [BRS_Binary()].
#' @param X The compositions used to compute the mean abundances (usually the
#'   data of the fit), one column per leaf.
#' @param nodes Nodes whose effect is computed. `NULL` (default) uses the
#'   groups of the median probability tree.
#' @param threshold Inclusion threshold of the median probability tree.
#' @param level Probability of the credible intervals.
#' @return A data frame with one row per node: node, label, depth, number of
#'   leaves, mean abundance of the group, TCPPI, posterior mean, credible
#'   interval and posterior probability of a positive effect. The draws are in
#'   the attribute `"draws"`.
#' @export
brs_effects <- function(object, X, nodes = NULL, threshold = 0.5, level = 0.95) {
  X <- as.matrix(X)
  if (ncol(X) != nrow(object$A)) stop("X must have one column per leaf")
  tree <- node_structure(object$M)
  labels <- colnames(object$A)
  if (is.null(labels)) labels <- as.character(seq_len(ncol(object$A)))
  tcppi <- colMeans(object$model)
  if (is.null(nodes)) nodes <- selected_groups(as.integer(tcppi >= threshold), tree)
  if (is.character(nodes)) {
    idx <- match(nodes, labels)
    if (anyNA(idx)) stop("unknown node labels: ", paste(nodes[is.na(idx)], collapse = ", "))
    nodes <- idx
  }
  B <- object$beta %*% t(object$A)
  xbar <- colMeans(X)
  q <- c((1 - level) / 2, 1 - (1 - level) / 2)
  draws <- sapply(nodes, function(v) {
    l <- tree$leaves_of[[v]]
    xg <- sum(xbar[l])
    # A group absent from every subject has no abundance weights: its
    # coefficient is then the unweighted mean of its leaves.
    bg <- if (xg > 0) drop(B[, l, drop = FALSE] %*% xbar[l]) / xg else
      rowMeans(B[, l, drop = FALSE])
    w <- xbar
    w[l] <- 0
    w <- w / (1 - xg)
    0.01 * (bg - drop(B %*% w))
  })
  draws <- matrix(draws, ncol = length(nodes))
  colnames(draws) <- labels[nodes]
  out <- data.frame(node = nodes, label = labels[nodes], depth = tree$depth[nodes],
                    n_leaves = lengths(tree$leaves_of)[nodes],
                    mean_abundance = vapply(nodes, function(v) sum(xbar[tree$leaves_of[[v]]]), 0),
                    tcppi = tcppi[nodes], mean = colMeans(draws),
                    lower = apply(draws, 2, stats::quantile, q[1], names = FALSE),
                    upper = apply(draws, 2, stats::quantile, q[2], names = FALSE),
                    p_positive = colMeans(draws > 0), row.names = NULL)
  attr(out, "draws") <- draws
  out
}

#' Predictions from a BRS fit
#'
#' @param object A fit returned by [BRS_Gaussian()] or [BRS_Binary()].
#' @param newX Compositions of the new observations (one column per leaf), or
#'   the node-level matrix `newX %*% A`.
#' @param newZ Other covariates of the new observations, if the model has them.
#' @param type `"response"` (default): posterior mean of the response (of the
#'   probability of a 1 for a binary response); `"link"`: posterior mean of the
#'   linear predictor.
#' @param draws Logical. Return the draws (one column per draw) instead of
#'   their mean.
#' @param ... Unused.
#' @return A vector of predictions, or a matrix of draws.
#' @export
predict.brs <- function(object, newX, newZ = NULL, type = c("response", "link"),
                        draws = FALSE, ...) {
  type <- match.arg(type)
  Xn <- node_design(newX, object$A, "newX")
  eta <- Xn %*% t(object$beta) + object$ybar
  if (!is.null(object$theta)) {
    if (is.null(newZ)) stop("the model has covariates Z: newZ is required")
    eta <- eta + as.matrix(newZ) %*% t(object$theta)
  }
  out <- if (type == "response" && object$family == "binomial") stats::plogis(eta) else eta
  if (draws) out else rowMeans(out)
}

#' Plot the selected tree
#'
#' Draws the taxonomic tree with every node shaded by its tree-constrained
#' posterior probability of inclusion (TCPPI); branches leading to nodes with
#' TCPPI below `threshold` are dotted.
#'
#' @param x A fit returned by [BRS_Gaussian()] or [BRS_Binary()].
#' @param threshold Inclusion threshold of the median probability tree.
#' @param size_node Size of the nodes.
#' @param ... Unused.
#' @return Invisibly, the graph and its layout.
#' @export
plot.brs <- function(x, threshold = 0.5, size_node = 6, ...) {
  M <- cbind(x$M, max(x$M) + 1L)
  tree_plot_minimal(M, c(colMeans(x$model), 1), threshold = threshold,
                    size_node = size_node)
}
