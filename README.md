# BayesianRelativeShift

Bayesian Relative-Shift regression for compositional covariates with a taxonomic tree.

`BayesianRelativeShift` fits a fully Bayesian regression model in which the covariates are
compositions, that is non-negative vectors whose entries sum to one, and in which a known
taxonomic tree is used to decide at which resolution the covariates should enter the model.
The model works directly on the raw proportions, so no log-ratio transformation is needed
and each coefficient keeps its interpretation on the compositional scale, measuring the
effect of increasing one component while decreasing a reference component. The taxonomic
resolution is not fixed in advance but selected jointly with the regression coefficients by
a Metropolis-within-Gibbs sampler that explores the space of valid subtrees through local
split and merge moves. Continuous and binary responses are both supported.

## Installation

The repository is not yet an installable R package (the `Rcpp` export files are still
the template ones). Until it is, compile the sampler and source the R code directly:

```r
Rcpp::sourceCpp("src/MCMC.cpp")
source("R/samplerCpp.R")
source("R/utils.R")
```

The sampler is written in C++ through `Rcpp`/`RcppArmadillo`, so a working compiler
toolchain is required (Rtools on Windows, Xcode command line tools on macOS). The binary
model additionally uses `BayesLogit` for the Pólya-Gamma draws.

## Quick start

The two entry points are `BRS_Gaussian` for continuous responses and `BRS_Binary` for
binary ones. Both take the node-level design matrix `X %*% A` (the leaf compositions
times the ancestral-path matrix `A`, so that each column is the total relative abundance
of the taxa below a node), the matrix `A` itself and the node index matrix `M` (one row
per leaf, leaves in the first column, root column removed). The tree must be
*uncompacted*: nodes with a single child are kept as separate nodes.

```r
library(BayesianRelativeShift)

# simulate a compositional design with a taxonomy
dat <- gendata_scenario(n = 200, p = 100, scenario = 1, family = "gaussian")

M <- dat$M2[, -ncol(dat$M2)]          # drop the root column
fit <- BRS_Gaussian(
  y        = dat$y - mean(dat$y),     # no intercept: centre the response
  X        = dat$x %*% dat$A,
  A        = dat$A,
  M        = M,
  num_iter = 10000,
  num_burn = 5000,
  num_thin = 5,
  Xnew     = dat$xtest %*% dat$A,
  tau      = -log(0.15) / ncol(M),     # prior mean 0.15 for the splits into the deepest level
  kappa    = nrow(M) / length(unique(as.vector(M[, -1]))),  # kappa_0 = leaves / internal nodes
  adaptive_moves = FALSE
)
```

For a binary response the call is the same, with `family = "binomial"` in the data
generation and `BRS_Binary` in place of `BRS_Gaussian`.

```r
dat <- gendata_scenario(n = 200, p = 100, scenario = 1, family = "binomial")

fit <- BRS_Binary(
  y        = dat$y,
  X        = dat$x %*% dat$A,
  A        = dat$A,
  M        = dat$M2[, -ncol(dat$M2)],
  num_iter = 10000,
  num_burn = 5000,
  num_thin = 5
)
```

## Main arguments

| Argument | Meaning |
| --- | --- |
| `y`, `X` | response and node-level design matrix `X %*% A` (leaf compositions summing to one, times `A`) |
| `Z` | optional matrix of non-compositional covariates |
| `A`, `M` | ancestral-path matrix and node index matrix of the (uncompacted) taxonomic tree, root removed |
| `priors` | prior hyperparameters, `c(c_beta, c_theta, a_sigma, b_sigma, alpha0, beta0)`; `alpha0`, `beta0` are used only when `adaptive_levels = FALSE` |
| `N` | number of nodes involved in a split or merge move; must be 1 |
| `num_iter`, `num_burn`, `num_thin` | length of the chain, burn-in and thinning |
| `Xnew`, `Znew` | optional test matrices, for out-of-sample prediction |
| `adaptive_levels`, `tau`, `kappa` | depth-dependent prior on the subtree: an active node is split (all its children active) with probability pi_l, l the depth of its children (l = 1 for the children of the root, always active); a split is a single Bernoulli event whatever the number of children, as in Duan, Clancy and Szczesniak (2016); pi_l is shared by all the splits into level l, pi_l ~ Beta(kappa exp(-tau l), kappa (1 - exp(-tau l))), and is integrated out in the tree update |
| `init_minimal` | start the chain from the coarsest tree (only the children of the root active) instead of the full tree |
| `store_trees` | keep `A` and `M` of every saved draw (Gaussian only; `FALSE` for large trees) |
| `adaptive_moves`, `lambda` | adaptive split and merge probabilities |
| `gprior`, `g` | $g$-prior on the coefficients, Gaussian model only |

## Output

Both functions return a list with the posterior draws of the visited trees (`model`, one
column per node), of the regression coefficients on the leaves of the current tree
(`beta`; the coefficient of the original leaf i is `(A %*% beta)[i]`), of the
non-compositional coefficients (`theta`) and, in the Gaussian case, of the error variance
(`sigma`). `pi` holds draws of the level splitting probabilities from their full conditional given the tree (one column per level); `level`
and `parent` give the depth and the parent of every node. The Gaussian sampler also returns
the matrices `M` and `A` of every saved draw when `store_trees = TRUE`. The accepted moves
are in `move` and `accept`, the log-likelihood trace in `ll` and the out-of-sample
predictions in `ypred` when a test set is supplied.

## Utilities

The package also provides helpers used in the paper, among them `gendata_scenario` for
simulating compositional data with a taxonomy, `matnode` and `expmat` for building `M` and
`A` from a taxonomy table (note: the trimming of single-child nodes in `matnode` is not
reliable; use trees without compaction), `level_prior` for the Beta prior of the level
splitting probabilities, `run_multiple_chains` for convergence diagnostics on chains started from
the minimal and the full tree, `hierarchical_mppi_threshold` for summarising the selected tree
through the tree-constrained posterior probabilities of inclusion, `tree_plot` and
`tree_plot_minimal` for visualising it, and `confusion_matrix`, `sel_met` and
`compute_auc` for evaluating selection performance.

## Reference

If you use this package, please cite

> Fabbrico, D., Pedone, M., Argiento, R., Di Renzo, L., Amedei, A. and Stingo, F. C.
> Bayesian Relative-Shift Regression.
