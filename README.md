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

```r
# install.packages("devtools")
devtools::install_github("davidefabbrico/BayesianRelativeShift")
```

The sampler is written in C++ through `Rcpp`, so a working compiler toolchain is required
(Rtools on Windows, Xcode command line tools on macOS). The binary model additionally uses
`BayesLogit` for the Pólya-Gamma draws.

## Quick start

The two entry points are `BRS_Gaussian` for continuous responses and `BRS_Binary` for
binary ones. Both take the compositional design matrix `X`, the ancestral-path matrix `A`
and the compact tree representation `M`, which encode the taxonomy.

```r
library(BayesianRelativeShift)

# simulate a compositional design with a taxonomy
dat <- gendata_scenario(n = 200, p = 100, scenario = 1, family = "gaussian")

fit <- BRS_Gaussian(
  y        = dat$y,
  X        = dat$x,
  A        = dat$A,
  M        = dat$M2,
  num_iter = 10000,
  num_burn = 5000,
  num_thin = 5,
  Xnew     = dat$xtest
)
```

For a binary response the call is the same, with `family = "binomial"` in the data
generation and `BRS_Binary` in place of `BRS_Gaussian`.

```r
dat <- gendata_scenario(n = 200, p = 100, scenario = 1, family = "binomial")

fit <- BRS_Binary(
  y        = dat$y,
  X        = dat$x,
  A        = dat$A,
  M        = dat$M2,
  num_iter = 10000,
  num_burn = 5000,
  num_thin = 5
)
```

## Main arguments

| Argument | Meaning |
| --- | --- |
| `y`, `X` | response and compositional design matrix, rows of `X` summing to one |
| `Z` | optional matrix of non-compositional covariates |
| `A`, `M` | ancestral-path matrix and compact representation of the taxonomic tree |
| `priors` | prior hyperparameters, `c(c_beta, c_theta, a_sigma, b_sigma, alpha0, beta0)` |
| `N` | number of nodes involved in a single split or merge move |
| `num_iter`, `num_burn`, `num_thin` | length of the chain, burn-in and thinning |
| `Xnew`, `Znew` | optional test matrices, for out-of-sample prediction |
| `adaptive_levels`, `tau`, `kappa` | depth-dependent prior on the node inclusion probabilities |
| `adaptive_moves`, `lambda` | adaptive split and merge probabilities |
| `gprior`, `g` | $g$-prior on the coefficients, Gaussian model only |

## Output

Both functions return a list with the posterior draws of the regression coefficients
(`beta`), of the non-compositional coefficients (`theta`), of the node inclusion
probabilities (`pi`) and, in the Gaussian case, of the error variance (`sigma`). The visited
trees are returned in `M` and `A`, the accepted moves in `move` and `accept`, the
log-likelihood trace in `ll` and the out-of-sample predictions in `ypred` when a test set is
supplied.

## Utilities

The package also provides helpers used in the paper, among them `gendata_scenario` for
simulating compositional data with a taxonomy, `matnode` and `ancmat` for building `M` and
`A` from a taxonomy table, `hierarchical_mppi_threshold` for summarising the selected tree
through the tree-constrained posterior probabilities of inclusion, `tree_plot` and
`tree_plot_minimal` for visualising it, and `confusion_matrix`, `sel_met` and
`compute_auc` for evaluating selection performance.

## Reference

If you use this package, please cite

> Fabbrico, D., Pedone, M., Argiento, R., Di Renzo, L., Amedei, A. and Stingo, F. C.
> Bayesian Relative-Shift Regression.
