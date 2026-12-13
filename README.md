# BayesianRelativeShift

**Bayesian relative-shift regression for compositional covariates on a taxonomic tree.**

`BayesianRelativeShift` fits regression models in which the covariates are
compositions (non-negative vectors that sum to one, such as the relative
abundances of microbial taxa) and the taxa are the leaves of a known taxonomic
tree. The model works directly on the raw proportions, so no log-ratio
transformation or pseudo-count is needed, and the coefficients keep their
interpretation as *relative shifts*: the change in the response when abundance
moves from some taxa to others.

The taxonomic resolution is not fixed in advance. The model selects a subtree
whose leaves are groups of taxa sharing the same coefficient (a whole phylum in
one part of the tree, single genera in another), jointly with the coefficients,
through a Metropolis-within-Gibbs sampler with split and merge moves on the
space of subtrees. The posterior quantifies the uncertainty on the tree as well
as on the effects.

- Continuous responses (`BRS_Gaussian`) and binary responses (`BRS_Binary`,
  through Pólya-Gamma data augmentation).
- Optional non-compositional covariates (for instance clinical variables).
- Sampler written in C++ (`Rcpp`, `RcppArmadillo`).

## Installation

```r
# install.packages("remotes")
remotes::install_github("davidefabbrico/BayesianRelativeShift", build_vignettes = TRUE)
```

A compiler toolchain is required: Rtools on Windows, the Xcode command line
tools on macOS (`xcode-select --install`).

## Quick start

```r
library(BayesianRelativeShift)

# taxonomy table: one row per taxon (same order as the columns of X),
# columns from the finest rank to the coarsest
tree <- brs_tree(taxonomy)

# X: n x p compositions (rows sum to one); y: continuous response
fit <- BRS_Gaussian(y, X, A = tree$A, M = tree$M,
                    num_iter = 20000, num_burn = 10000, num_thin = 10)

summary(fit)              # groups of taxa of the median probability tree
brs_effects(fit, X)       # relative-shift effect of every group
plot(fit)                 # tree with the posterior inclusion probabilities
predict(fit, X_new)       # predictions for new compositions
```

For a binary response use `BRS_Binary()` with the same arguments; other
covariates go in `Z`.

## Tutorial

A complete worked example (simulated data, continuous and binary responses,
effects, convergence checks, prediction) is in the tutorial:

- after installation: `vignette("BRS-tutorial", package = "BayesianRelativeShift")`;
- as a web page: [`docs/tutorial.html`](docs/tutorial.html) (download it and open
  it in a browser, or enable GitHub Pages on the `docs/` folder to view it at
  `https://davidefabbrico.github.io/BayesianRelativeShift/tutorial.html`).

## Main functions

| Function | Purpose |
| --- | --- |
| `brs_tree()` | Build the tree matrices `A` and `M` from a taxonomy table |
| `BRS_Gaussian()`, `BRS_Binary()` | Fit the model to a continuous or binary response |
| `summary()` | Median probability tree (selected groups), posterior inclusion probabilities, coefficients |
| `brs_effects()` | Posterior of the relative-shift effect of groups of taxa |
| `predict()` | Predictions for new compositions |
| `plot()`, `tree_plot_minimal()` | Tree with the posterior inclusion probability of every node |
| `run_multiple_chains()`, `compute_rhat()` | Convergence checks with chains started from opposite trees |
| `brs_hyperparameters()` | Default prior hyperparameters |
| `gendata_scenario()` | Simulated data from the scenarios of the paper |

## The model

For subject $i$ with composition $x_i = (x_{i1}, \dots, x_{ip})$ and other
covariates $z_i$,

$$\eta_i = \sum_{j=1}^p x_{ij}\beta_j + z_i^\top\theta,$$

where $\eta_i$ is the mean of a continuous response or the log-odds of a binary
one. The leaf coefficients are constant within the groups defined by the
leaves of a subtree $T_\gamma$ of the taxonomy. A node of $T_\gamma$ is split
(all its children become active) with probability $\pi_l$, $l$ the depth of its
children, and

$$\pi_l \sim \mathrm{Beta}\big(\kappa_0 e^{-\tau l},\ \kappa_0(1 - e^{-\tau l})\big),$$

so that splitting is less likely deeper in the tree. Nodes with a single child
are always split, since splitting them does not change the groups of taxa.
The default hyperparameters are those of the paper (see
`?brs_hyperparameters`).

The effect reported by `brs_effects()` for a group $G$ is the change in
$\eta$ when the abundance of $G$ increases by one percentage point and all the
other taxa decrease in proportion to their mean abundance.

## Citation

If you use this package, please cite

> Fabbrico, D., Pedone, M., Argiento, R., Di Renzo, L., Amedei, A. and
> Stingo, F. C. *Bayesian Relative-Shift Regression*.

## License

GPL (>= 2)
