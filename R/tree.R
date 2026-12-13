# Taxonomic trees: construction from a taxonomy table and node structure.

#' Build the taxonomic tree used by the sampler
#'
#' Turns a taxonomy table (one row per taxon, one column per rank) into the
#' objects required by [BRS_Gaussian()] and [BRS_Binary()]: the node index
#' matrix `M` and the ancestral-path matrix `A`.
#'
#' The tree is kept *uncompacted*: a node with a single child (for instance a
#' genus with a single species) is a separate node. This is what the sampler
#' expects; with `chain_aware = TRUE` (the default of the samplers) these
#' nodes are always split and do not enter the prior, so the result is the same
#' as working on the compacted tree while keeping the taxonomic depths.
#'
#' Groups are identified by their whole path to the root, so the same label at
#' a given rank under two different parents (for instance an `"unclassified"`
#' genus in two families) gives two different nodes.
#'
#' @param taxonomy A matrix or data frame with one row per taxon (the leaves of
#'   the tree, in the same order as the columns of the composition matrix) and
#'   one column per taxonomic rank. Entries are group labels. Missing values
#'   are not allowed: give unclassified taxa an explicit label.
#' @param finest_first Logical. `TRUE` (default) if the first column is the
#'   finest rank (the leaves themselves) and the last the coarsest; `FALSE` for
#'   the usual Kingdom-to-Species order, which is then reversed.
#'
#' @return An object of class `brs_tree`, a list with
#' \describe{
#'   \item{M}{integer node index matrix, \eqn{p \times L}{p x L}: row \eqn{i}
#'     lists the nodes on the path from leaf \eqn{i} (first column) to the
#'     children of the root (last column). The root is not included.}
#'   \item{A}{integer ancestral-path matrix, \eqn{p \times d}{p x d}:
#'     `A[i, v] = 1` when node `v` is leaf `i` or one of its ancestors, so that
#'     `X %*% A` gives the total abundance below every node. Columns are named
#'     after the nodes.}
#'   \item{node_labels}{label of every node (the entry of the taxonomy table).}
#'   \item{parent, depth, children, leaves_of}{parent (0 for the children of
#'     the root), depth (1 for the children of the root), children and leaves
#'     of every node.}
#'   \item{n_levels}{number of levels below the root, \eqn{L}.}
#' }
#' @examples
#' tax <- data.frame(species = paste0("s", 1:6),
#'                   genus   = c("g1", "g1", "g2", "g2", "g3", "g3"),
#'                   family  = c("f1", "f1", "f1", "f1", "f2", "f2"))
#' tree <- brs_tree(tax)
#' tree$M
#' colnames(tree$A)
#' @export
brs_tree <- function(taxonomy, finest_first = TRUE) {
  tax <- as.matrix(taxonomy)
  if (!finest_first) tax <- tax[, rev(seq_len(ncol(tax))), drop = FALSE]
  if (anyNA(tax)) stop("the taxonomy table contains missing values")
  p <- nrow(tax)
  if (anyDuplicated(tax[, 1]))
    stop("the first (finest) column must identify the taxa uniquely")
  L <- ncol(tax)
  # Key of every group: its label and those of all its ancestors.
  keys <- tax
  if (L > 1) for (j in (L - 1):1) keys[, j] <- paste(tax[, j], keys[, j + 1], sep = "\r")
  # A root above the coarsest rank, unless that rank is already a single group.
  has_root <- length(unique(keys[, L])) == 1
  M1 <- matrix(0L, p, L)
  M1[, 1] <- seq_len(p)
  if (L > 1) for (j in 2:L) M1[, j] <- match(keys[, j], unique(keys[, j])) + max(M1[, j - 1])
  labels <- unlist(lapply(seq_len(L), function(j) tax[!duplicated(M1[, j]), j]))
  if (has_root) {
    M1 <- M1[, -L, drop = FALSE]
    labels <- labels[-length(labels)]
  }
  if (ncol(M1) == 0) stop("the taxonomy has a single rank: there is nothing to select")
  d <- max(M1)
  A <- matrix(0L, p, d)
  for (i in seq_len(p)) A[i, M1[i, ]] <- 1L
  colnames(A) <- labels
  rownames(A) <- tax[, 1]
  storage.mode(M1) <- "integer"
  out <- c(list(M = M1, A = A, node_labels = labels), node_structure(M1))
  class(out) <- "brs_tree"
  out
}

#' @export
print.brs_tree <- function(x, ...) {
  cat("Taxonomic tree for BRS:", nrow(x$M), "leaves,", x$d, "nodes below the root,",
      x$n_levels, "levels\n")
  n_single <- sum(lengths(x$children) == 1)
  cat("Nodes with a single child:", n_single, "\n")
  cat("Nodes per level:", paste(tabulate(x$depth, x$n_levels), collapse = " "), "\n")
  invisible(x)
}

# Parent, depth, children and leaf sets of every node, read from an
# uncompacted node index matrix M (leaves in the first column, root removed).
node_structure <- function(M) {
  d <- max(M)
  L <- ncol(M)
  parent <- integer(d)
  depth  <- integer(d)
  for (j in seq_len(L)) {
    nodes <- M[, j]
    parent[nodes] <- if (j < L) M[, j + 1] else 0L
    depth[nodes]  <- L - j + 1L
  }
  # In an uncompacted tree a node appears at most once per row of M, so the
  # rows where it appears are exactly its leaves.
  leaves_of <- unname(split(rep(seq_len(nrow(M)), times = L),
                            factor(as.vector(M), levels = seq_len(d))))
  children  <- lapply(seq_len(d), function(v) which(parent == v))
  list(parent = parent, depth = depth, leaves_of = leaves_of,
       children = children, top = which(parent == 0L), d = d,
       n_levels = L, n_leaves = nrow(M))
}

# Checks that M is an uncompacted node index matrix consistent with A.
check_tree <- function(A, M) {
  if (!is.matrix(M) || !is.matrix(A)) stop("A and M must be matrices")
  if (nrow(A) != nrow(M)) stop("A and M must have one row per leaf")
  if (max(M) != ncol(A)) stop("the nodes of M must be the columns of A (1, ..., ncol(A))")
  if (!identical(sort(unique(M[, 1])), seq_len(nrow(M))))
    stop("the first column of M must contain the leaves 1, ..., nrow(M)")
  for (j in seq_len(ncol(M))) {
    if (any(M[, j] %in% M[, -j])) stop("M must be uncompacted: every node in a single column ",
                                       "(build it with brs_tree())")
  }
  invisible(TRUE)
}

# Group label of every original leaf: the leaf of the selected tree above it.
leaf_partition <- function(gamma, tree) {
  is_leaf <- gamma == 1 & vapply(tree$children, function(ch)
    length(ch) == 0 || all(gamma[ch] == 0), logical(1))
  part <- integer(tree$n_leaves)
  for (v in which(is_leaf)) part[tree$leaves_of[[v]]] <- v
  part
}

# Leaves of the tree selected by gamma (the groups of taxa).
selected_groups <- function(gamma, tree) {
  which(gamma == 1 & vapply(tree$children, function(ch)
    length(ch) == 0 || all(gamma[ch] == 0), logical(1)))
}
