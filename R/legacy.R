# Internal functions kept from the research code of the paper (tree building
# with compaction, R versions of the moves, MRF prior, selection metrics and
# plots of the simulation study). They are not exported; brs_tree() replaces
# matnode() and expmat() for building the trees used by the sampler.

# abundance_plot
# Heatmap of a count matrix on the log scale, samples by phylotypes.
# @param count_matrix: samples by taxa count matrix
# @param title: plot title
abundance_plot <- function(count_matrix, title = ""){
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("please ensure the ggplot2 package is installed")
  ss = count_matrix
  # coordinates
  xyz = cbind(expand.grid(1:dim(ss)[1], 1:dim(ss)[2]), as.vector(ss), as.vector(ss) > 0)
  names(xyz) = c("Sample.ID","Phylotype","Counts","Presence")
  print(ggplot2::ggplot(xyz, ggplot2::aes(y = .data$Sample.ID, x = .data$Phylotype, fill = log(.data$Counts))) +
          ggplot2::geom_raster() + ggplot2::theme_bw() + ggplot2::ggtitle(title))
}

# matnode
# Turns a taxonomic assignment matrix into node index matrices. M1 numbers
# every node of the redundant tree, M2 numbers the trimmed tree in which nodes
# with a single child are merged with that child. Also returns the parent
# vector of each version.
# @param M: taxonomic assignment matrix, one row per leaf, one column per rank
matnode <- function(M){
  p <- nrow(M)
  L <- ncol(M)

  #check if the finest level has unique taxa
  if(length(unique(M[,1])) < p){
    stop("the first level has overlapping taxa \n")
  }

  #check if M is really a tree
  for(j in 1:(L-1)){
    uniqid <- unique(M[,j])
    for(k in 1:length(uniqid)){
      if(length(unique(M[M[,j]==uniqid[k], j+1])) > 1){
        stop("the input matrix does not have a tree structure!")
      }
    }
  }

  if(length(unique(M[, L])) != 1){
    #if the last level is not all equal, add a root node
    M <- cbind(M, rep(1, p))
    L <- L+1
  }

  M1 <- M   # node index matrix, indices run from 1 to the number of nodes
  M1[, 1] <- c(1:p)
  for(j in 2:L){
    M1[,j] <-  match(M[,j], unique(M[,j]), nomatch = 0)
    #each column contains 1,2,3,... # unique groups; 1st column has 1~p, last column is all 1
    M1[,j] <- M1[,j]+max(M1[,j-1])
    #now the numbers are unique node indices, the last column values should be the total number of nodes in the tree
  }
  total_redun <- M1[1,L]#total number of nodes in the redundant tree
  #convert to a parent node vector
  node_redun <- rep(0, total_redun)

  for(i in 1:(total_redun - 1)){
    #[ind_i,ind_j] = ind2sub(size(M1),find(M1==i,1));
    #[r,c] = ind2sub(size(A), ind)
    ind <- which((M1==i)==1)[1]
    m <- dim(M1)[1]
    ind_i <- ((ind-1) %% m) + 1
    ind_j <- floor((ind-1) / m) + 1
    node_redun[i] <- M1[ind_i,ind_j+1] #the parent of node i is the node index to its right
  }

  # A trimmed/standardized version, parent node vector without redundancy
  M2 <- M   # node index matrix, indices run from 1 to the number of nodes
  M2[,1] <- c(1:p)
  for(j in 2:L){
    M2[,j] <-  match(M[,j], unique(M[,j]), nomatch = 0)
    tempseq <- M2[,j]
    for(k in max(tempseq):1){
      if(length(unique(M2[(tempseq==k), j-1])) == 1){
        tempseq[(which(tempseq==k)==1)] <- 0
        tempseq[tempseq > k] <- tempseq[tempseq > k] - 1
      }
    }
    tempseq[tempseq != 0] <- tempseq[tempseq != 0] + max(M2[, j-1]) #unique new node index
    tempseq[tempseq == 0] <- M2[tempseq == 0, j-1]
    M2[,j] <- tempseq
  }
  total <- M2[1, L]# total #of nodes
  # convert to a parent node vector
  node <- rep(0, total)
  for(i in 1:(total-1)){
    ind <- utils::tail(which((M2==i)==1), n=1)
    m <- dim(M2)[1]
    ind_i <- ((ind-1) %% m) + 1
    ind_j <- floor((ind-1) / m) + 1
    node[i] <- M2[ind_i, ind_j] #the parent of node i is the node index to its right
  }
  return(list(node = node, M2=M2))
}

# treemat
# Function that takes as input compact tree representation and builds adjacency matrix
# @param M2: compact tree representation
# 

treemat <- function(M2){
  # The root is dropped when the last column is constant: it carries no edge.
  if(length(unique(M2[, ncol(M2)])) == 1){
    M2 <- M2[, -ncol(M2)]
  }

  mm <- max(M2)
  pp <- ncol(M2)

  # TT[i, j] is 1 when nodes i and j are adjacent. For every occurrence of node
  # i in M2 the neighbours are the entries immediately to its left, the child,
  # and to its right, the parent; the first and last columns have only one.
  TT <- matrix(0, mm, mm)
  for(i in 1:mm){
    loc <- which(M2 == i, arr.ind=TRUE)
    for(j in 1:nrow(loc)){
      if(loc[j,2]==1){
        TT[i, (M2[loc[j, 1], (loc[j, 2] + 1)])] <- 1
      } else {
        if(loc[j,2]==pp){
          TT[i, (M2[loc[j, 1], (loc[j, 2] - 1)])] <- 1
        } else {
          TT[i, (M2[loc[j, 1], (loc[j, 2] + 1)])] <- 1
          TT[i, (M2[loc[j, 1], (loc[j, 2] - 1)])] <- 1
        }
      }
    }
  }
  return(TT)
}

# ancmat
# Function that takes as input compact tree representation and builds ancestors matrix
# @param M2: compact tree representation
# 

ancmat <- function(M2){
  # The root is dropped when the last column is constant: every node descends
  # from it, so that column would be uninformative.
  if(length(unique(M2[, ncol(M2)])) == 1){
    M2 <- M2[, -ncol(M2)]
  }

  mm <- max(M2)
  pp <- ncol(M2)

  # AN[i, j] is 1 when node j is an ancestor of node i. The ancestors of a node
  # are the entries to its right on any row where the node appears, so the
  # first occurrence is enough.
  AN <- matrix(0, mm, mm)
  for(i in 1:mm){
    loc <- which(M2 == i, arr.ind=TRUE)[1,]
    idx <- M2[loc[1], -c(1:loc[2])]

    AN[i, idx] <- 1
  }
  return(AN)
}

# expmat
# Builds the leaf-to-node expansion matrix A from a taxonomic assignment
# matrix. Entry A[j, k] is 1 when node k is an ancestor of leaf j or the leaf
# itself, so that X %*% A turns leaf compositions into the cumulative
# abundance of every node. The root column is dropped because it is constant.
# @param M: taxonomic assignment matrix, one row per leaf, one column per rank
expmat <- function(M){
  mn <- matnode(M)
  node <- mn$node
  M2 <- mn$M2
  p <- nrow(M)

  numall <- length(node)   # number of nodes in the tree
  numint <- numall - p     # number of internal nodes, root included

  A <- matrix(0, p, numall)
  for(j in 1:p){
    parent <- unique(M2[j,])
    A[j, parent] <- 1
  }
  A <- A[,-numall]         # drop the root, whose column is constant
  return(list(A=A))
}

# pgj
# Conditional probability that node j takes value gval under a Markov random
# field prior on the inclusion vector, with intercept mu and interaction
# strength eta.
# @param gamma: current inclusion vector
# @param MRF: neighbourhood matrix
# @param gval: value whose probability is evaluated, 0 or 1
# @param j: node index
# @param mu, eta: intercept and interaction parameter of the field
pgj <- function(gamma, MRF, gval, j, mu = -4, eta = 1.35){
  fgj <- mu + eta * c(MRF[j,]%*%gamma)
  num <- exp(gval*fgj)
  den <- 1 + exp(fgj)
  out <- num/den
  return(out)
}

# mrf_prob
# Normalised inclusion probability of node j under the Markov random field
# prior, that is p(gamma_j = 1) rescaled over the two possible values.
# @param gamma: current inclusion vector
# @param j: node index
# @param MRF: neighbourhood matrix
# @param mu, eta: intercept and interaction parameter of the field
mrf_prob <- function(y, X, gamma, j, MRF, mu = -4, eta = 2.0){
  p1 <- pgj(gamma, MRF, 1, j, mu = mu, eta = eta)
  p0 <- pgj(gamma, MRF, 0, j, mu = mu, eta = eta)
  out <- p1/(p1+p0)
  cat("out: ", out, "\n")
  return(out)
}

# postpred_mpm
# Posterior predictive draw from the median probability model, that is the
# model containing the covariates whose inclusion probability exceeds 0.5.
# With a normal inverse gamma prior the predictive is multivariate t.
# @param x, y: training design matrix and response
# @param xh: design matrix of the points to predict
# @param priors: c(prior scale, a0, b0)
# @param mppi: inclusion probability of each covariate
postpred_mpm <- function(x, y, xh, priors = c(5.0, 0.01, 0.01), mppi){
  n <- nrow(x)
  p <- sum(mppi>.5)
  M <- nrow(xh)

  x <- x[,c(mppi>.5)]
  xh <- xh[,c(mppi>.5)]

  sigma <- priors[1]
  a0 <- priors[2]
  b0 <- priors[3]
  mu0 <- rep(0, p)
  Lambda0 <- diag(sigma, p, p)

  Lambdan <- t(x)%*%x + Lambda0
  mun <- MASS::ginv(Lambdan)%*%(Lambda0%*%mu0 + t(x)%*%y)
  an <- a0 + n/2
  bn <- b0 + .5*(t(y)%*%y + mu0%*%Lambda0%*%mu0 - t(mun)%*%Lambdan%*%mun)
  V <- diag(1, M, M) + xh%*%Lambdan%*%t(xh)
  Sigma <- c(bn/an)*V
  m <- xh%*%mun
  ni <- 2*an

  #yhat <- mvtnorm::rmvt(M, mean = m, sigma = Sigma, df = Inf)

  yhat <- c(mvtnorm::rmvt(1, sigma=Sigma, df=ni)) + c(m)
  #matrix(rep(m, M), ncol=M, byrow=TRUE)
  return(yhat)
}

# loglikelihood
# Gaussian log likelihood. Note that sigma is the variance, not the standard
# deviation.
# @param y: response vector
# @param mu: fitted mean
# @param sigma: error variance
loglikelihood <- function(y, mu, sigma){
  return(sum(stats::dnorm(y, mu, sqrt(sigma), log = TRUE)))
}

# Returns the children of a node in the node index matrix M, or NULL when the
# node is a leaf of the current tree. The children of a node sit one column to
# its left, so a node in the first column, or one whose left entry is zero, has
# no children.
check_children <- function(node, M) {
  indT <- which(M==node, arr.ind = T)
  ch <- c()
  for (c in 1:dim(indT)[1]) {
    if (indT[c, 2] <= 1) {
      return(NULL)
    } else {
      indChild <- indT[c, ] - c(0, 1)
      indChildRow <- indChild[1]
      indChildCol <- indChild[2]
      if (M[indChildRow, indChildCol] == 0) {
        return(NULL)
      } else {
        ch <- c(ch, M[indChildRow, indChildCol])
      }
    }
  }
  return(ch)
}

# For each row of M, returns the parent of the current leaf, that is the second
# non-zero entry of the row. These are the nodes a merge move can collapse.
# Rows with fewer than two active nodes return NA.
leaf_parents <- function(M) {
  lp <- apply(M, 1, function(row) {
    if (all(row == 0)) {
      return(NA)
    }
    nonzero <- which(row != 0)
    if (length(nonzero) >= 2) {
      return(row[nonzero[2]])
    } else {
      return(NA)
    }
  })
  return(lp)
}

# Binary indicator of the nodes that are leaves of the current tree, one entry
# per node. A leaf is the first active node encountered on a row.
current_model_leaf <- function(A) {
  n_col <- ncol(A)
  leaves <- numeric(n_col)
  for (i in 1:nrow(A)) {
    first_leaf <- which(A[i, ] == 1)[1]
    if (!is.na(first_leaf)) {
      leaves[first_leaf] <- 1
    }
  }
  return(leaves)
}

# For each row of M, returns the current leaf when the row still has a
# collapsed node below it, that is a zero entry. These are the nodes a split
# move can expand. Rows that are already fully expanded return NA.
leaf_children <- function(M) {
  lc <- apply(M, 1, function(row) {
    if (!any(row == 0)) {
      return(NA)
    }
    first_nonzero <- which(row != 0)[1]
    if (!is.na(first_nonzero)) {
      return(row[first_nonzero])
    } else {
      return(NA)
    }
  })
  return(lc)
}

# Binary inclusion vector of the current tree, one entry per node: a node is
# active when at least one leaf has it among its ancestors.
current_model <- function(A) {
  res <- as.numeric(colSums(A) > 0)
  return(res)
}

# Returns the siblings of a node, that is the other children of its parent.
# A node in the last column has no parent, so all the nodes at its own level
# count as siblings.
get_siblings <- function(node, M) {
  indNodoT <- which(M==node, arr.ind = T)
  if (dim(indNodoT)[1] == 0) {
    return("Node not found!")
  }
  for (s in dim(indNodoT)[1]) {
    indNodo <- indNodoT[s,]
    indPar <- indNodo + c(0, 1)
    if (indPar[2] > dim(M)[2]) {
      # At the root level there is no parent column to look up.
      Sib <- M[,indNodo[2]]
      return(unique(Sib[Sib != node]))
    } else {
      indParRow <- indPar[1]
      indParCol <- indPar[2]
      NodePar <- M[indParRow, indParCol]
      Sib <- M[M[, indParCol] == NodePar, indNodo[2]]
      return(unique(Sib[Sib != node]))
    }
  }
}

# TRUE when at least one sibling of the node has children of its own. A merge
# is admissible only when this is FALSE, otherwise collapsing the node would
# leave a partially expanded subtree.
check_siblings_children <- function(node, M) {
  sib <- get_siblings(node, M)
  if (length(sib) == 0) {
    return(FALSE)
  }
  for (s in sib) {
    indSib <- which(M==s, arr.ind = T)
    indSib <- indSib[1,]
    indChild <- indSib - c(0, 1)
    if (indChild[2] < 1) {
      return(FALSE)
    } else {
      indChildRow <- indChild[1]
      indChildCol <- indChild[2]
      FindChild <- M[indChildRow, indChildCol]
      if (FindChild != 0) {
        return(TRUE)
      } else {
        return(FALSE)
      }
    }
  }
}

# Counts the rows of M that still contain a collapsed node, that is a zero.
count_rows_with_zero <- function(mat) {
  sum(apply(mat, 1, function(row) any(row == 0)))
}

# move_tree
# Proposes a new tree by expanding or collapsing up to N nodes.
# An "add" move splits a leaf into its children, a "delete" move merges the
# children of a node back into it. Both the current tree (Acurr, Mcurr) and
# the counts of admissible moves before and after the proposal are returned,
# because the Metropolis-Hastings ratio needs the transition probabilities in
# both directions.
# @param Acurr: current leaf-to-node indicator matrix
# @param Mcurr: current node index matrix, zeros mark collapsed nodes
# @param M_fix: node index matrix of the full tree, never modified
# @param N: number of nodes to move
# @param move: "add" to split, "delete" to merge
move_tree <- function(Acurr, Mcurr, M_fix, N, move = "add") {
  # The admissible moves are counted before the proposal as well as after it,
  # so both counts have to be computed outside the branch below.
  # Nodes that can be split: the current leaves that still have a collapsed
  # node below them.
  leafChild <- leaf_children(Mcurr)
  uniq_leaf_c <- unique(stats::na.omit(leafChild))
  numAddOld <- length(uniq_leaf_c)
  # Nodes that can be merged: the parents of the current leaves, minus those
  # whose subtree is not fully collapsed, checked in the loop below.
  leafPar <- leaf_parents(Mcurr)
  uniq_leaf_p <- unique(stats::na.omit(leafPar))
  for (node in uniq_leaf_p) {
    children <- check_children(node, Mcurr)
    for (ch in children) {
      if (check_siblings_children(ch, Mcurr) | length(check_children(ch, Mcurr)) > 0) {
        uniq_leaf_p <- uniq_leaf_p[uniq_leaf_p != node]
      }
    }
  }
  numDeleteOld <- length(uniq_leaf_p)

  if (move == "add") {
    # With no expandable node there is nothing to split. With exactly one the
    # choice is forced, otherwise N nodes are drawn uniformly at random.
    if (numAddOld != 0) {
      if (numAddOld == 1) {
        samp <- uniq_leaf_c
      } else {
        depths <- sapply(uniq_leaf_c, function(j) {
          idx <- which(apply(Mcurr[,ncol(Mcurr):1], 2, function(col) j %in% col))
          if (length(idx) == 0) return(NA_integer_) else return(min(idx))
        })
        depths <- stats::na.omit(depths)
        samp <- sample(uniq_leaf_c, N, replace = FALSE)
      }
      # Each sampled node is expanded by writing its children into M and
      # switching the corresponding entries of A on.
      for (elem in samp) {
        newSampind <- which(M_fix==elem, arr.ind = T)
        idxrow <- newSampind[,1]
        # One column to the left of the node: that is where its children sit.
        colM <- (newSampind[,2]-1)[1]
        idxcol <- M_fix[idxrow, colM]
        figli <- M_fix[which(leafChild %in% elem), colM]
        Mcurr[idxrow, colM] <- idxcol
        for (i in 1:length(idxrow)) {
          Acurr[idxrow[i], idxcol[i]] <- 1
        }
      }
    } else {print("No leaf children!")}
  } else if (move == "delete") {
    # Same logic as the split move: nothing to do when no node can be merged,
    # a forced choice when only one can, otherwise N nodes drawn at random.
    if (numDeleteOld != 0) {
      if (numDeleteOld == 1) {
        samp <- uniq_leaf_p
      } else {
        depths <- sapply(uniq_leaf_p, function(j) {
          idx <- which(apply(Mcurr[,ncol(Mcurr):1], 2, function(col) j %in% col))
          if (length(idx) == 0) return(NA_integer_) else return(min(idx))
        })
        depths <- stats::na.omit(depths)
        samp <- sample(uniq_leaf_p, N, replace = FALSE)
      }
      # Each sampled node is collapsed by zeroing its children in M and
      # switching the corresponding entries of A off.
      for (elem in samp) {
        newSampind <- which(M_fix == elem, arr.ind = T)
        idxrow <- newSampind[,1]
        colM <- (newSampind[,2] - 1)[1]
        idxcol <- M_fix[idxrow, colM]
        colM <- newSampind[1,2] - 1
        Mcurr[idxrow, colM] <- 0
        for (i in 1:length(idxrow)) {
          Acurr[idxrow[i], idxcol[i]] <- 0
        }
      }
    }
  }
  else {stop("Error: The provided move is invalid. Allowed moves are 'add' and 'delete'.")}
  # The admissible moves are recounted on the proposed tree: the ratio of the
  # two counts gives the transition probabilities of the proposal.
  leafChild <- leaf_children(Mcurr)
  uniq_leaf_c <- unique(stats::na.omit(leafChild))
  numAdd <- length(uniq_leaf_c)
  leafPar <- leaf_parents(Mcurr)
  uniq_leaf_p <- unique(stats::na.omit(leafPar))
  for (node in uniq_leaf_p) {
    children <- check_children(node, Mcurr)
    for (ch in children) {
      if (check_siblings_children(ch, Mcurr) | length(check_children(ch, Mcurr)) > 0) {
        uniq_leaf_p <- uniq_leaf_p[uniq_leaf_p != node]
      }
    }
  }
  numDelete <- length(uniq_leaf_p)
  aD <- count_rows_with_zero(M_fix)
  return(list(Acurr, Mcurr, numAdd - aD, numDelete, numAddOld - aD, numDeleteOld))
}

# hierarchical_mppi_threshold
# Turns the leaf-level inclusion probabilities into a binary selection over
# the whole tree, respecting the hierarchy.
# 
# The probabilities are propagated from the leaves towards the root. At each
# node the children are pooled: with use_max = FALSE the pooled value is their
# sum, with use_max = TRUE it is their maximum. When the pooled value clears
# the threshold the children are selected, otherwise the mass is carried up to
# the parent and the decision is deferred to the coarser level. This keeps the
# selection coherent, in the sense that a node is never selected while its
# parent is left out.
# 
# Note that a node index appears once per leaf that descends from it, so the
# unique indices are extracted before the propagation.
# @param mppi_leaf: inclusion probability of each leaf
# @param M: node index matrix
# @param threshold: cut-off applied to the pooled probability
# @param use_max: pool the children by maximum instead of by sum
hierarchical_mppi_threshold <- function(mppi_leaf, M, threshold = 0.5, use_max = FALSE) {
  nodes <- unique(c(M))
  n_nodes <- length(nodes)

  node2idx <- stats::setNames(1:n_nodes, nodes)
  idx2node <- nodes

  node_level <- rep(NA, n_nodes)
  names(node_level) <- nodes
  children <- list()
  parents <- list()
  nlev <- ncol(M)

  for (lev in 1:nlev) {
    unique_in_lev <- unique(M[, lev])
    node_level[as.character(unique_in_lev)] <- lev
  }

  for (lev in 2:nlev) {
    for (i in 1:nrow(M)) {
      parent <- M[i, lev]
      child <- M[i, lev-1]
      p_char <- as.character(parent)
      c_char <- as.character(child)

      if (!p_char %in% names(children)) {
        children[[p_char]] <- character(0)
      }
      if (!c_char %in% children[[p_char]]) {
        children[[p_char]] <- c(children[[p_char]], c_char)
      }

      if (!c_char %in% names(parents)) {
        parents[[c_char]] <- character(0)
      }
      if (!p_char %in% parents[[c_char]]) {
        parents[[c_char]] <- c(parents[[c_char]], p_char)
      }
    }
  }

  values <- stats::setNames(rep(0, n_nodes), nodes)

  root_nodes <- unique(M[, nlev])
  non_root_nodes <- setdiff(nodes, root_nodes)

  if (length(mppi_leaf) != length(non_root_nodes)) {
    stop("Error: mppi_leaf must have length equal to the number of non-root nodes")
  }

  values[as.character(non_root_nodes)] <- mppi_leaf

  I <- stats::setNames(rep(0, n_nodes), nodes)

  get_ancestors <- function(node) {
    anc <- character(0)
    current <- node
    while (current %in% names(parents)) {
      current <- parents[[current]][1]
      anc <- c(anc, current)
    }
    return(anc)
  }

  levels <- sort(unique(node_level), decreasing = FALSE)

  for (lev in levels) {
    nodes_at_lev <- names(node_level)[node_level == lev]
    if (lev != 1) {
      for (node in nodes_at_lev) {
        child_nodes <- as.numeric(children[[node]])
        child_values <- values[child_nodes]
        if (use_max) {
          agg_val <- max(child_values)
        } else {
          agg_val <- mean(child_values)
        }
        if (agg_val < threshold) {
          values[node] <- values[node] + agg_val
        } else {
          values[as.numeric(children[[node]])] <- agg_val
        }
      }
    }
  }
  values[length(values)] <- 1.0

  for (node in 1:(n_nodes-1)) {
    if (values[node] >= threshold) {
      idxAnc <- get_ancestors(node)
      values[idxAnc] <- 1.0
    }
  }
  I <- as.integer(values >= threshold)
  return(list(values = values, I = I))
}

# selection metrics TPR, FPR, and MCC
confusion_matrix <- function(beta_true, beta_sel) {

  TP <- FP <- FN <- TN <- 0
  lb <- length(beta_true)
  for (i in 1:lb) {
    # TP
    if (beta_true[i] == 1 & beta_sel[i] == 1) {
      TP <- TP + 1
    } else if (beta_true[i] == 0 & beta_sel[i] == 1) {
      FP <- FP + 1
    } else if (beta_true[i] == 1 & beta_sel[i] == 0) {
      FN <- FN + 1
    } else if (beta_true[i] == 0 & beta_sel[i] == 0) {
      TN <- TN + 1
    }
  }

  mat <- matrix(0, nrow = 2, ncol = 2, dimnames = list("Actual" = c("Positive", "Negative"),
                                                       "Predicted" = c("Positive", "Negative")))
  # TP FN
  # FP TN
  mat[1,1] <- TP
  mat[1,2] <- FN
  mat[2,1] <- FP
  mat[2,2] <- TN

  return(mat)
}

# sel_met
# True positive rate, false positive rate and Matthews correlation from a
# confusion matrix. Degenerate tables, which occur at the extreme thresholds,
# return zero rather than NaN.
# @param conf_mat: two by two table produced by confusion_matrix
sel_met <- function(conf_mat) {
  TP <- conf_mat[1, 1]
  FN <- conf_mat[1, 2]
  FP <- conf_mat[2, 1]
  TN <- conf_mat[2, 2]

  TPR <- if ((TP + FN) > 0) TP / (TP + FN) else 0
  FPR <- if ((FP + TN) > 0) FP / (FP + TN) else 0

  denom <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  MCC <- if (denom > 0) {
    (TP * TN - FP * FN) / denom
  } else {
    0
  }

  return(list(tpr = TPR, fpr = FPR, mcc = MCC))
}

# plot_roc_curves
# Overlays the ROC curves of all replicates and adds the pointwise mean curve.
# @param FPR_mat, TPR_mat: thresholds by replicates matrices of ROC coordinates
# @param n_points_smooth: grid size used to interpolate the mean curve
# @param curve_color, curve_alpha, curve_size: styling of the single curves
# @param mean_color, mean_size: styling of the mean curve
plot_roc_curves <- function(FPR_mat, TPR_mat,
                            n_points_smooth = 200,
                            curve_color = "blue", curve_alpha = 0.3, curve_size = 0.5,
                            mean_color = "red", mean_size = 1.2) {

  n_replicas <- ncol(TPR_mat)
  curves_list <- list()

  for (i in 1:n_replicas) {
    x <- c(0, FPR_mat[, i], 1)
    y <- c(0, TPR_mat[, i], 1)

    ord <- order(x)
    x <- x[ord]
    y <- y[ord]

    df_unique <- stats::aggregate(y ~ x, data = data.frame(x = x, y = y), FUN = mean)

    spline_fit <- stats::splinefun(df_unique$x, df_unique$y, method = "monoH.FC")
    x_smooth <- seq(0, 1, length.out = n_points_smooth)
    y_smooth <- spline_fit(x_smooth)

    y_smooth[1] <- 0
    y_smooth[length(y_smooth)] <- 1

    curves_list[[i]] <- data.frame(x = x_smooth, y = y_smooth, curve = i)
  }

  df_all <- do.call(rbind, curves_list)

  df_mean <- stats::aggregate(y ~ x, data = df_all, FUN = mean)

  df_mean$y[1] <- 0
  df_mean$y[nrow(df_mean)] <- 1

  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("please ensure the ggplot2 package is installed")
  ggplot2::ggplot() +
    ggplot2::geom_line(data = df_all, ggplot2::aes(x = .data$x, y = .data$y, group = .data$curve),
              color = curve_color, alpha = curve_alpha, linewidth = curve_size) +
    ggplot2::geom_line(data = df_mean, ggplot2::aes(x = .data$x, y = .data$y),
              color = mean_color, linewidth = mean_size) +
    ggplot2::labs(x = "FPR", y = "TPR") +
    ggplot2::theme_minimal()
}

# plot_metric_boxplot
# Boxplot of a performance metric across replicates, one box per method.
# @param metric_mat: methods by replicates matrix
# @param method_names: labels of the methods, in row order
# @param x_label, y_label: axis labels
plot_metric_boxplot <- function(metric_mat,
                                method_names = NULL,
                                x_label = "Method",
                                y_label = "Metric",
                                colors = NULL) {

  n_methods <- nrow(metric_mat)
  n_replicas <- ncol(metric_mat)

  if (is.null(method_names)) {
    method_names <- paste0("Method_", 1:n_methods)
  }

  okabe_ito <- c(
    "#E69F00", "#56B4E9", "#009E73", "#F0E442",
    "#0072B2", "#D55E00", "#CC79A7", "#000000"
  )

  if (is.null(colors)) {
    if (n_methods <= length(okabe_ito)) {
      colors <- okabe_ito[1:n_methods]
    } else {
      colors <- grDevices::colorRampPalette(okabe_ito)(n_methods)
    }
  } else {
    if (length(colors) != n_methods) {
      stop("The number of colors must be equal to the number of methods.")
    }
  }

  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("please ensure the ggplot2 package is installed")
  df_long <- data.frame(Method = factor(rep(method_names, times = n_replicas),
                                        levels = method_names),
                        Value = as.vector(metric_mat))

  ggplot2::ggplot(df_long, ggplot2::aes(x = .data$Method, y = .data$Value, fill = .data$Method)) +
    ggplot2::geom_boxplot(alpha = 0.7, outlier.color = "black") +
    ggplot2::scale_fill_manual(values = colors) +
    ggplot2::labs(x = x_label, y = y_label) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "none")
}

# compute_auc
# Area under a ROC curve given as a set of (FPR, TPR) points, by the
# trapezoidal rule.
# @param FPR: false positive rates
# @param TPR: true positive rates
compute_auc <- function(FPR, TPR) {
  # Anchor the curve at (0,0) and (1,1) so that it spans the whole square.
  FPR <- c(0, FPR, 1)
  TPR <- c(0, TPR, 1)

  # Sorted by FPR and then by TPR, so that ties on the x axis are traversed
  # upwards and the trapezoids are not computed on a crossing path.
  ord <- order(FPR, TPR)
  FPR <- FPR[ord]
  TPR <- TPR[ord]

  auc <- sum((FPR[-1] - FPR[-length(FPR)]) * (TPR[-1] + TPR[-length(TPR)]) / 2)

  return(auc)
}

# level_prior
# Prior on the level splitting probabilities, as implemented in MCMC.cpp. An
# active node is split (all its children active) with probability pi_l, l the
# depth of its children (l = 1 for the children of the root, which are always
# active, so pi_1 does not enter the posterior); pi_l is shared by all the splits
# into level l and pi_l ~ Beta(kappa exp(-tau l), kappa (1 - exp(-tau l))), with
# prior mean exp(-tau l). Requires an uncompacted node index matrix (every node in
# a single column, leaves in the first column, root removed), as the sampler
# does. Useful to report or check the hyperparameters.
# @param M: node index matrix, root column removed
# @param tau: decay rate across levels; tau = -log(p0) / l_max gives prior mean
#   p0 for the splits into the deepest level
# @param kappa: concentration kappa_0 of the Beta prior
# @return list with the depth of every node and, for every level l, the number
#   of nodes at depth l, the number of nodes whose split opens level l (internal
#   nodes at depth l - 1, or the root for l = 1), the two Beta parameters and the
#   prior mean
level_prior <- function(M, tau, kappa) {
  L <- ncol(M)
  depth <- integer(max(M))
  for (j in seq_len(L)) depth[M[, j]] <- L - j + 1L
  internal <- unique(as.vector(M[, -1]))
  l <- seq_len(L)
  m <- exp(-tau * l)
  n_split <- c(1L, tabulate(depth[internal], L)[-L])
  list(node_depth = depth,
       levels = data.frame(level = l, n_nodes = tabulate(depth, L),
                           n_splitting_nodes = n_split,
                           alpha = kappa * m, beta = kappa * (1 - m), prior_mean = m))
}


# check_rhat_convergence
# Summarises a vector of R-hat values: reports the proportion below the
# threshold and declares convergence when that proportion reaches the target.
# @param rhat_vector: R-hat value of every monitored parameter
# @param threshold: value below which a parameter counts as converged
# @param target_proportion: proportion required to declare convergence
# @param plot_hist: draw the histogram of the R-hat values
check_rhat_convergence <- function(rhat_vector, threshold = 1.1, target_proportion = 0.95, plot_hist = TRUE) {
  converged_proportion <- mean(rhat_vector < threshold, na.rm = TRUE)

  has_converged <- converged_proportion >= target_proportion

  cat("Proportion of R-hat values below threshold:", round(converged_proportion, 4), "\n")
  if (has_converged) {
    cat("CONVERGENCE ACHIEVED: At least", target_proportion * 100, "% of R-hat values are below", threshold, "\n")
  } else {
    cat("CONVERGENCE NOT ACHIEVED: Less than", target_proportion * 100, "% of R-hat values are below", threshold, "\n")
  }

  if (plot_hist) {
    graphics::hist(rhat_vector,
         main = "Distribution of R-hat Values",
         xlab = "R-hat",
         col = "lightblue",
         breaks = 20)
    graphics::abline(v = threshold, col = "red", lwd = 2)
    graphics::legend("topright",
           legend = paste("Threshold =", threshold),
           col = "red",
           lwd = 2,
           bty = "n")
  }

  invisible(list(
    converged_proportion = converged_proportion,
    has_converged = has_converged,
    threshold = threshold,
    target_proportion = target_proportion
  ))
}
