# Functions and MCMC algorithm for Bayesian Relative Shift Regression Model

# Loads the packages the file depends on, offering to install the missing ones.
load_or_install <- function(pkgs) {
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      ans <- readline(
        paste0("Package '", pkg, "' is not installed. Do you want to install it now? [y/n]: ")
      )
      if (tolower(ans) == "y") {
        install.packages(pkg, dependencies = TRUE)
      } else {
        stop(paste("Package", pkg, "is required but not installed. Stopping."))
      }
    }
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}

required_pkgs <- c(
  "BayesLogit",
  "ggplot2",
  "dplyr",
  "tidyr",
  "igraph",
  "posterior",
  "doParallel",
  "progress"
)

load_or_install(required_pkgs)

#' abundance_plot
#' Heatmap of a count matrix on the log scale, samples by phylotypes.
#' @param count_matrix: samples by taxa count matrix
#' @param title: plot title
abundance_plot <- function(count_matrix, title = ""){
  if(!require(ggplot2)){
    stop("please ensure the ggplot2 package is installed")
  }
  ss = count_matrix
  # coordinates
  xyz = cbind(expand.grid(1:dim(ss)[1], 1:dim(ss)[2]), as.vector(ss), as.vector(ss) > 0)
  names(xyz) = c("Sample.ID","Phylotype","Counts","Presence")
  print(ggplot2::ggplot(xyz, ggplot2::aes(y = Sample.ID, x = Phylotype, fill = log(Counts))) +
          ggplot2::geom_raster() + ggplot2::theme_bw() + ggplot2::ggtitle(title))
}

#' threshold
#' Sets to zero the entries of a compositional matrix below t and renormalises
#' the rows, mimicking the detection limit of a sequencing experiment. Reports
#' the resulting proportion of zeros.
#' @param X: compositional matrix, rows summing to one
#' @param t: detection threshold
threshold <- function(X, t){
  n <- nrow(X)
  p <- ncol(X)

  X <- diag(1/apply(X, 1, sum), n, n)%*%X
  if((sum(t> apply(X, 1, max)) != 0)){
    stop("Threshold too large, some rows will be truncated to a zero row.")
  }
  if((sum(t > apply(X, 1, min)) == 0)){
    stop("Threshold too small, no zero entries.")
  }
  if(min(X) < 0){
    stop("Input is not non-negative")
  }
  X_t <- X*as.numeric(X >= t)
  X_t <- diag(1/apply(X_t, 1, sum), n, n)%*%X_t

  prop <- mean(apply(matrix(X_t==0, n, p), 1, sum)/p)
  cat("average zero proportion in each sample", prop, "\n")
  return(X_t)
}

#' gendata_scenario
#' Generates one of the three simulation scenarios: compositional predictors on
#' a synthetic four level tree, and a response built from a scenario specific
#' coefficient vector. Returns the train and test splits, the tree structures
#' A, M2 and TT, and the set of nodes that are active in the data generating
#' process.
#' @param n: number of observations
#' @param p: number of leaves
#' @param t: detection threshold applied to the observed compositions
#' @param prop: proportion of observations assigned to the training set
#' @param scenario: 1, 2 or 3, selecting the coefficient vector
#' @param family: "gaussian" or "binomial"
gendata_scenario <- function(n = 500, p = 100, t = 0.005, prop = 0.8, scenario = 1,
                             family = "gaussian") {
  temp <- matrix(rnorm(n*(p-1)), nrow = n, ncol = (p-1))
  temp <- cbind(exp(temp), rep(1, n))
  X_true <- temp/apply(temp, 1, sum)
  X_obs <- threshold(X_true, t)
  X_tree <- NULL
  A <- NULL
  TT <- NULL
  a <- 1:10
  b <- rep(1, 10)
  c <- 1:5
  d <- rep(1, 20)
  taxonomy <- cbind(c(1:100),
                    a%x%b,
                    c%x%d,
                    c(rep(1, 40), rep(2, 40), rep(3, 20)))
  if (scenario == 1) {
    beta <- c(rep(2, 40), rep(-2, 20), rep(1, 20),
              c(1,2,3,4,5,1,2,3,4,5,1,2,3,4,5,1,2,3,4,5))
    binary_true_tree <- c(
      rep(0, 80),
      rep(1, 20),
      rep(0, 8),
      1, 1,
      0, 0, 1, 1, 1,
      1, 1, 1
    )
  } else if (scenario == 2) {
    beta <- c(rep(c(1,2,3,4,5), 4), rep(2, 10),
              rep(c(1,2,3,4,5), 6), rep(-2, 10),
              rep(c(1,2,3,4,5), 6))
    binary_true_tree <- c(
      rep(1, 20),
      rep(0, 10),
      rep(1, 30),
      rep(0, 10),
      rep(1, 48)
    )
  } else if (scenario == 3) {
    beta <- c(rep(0.5, 20), rep(c(0.5,0.6,0.7,0.8,0.9), 2),
              rep(0.2, 10), rep(0.3, 20),
              rep(0.4, 20), rep(c(0.5,0.6,0.7,0.8,0.9), 4))
    binary_true_tree <- c(rep(0, 20), rep(1, 10), rep(0, 10),
                          rep(0, 40), rep(1, 20),
                          0, 0, 1, 1, 0, 0, 0, 0, 1, 1,
                          rep(1, 8))
  } else {
    stop("Invalid scenario number. Choose 1, 2, or 3.")
  }
  A <- expmat(taxonomy)$A
  M2 <- matnode(taxonomy)$M2
  TT <- treemat(M2)
  d <- ncol(TT)
  X_tree <- X_true%*%A
  if (family == "gaussian") {
    signal <- X_true %*% beta
    sigma2 <- var(signal)
    err <- rnorm(n, 0, sqrt(sigma2))
    y <- X_true%*%beta + rnorm(n, 0, sqrt(sigma2))
  } else if (family == "binomial") {
    eta <- X_true %*% beta
    p_y <- 1 / (1 + exp(-eta))
    y <- rbinom(n, size = 1, prob = p_y)
  }
  num_to_select <- round(n * prop)
  random_sample <- sample(1:n, num_to_select)
  return(list(y=y[random_sample], x=X_obs[random_sample,], beta = beta, xnc=temp[random_sample,],
              xt = X_tree[random_sample,], TT = TT, A = A, M2 = M2, ytest=y[-random_sample],
              xtest=X_obs[-random_sample,], xnctest=temp[-random_sample,],
              xttest = X_tree[-random_sample,], true_tree = binary_true_tree))
}

#' matnode
#' Turns a taxonomic assignment matrix into node index matrices. M1 numbers
#' every node of the redundant tree, M2 numbers the trimmed tree in which nodes
#' with a single child are merged with that child. Also returns the parent
#' vector of each version.
#' @param M: taxonomic assignment matrix, one row per leaf, one column per rank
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
    ind <- tail(which((M2==i)==1), n=1)
    m <- dim(M2)[1]
    ind_i <- ((ind-1) %% m) + 1
    ind_j <- floor((ind-1) / m) + 1
    node[i] <- M2[ind_i, ind_j] #the parent of node i is the node index to its right
  }
  return(list(node = node, M2=M2))
}

#' treemat
#' Function that takes as input compact tree representation and builds adjacency matrix
#' @param M2: compact tree representation
#'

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

#' ancmat
#' Function that takes as input compact tree representation and builds ancestors matrix
#' @param M2: compact tree representation
#'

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

#' expmat
#' Builds the leaf-to-node expansion matrix A from a taxonomic assignment
#' matrix. Entry A[j, k] is 1 when node k is an ancestor of leaf j or the leaf
#' itself, so that X %*% A turns leaf compositions into the cumulative
#' abundance of every node. The root column is dropped because it is constant.
#' @param M: taxonomic assignment matrix, one row per leaf, one column per rank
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

#' pgj
#' Conditional probability that node j takes value gval under a Markov random
#' field prior on the inclusion vector, with intercept mu and interaction
#' strength eta.
#' @param gamma: current inclusion vector
#' @param MRF: neighbourhood matrix
#' @param gval: value whose probability is evaluated, 0 or 1
#' @param j: node index
#' @param mu, eta: intercept and interaction parameter of the field
pgj <- function(gamma, MRF, gval, j, mu = -4, eta = 1.35){
  fgj <- mu + eta * c(MRF[j,]%*%gamma)
  num <- exp(gval*fgj)
  den <- 1 + exp(fgj)
  out <- num/den
  return(out)
}

#' mrf_prob
#' Normalised inclusion probability of node j under the Markov random field
#' prior, that is p(gamma_j = 1) rescaled over the two possible values.
#' @param gamma: current inclusion vector
#' @param j: node index
#' @param MRF: neighbourhood matrix
#' @param mu, eta: intercept and interaction parameter of the field
mrf_prob <- function(y, X, gamma, j, MRF, mu = -4, eta = 2.0){
  p1 <- pgj(gamma, MRF, 1, j, mu = mu, eta = eta)
  p0 <- pgj(gamma, MRF, 0, j, mu = mu, eta = eta)
  out <- p1/(p1+p0)
  cat("out: ", out, "\n")
  return(out)
}

#' postpred_mpm
#' Posterior predictive draw from the median probability model, that is the
#' model containing the covariates whose inclusion probability exceeds 0.5.
#' With a normal inverse gamma prior the predictive is multivariate t.
#' @param x, y: training design matrix and response
#' @param xh: design matrix of the points to predict
#' @param priors: c(prior scale, a0, b0)
#' @param mppi: inclusion probability of each covariate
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
  mun <- ginv(Lambdan)%*%(Lambda0%*%mu0 + t(x)%*%y)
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

#' loglikelihood
#' Gaussian log likelihood. Note that sigma is the variance, not the standard
#' deviation.
#' @param y: response vector
#' @param mu: fitted mean
#' @param sigma: error variance
loglikelihood <- function(y, mu, sigma){
  return(sum(dnorm(y, mu, sqrt(sigma), log = TRUE)))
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

#' move_tree
#' Proposes a new tree by expanding or collapsing up to N nodes.
#' An "add" move splits a leaf into its children, a "delete" move merges the
#' children of a node back into it. Both the current tree (Acurr, Mcurr) and
#' the counts of admissible moves before and after the proposal are returned,
#' because the Metropolis-Hastings ratio needs the transition probabilities in
#' both directions.
#' @param Acurr: current leaf-to-node indicator matrix
#' @param Mcurr: current node index matrix, zeros mark collapsed nodes
#' @param M_fix: node index matrix of the full tree, never modified
#' @param N: number of nodes to move
#' @param move: "add" to split, "delete" to merge
move_tree <- function(Acurr, Mcurr, M_fix, N, move = "add") {
  # The admissible moves are counted before the proposal as well as after it,
  # so both counts have to be computed outside the branch below.
  # Nodes that can be split: the current leaves that still have a collapsed
  # node below them.
  leafChild <- leaf_children(Mcurr)
  uniq_leaf_c <- unique(na.omit(leafChild))
  numAddOld <- length(uniq_leaf_c)
  # Nodes that can be merged: the parents of the current leaves, minus those
  # whose subtree is not fully collapsed, checked in the loop below.
  leafPar <- leaf_parents(Mcurr)
  uniq_leaf_p <- unique(na.omit(leafPar))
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
        depths <- na.omit(depths)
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
        depths <- na.omit(depths)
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
  uniq_leaf_c <- unique(na.omit(leafChild))
  numAdd <- length(uniq_leaf_c)
  leafPar <- leaf_parents(Mcurr)
  uniq_leaf_p <- unique(na.omit(leafPar))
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

#' tree_plot
#' Draws the tree with the nodes shaded by their inclusion probability.
#' M is expected to carry the root in its last column.
#' @param M: node index matrix, root included
#' @param mppi: inclusion probability of each node
tree_plot <- function(M, mppi) {
  edges <- c()
  for (col in 1:(ncol(M)-1)) {
    for (row in 1:nrow(M)) {
      edges <- c(edges, M[row, col], M[row, col + 1])
    }
  }
  edges <- matrix(edges, nrow = 2)
  edges <- edges[, !duplicated(t(apply(edges, 2, sort)))]
  g <- graph_from_edgelist(t(edges), directed = FALSE)
  V(g)$name <- as.character(1:vcount(g))
  node_probs <- mppi
  gray_palette <- colorRampPalette(c("gray90", "black"))
  node_colors <- gray_palette(100)[as.numeric(cut(node_probs, breaks = 100))]
  get_luminance <- function(color) {
    rgb <- col2rgb(color) / 255
    0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]
  }
  label_colors <- ifelse(get_luminance(node_colors) > 0.5, "black", "white")

  root_node <- M[, ncol(M)][1]
  layout <- layout_as_tree(g, root = root_node, circular = FALSE)

  edge_targets <- as.integer(ends(g, es = E(g))[,2])
  edge_alphas <- pmax(node_probs[edge_targets], 0.1)
  edge_colors <- alpha("black", edge_alphas)

  plot(g,
       layout = layout,
       vertex.color = node_colors,
       vertex.label = V(g)$name,
       vertex.label.color = label_colors,
       edge.color = edge_colors,
       edge.arrow.size = 0.5,
       vertex.size = 10
  )
}

#' tree_plot_minimal
#' Draws the tree with nodes shaded by inclusion probability and the branches
#' below the threshold dashed. Uses a layout that places the leaves evenly and
#' each internal node above the mean position of its children.
#' @param M: node index matrix, root included
#' @param mppi: inclusion probability of each node
#' @param threshold: probability below which a branch is drawn dashed
#' @param size_node: node size
tree_plot_minimal <- function(M, mppi, threshold = 0.5, size_node = 10) {
  edges <- c()
  for (col in 1:(ncol(M) - 1)) {
    for (row in 1:nrow(M)) {
      if (!is.na(M[row, col]) && !is.na(M[row, col + 1])) {
        edges <- c(edges, M[row, col], M[row, col + 1])
      }
    }
  }

  if (length(edges) == 0) {
    stop("No edges!")
  }

  edges <- matrix(edges, nrow = 2)
  edges <- edges[, !duplicated(t(apply(edges, 2, sort))), drop = FALSE]

  g <- graph_from_edgelist(t(edges), directed = FALSE)
  V(g)$name <- as.character(1:vcount(g))

  root_node <- M[1, ncol(M)]
  layout <- calculate_intersection_layout(g, root_node, M)

  node_probs <- mppi[1:vcount(g)]
  gray_palette <- colorRampPalette(c("gray90", "black"))
  node_colors <- gray_palette(100)[pmax(1, pmin(100, as.numeric(cut(node_probs, breaks = 100))))]
  node_lty <- ifelse(node_probs < threshold, 3, 1)

  x_range <- range(layout[, 1])
  y_range <- range(layout[, 2])

  x_margin <- 0
  y_margin <- 0

  options(repr.plot.width = 10, repr.plot.height = 12)

  plot(NA,
       type = "n",
       xlim = c(x_range[1] - x_margin, x_range[2] + x_margin),
       ylim = c(y_range[1] - y_margin, y_range[2] + y_margin),
       xlab = "", ylab = "",
       axes = FALSE)

  draw_intersection_edges(g, layout, node_probs, threshold)

  points(layout[, 1], layout[, 2],
         pch = 21,
         bg = node_colors,
         col = "black",
         lwd = 1.5,
         # lty = node_lty,
         cex = size_node/8)

  invisible(list(
    graph = g,
    layout = layout,
    node_count = vcount(g),
    edge_count = ecount(g),
    root_node = root_node
  ))
}

#' calculate_intersection_layout
#' Layout for the tree plots. The leaves are spread evenly along the x axis and
#' every internal node is placed above the mean position of its children, so
#' that branches do not cross; the y coordinate is the depth of the node.
#' @param g: tree as an igraph object
#' @param root_node: index of the root
#' @param M: node index matrix, used to order the leaves
calculate_intersection_layout <- function(g, root_node, M) {
  n_nodes <- vcount(g)
  layout <- matrix(0, nrow = n_nodes, ncol = 2)

  levels <- get_node_levels(g, root_node)
  max_level <- max(levels)

  vertical_spacing <- 4

  leaves <- which(levels == max_level)
  leaf_order <- unique(M[, 1])
  leaf_order <- leaf_order[leaf_order %in% leaves]

  n_leaves <- length(leaf_order)
  if (n_leaves > 1) {
    x_positions <- seq(-n_leaves, n_leaves, length.out = n_leaves)
  } else {
    x_positions <- 0
  }

  for (i in 1:n_leaves) {
    layout[leaf_order[i], 1] <- x_positions[i]
    layout[leaf_order[i], 2] <- -max_level * vertical_spacing
  }

  for (level in (max_level-1):0) {
    nodes_at_level <- which(levels == level)

    for (node in nodes_at_level) {
      children <- neighbors(g, node)
      children <- children[levels[children] > level]

      if (length(children) > 0) {
        children_x <- layout[children, 1]
        layout[node, 1] <- mean(children_x)

        layout[node, 2] <- -level * vertical_spacing
      } else {
        layout[node, 2] <- -level * vertical_spacing
      }
    }
  }

  return(layout)
}

#' draw_intersection_edges
#' Draws the branches of the tree on an existing plot, shading each one by the
#' inclusion probability of the node it leads to and dashing those below the
#' threshold.
#' @param g: tree as an igraph object
#' @param layout: node coordinates
#' @param node_probs: inclusion probability of each node
#' @param threshold: probability below which a branch is dashed
draw_intersection_edges <- function(g, layout, node_probs, threshold) {
  # edge_list <- ends(g, es = E(g))
  edge_list <- get.edgelist(g)
  # print(get.edgelist(g))
  for (i in 1:nrow(edge_list)) {
    from_node <- as.numeric(edge_list[i, 1])
    to_node <- as.numeric(edge_list[i, 2])

    x1 <- layout[from_node, 1]
    y1 <- layout[from_node, 2]
    x2 <- layout[to_node, 1]
    y2 <- layout[to_node, 2]

    if (y1 > y2) {
      parent_x <- x1
      parent_y <- y1
      child_x <- x2
      child_y <- y2
      edge_prob <- node_probs[to_node]
    } else {
      parent_x <- x2
      parent_y <- y2
      child_x <- x1
      child_y <- y1
      edge_prob <- node_probs[from_node]
    }

    line_style <- if (edge_prob < threshold) 3 else 1
    alpha_val <- max(edge_prob, 0.1)
    line_color <- adjustcolor("black", alpha.f = alpha_val)

    segments(parent_x, parent_y, child_x, parent_y, col = line_color, lty = line_style, lwd = 1.5)
    segments(child_x, parent_y, child_x, child_y, col = line_color, lty = line_style, lwd = 1.5)
  }
}

#' get_node_levels
#' Depth of every node, obtained by breadth first traversal from the root.
#' @param g: tree as an igraph object
#' @param root_node: index of the root
get_node_levels <- function(g, root_node) {
  n_nodes <- vcount(g)
  levels <- rep(-1, n_nodes)
  levels[root_node] <- 0

  queue <- root_node
  while (length(queue) > 0) {
    current <- queue[1]
    queue <- queue[-1]

    neighbors <- neighbors(g, current)
    for (neighbor in neighbors) {
      if (levels[neighbor] == -1) {
        levels[neighbor] <- levels[current] + 1
        queue <- c(queue, neighbor)
      }
    }
  }

  return(levels)
}

#' hierarchical_mppi_threshold
#' Turns the leaf-level inclusion probabilities into a binary selection over
#' the whole tree, respecting the hierarchy.
#'
#' The probabilities are propagated from the leaves towards the root. At each
#' node the children are pooled: with use_max = FALSE the pooled value is their
#' sum, with use_max = TRUE it is their maximum. When the pooled value clears
#' the threshold the children are selected, otherwise the mass is carried up to
#' the parent and the decision is deferred to the coarser level. This keeps the
#' selection coherent, in the sense that a node is never selected while its
#' parent is left out.
#'
#' Note that a node index appears once per leaf that descends from it, so the
#' unique indices are extracted before the propagation.
#' @param mppi_leaf: inclusion probability of each leaf
#' @param M: node index matrix
#' @param threshold: cut-off applied to the pooled probability
#' @param use_max: pool the children by maximum instead of by sum
hierarchical_mppi_threshold <- function(mppi_leaf, M, threshold = 0.5, use_max = FALSE) {
  nodes <- unique(c(M))
  n_nodes <- length(nodes)

  node2idx <- setNames(1:n_nodes, nodes)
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

  values <- setNames(rep(0, n_nodes), nodes)

  root_nodes <- unique(M[, nlev])
  non_root_nodes <- setdiff(nodes, root_nodes)

  if (length(mppi_leaf) != length(non_root_nodes)) {
    stop("Error: mppi_leaf must have length equal to the number of non-root nodes")
  }

  values[as.character(non_root_nodes)] <- mppi_leaf

  I <- setNames(rep(0, n_nodes), nodes)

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

#' sel_met
#' True positive rate, false positive rate and Matthews correlation from a
#' confusion matrix. Degenerate tables, which occur at the extreme thresholds,
#' return zero rather than NaN.
#' @param conf_mat: two by two table produced by confusion_matrix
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

#' plot_roc_curves
#' Overlays the ROC curves of all replicates and adds the pointwise mean curve.
#' @param FPR_mat, TPR_mat: thresholds by replicates matrices of ROC coordinates
#' @param n_points_smooth: grid size used to interpolate the mean curve
#' @param curve_color, curve_alpha, curve_size: styling of the single curves
#' @param mean_color, mean_size: styling of the mean curve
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

    df_unique <- data.frame(x = x, y = y) %>%
      group_by(x) %>%
      summarize(y = mean(y), .groups = "drop")

    spline_fit <- splinefun(df_unique$x, df_unique$y, method = "monoH.FC")
    x_smooth <- seq(0, 1, length.out = n_points_smooth)
    y_smooth <- spline_fit(x_smooth)

    y_smooth[1] <- 0
    y_smooth[length(y_smooth)] <- 1

    curves_list[[i]] <- data.frame(x = x_smooth, y = y_smooth, curve = i)
  }

  df_all <- bind_rows(curves_list)

  df_mean <- df_all %>%
    group_by(x) %>%
    summarize(y = mean(y), .groups = "drop")

  df_mean$y[1] <- 0
  df_mean$y[nrow(df_mean)] <- 1

  ggplot() +
    geom_line(data = df_all, aes(x = x, y = y, group = curve),
              color = curve_color, alpha = curve_alpha, linewidth = curve_size) +
    geom_line(data = df_mean, aes(x = x, y = y),
              color = mean_color, linewidth = mean_size) +
    labs(x = "FPR", y = "TPR") +
    theme_minimal()
}

#' plot_metric_boxplot
#' Boxplot of a performance metric across replicates, one box per method.
#' @param metric_mat: methods by replicates matrix
#' @param method_names: labels of the methods, in row order
#' @param x_label, y_label: axis labels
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

  df_long <- metric_mat %>%
    as.data.frame() %>%
    mutate(Method = factor(method_names, levels = method_names)) %>%
    pivot_longer(cols = -Method, names_to = "Replica", values_to = "Value")

  ggplot(df_long, aes(x = Method, y = Value, fill = Method)) +
    geom_boxplot(alpha = 0.7, outlier.color = "black") +
    scale_fill_manual(values = colors) +
    labs(x = x_label, y = y_label) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none")
}

#' compute_auc
#' Area under a ROC curve given as a set of (FPR, TPR) points, by the
#' trapezoidal rule.
#' @param FPR: false positive rates
#' @param TPR: true positive rates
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

#' level_prior
#' Prior on the level splitting probabilities, as implemented in MCMC.cpp. An
#' active node is split (all its children active) with probability pi_l, l the
#' depth of its children (l = 1 for the children of the root, which are always
#' active, so pi_1 does not enter the posterior); pi_l is shared by all the splits
#' into level l and pi_l ~ Beta(kappa exp(-tau l), kappa (1 - exp(-tau l))), with
#' prior mean exp(-tau l). Requires an uncompacted node index matrix (every node in
#' a single column, leaves in the first column, root removed), as the sampler
#' does. Useful to report or check the hyperparameters.
#' @param M: node index matrix, root column removed
#' @param tau: decay rate across levels; tau = -log(p0) / l_max gives prior mean
#'   p0 for the splits into the deepest level
#' @param kappa: concentration kappa_0 of the Beta prior
#' @return list with the depth of every node and, for every level l, the number
#'   of nodes at depth l, the number of nodes whose split opens level l (internal
#'   nodes at depth l - 1, or the root for l = 1), the two Beta parameters and the
#'   prior mean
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

#' run_multiple_chains
#' Runs several chains of the C++ sampler (BRS_Gaussian or BRS_Binary, see
#' samplerCpp.R) on the SAME data, half of them started from the minimal tree
#' (only the children of the root active) and half from the full tree, and
#' returns convergence diagnostics: R-hat of the log-likelihood, of sigma^2
#' (Gaussian) and of the number of active nodes, and the agreement of the
#' tree-constrained posterior probabilities of inclusion (TCPPI) between chains.
#' Chains on different train/test splits target different posteriors and must
#' not be used for R-hat. MCMC.cpp must be compiled with Rcpp::sourceCpp() and
#' samplerCpp.R sourced first.
#' @param family: "gaussian" or "binomial"
#' @param n_chains: number of chains (even: half from each starting tree)
#' @param seed: base seed, offset by the chain index
#' @param ...: arguments passed to BRS_Gaussian or BRS_Binary (y, X, Z, A, M,
#'   priors, num_iter, num_burn, num_thin, tau, ...); init_minimal is
#'   set by this function
#' @return list with the chains and the diagnostics
run_multiple_chains <- function(family, n_chains = 4, seed = 1, ...) {
  if (n_chains < 2) stop("at least two chains are needed")
  starts <- rep(c(TRUE, FALSE), length.out = n_chains)
  fit <- if (family == "gaussian") BRS_Gaussian else BRS_Binary
  chains <- lapply(seq_len(n_chains), function(k) {
    set.seed(seed + k)
    fit(..., init_minimal = starts[k])
  })
  args <- list(...)
  keep <- (args$num_burn + 1):args$num_iter
  tcppi <- sapply(chains, function(ch) colMeans(ch$model))
  diag <- list(
    acceptance = sapply(chains, `[[`, "acceptance_rate"),
    rhat_loglik = compute_rhat(lapply(chains, function(ch) ch$ll[keep])),
    rhat_n_active = compute_rhat(lapply(chains, function(ch) rowSums(ch$model))),
    tcppi_max_abs_diff = max(apply(tcppi, 1, function(v) diff(range(v)))),
    tcppi_mean_abs_diff_minimal_vs_full =
      mean(abs(rowMeans(tcppi[, starts, drop = FALSE]) -
               rowMeans(tcppi[, !starts, drop = FALSE]))))
  if (family == "gaussian")
    diag$rhat_sigma <- compute_rhat(lapply(chains, function(ch) as.numeric(ch$sigma)))
  list(chains = chains, start_minimal = starts, tcppi = rowMeans(tcppi),
       diagnostics = diag)
}

#' compute_rhat
#' Gelman-Rubin convergence diagnostic for one scalar parameter, computed
#' across chains with the posterior package. Returns 1 when the parameter is
#' identically zero in every chain, which happens for coefficients of nodes
#' that are never selected, and when the diagnostic is not finite.
#' @param samples: list of chains, one numeric vector each
compute_rhat <- function(samples) {
  if (!require(posterior)) install.packages("posterior")
  library(posterior)

  if (!is.list(samples)) {
    stop("samples must be a list of MCMC chains")
  }

  n_chains <- length(samples)
  n_iter <- length(samples[[1]])

  all_zero <- all(sapply(samples, function(chain) all(chain == 0)))
  if (all_zero) {
    return(1.0)
  }

  samples_array <- array(NA, dim = c(n_iter, n_chains, 1))
  for (chain in 1:n_chains) {
    samples_array[, chain, 1] <- samples[[chain]]
  }

  draws <- as_draws_array(samples_array)
  rhat_values <- rhat(draws)

  if (is.nan(rhat_values[1]) || is.infinite(rhat_values[1])) {
    return(1.0)
  }

  return(rhat_values[1])
}

#' check_rhat_convergence
#' Summarises a vector of R-hat values: reports the proportion below the
#' threshold and declares convergence when that proportion reaches the target.
#' @param rhat_vector: R-hat value of every monitored parameter
#' @param threshold: value below which a parameter counts as converged
#' @param target_proportion: proportion required to declare convergence
#' @param plot_hist: draw the histogram of the R-hat values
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
    hist(rhat_vector,
         main = "Distribution of R-hat Values",
         xlab = "R-hat",
         col = "lightblue",
         breaks = 20)
    abline(v = threshold, col = "red", lwd = 2)
    legend("topright",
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

#' compute_ess
#' Effective sample size of one scalar parameter across chains, computed with
#' the posterior package. Returns the total number of draws when the parameter
#' is identically zero in every chain, which happens for nodes that are never
#' selected.
#' @param samples: list of chains, one numeric vector each
#' @param method: "bulk" or "tail"
compute_ess <- function(samples, method = "bulk") {
  if (!require(posterior)) install.packages("posterior")
  library(posterior)

  if (!is.list(samples)) {
    stop("Input must be a list of MCMC chains!")
  }

  if (!all(sapply(samples, is.vector))) {
    stop("All chains must be vectors (scalar parameters)!")
  }

  all_zero <- all(sapply(samples, function(chain) all(chain == 0)))
  if (all_zero) {
    n_total <- sum(sapply(samples, length))
    warning("Parameter is constantly zero. Returning total sample size as ESS.")
    return(n_total)
  }

  n_chains <- length(samples)
  n_iter <- length(samples[[1]])

  samples_array <- array(NA, dim = c(n_iter, n_chains, 1))
  for (chain in 1:n_chains) {
    samples_array[, chain, 1] <- samples[[chain]]
  }

  draws <- as_draws_array(samples_array)

  tryCatch({
    if (method == "bulk") {
      ess_value <- ess_bulk(draws)
    } else if (method == "tail") {
      ess_value <- ess_tail(draws)
    } else if (method == "mean") {
      ess_value <- ess_mean(draws)
    } else if (method == "sd") {
      ess_value <- ess_sd(draws)
    } else if (method == "median") {
      ess_value <- ess_median(draws)
    } else {
      stop("Method must be one of: 'bulk', 'tail', 'mean', 'sd', 'median'")
    }

    if (is.nan(ess_value[1]) || is.infinite(ess_value[1])) {
      warning("ESS calculation resulted in NaN or Inf. Returning total sample size.")
      return(sum(sapply(samples, length)))
    }

    return(ess_value[1])
  }, error = function(e) {
    warning("Error in ESS calculation: ", e$message, ". Returning total sample size.")
    return(sum(sapply(samples, length)))
  })
}
