// MCMC samplers for the Bayesian Relative-Shift model.
// Gaussian and binary responses, with tree selection by Metropolis-Hastings.


// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <set>
#include <cmath>
#include <vector>
#include <algorithm>
#include <chrono>
using namespace Rcpp;
using namespace arma;


// Prints a progress bar with the elapsed time, the speed and an estimate of the
// time left. Called every print_freq iterations of the MCMC.
void print_progress(int t, int iter, bool pb, const std::chrono::time_point<std::chrono::steady_clock>& start_time) {
  if (!pb) return;

  const int bar_width = 50;
  float progress = static_cast<float>(std::min(t, iter)) / iter;
  int pos = static_cast<int>(bar_width * progress);

  auto now = std::chrono::steady_clock::now();
  auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(now - start_time).count();
  double elapsed_sec = elapsed / 1000.0;
  double speed = (t > 0) ? t / std::max(0.1, elapsed_sec) : 0;
  int remaining = static_cast<int>((iter - t) / std::max(1.0, speed));

  Rcpp::Rcout << "\r\033[1;36m[";

  for (int i = 0; i < bar_width; ++i) {
    if (i < pos || t >= iter) Rcpp::Rcout << "=";
    else if (i == pos) Rcpp::Rcout << ">";
    else Rcpp::Rcout << " ";
  }

  int percent = static_cast<int>(std::ceil(progress * 100));
  if (t >= iter) percent = 100;

  Rcpp::Rcout << "] \033[1;33m" << std::setw(3) << percent << "%\033[0m ";
  Rcpp::Rcout << "Iter: \033[1;35m" << t + 1 << "\033[0m/\033[1;35m" << iter << "\033[0m ";

  if (elapsed_sec < 0.1) {
    Rcpp::Rcout << "[\033[1;32m" << std::fixed << std::setprecision(1) << elapsed_sec*1000 << "ms\033[0m]";
  } else {
    Rcpp::Rcout << "[\033[1;32m" << std::fixed << std::setprecision(1) << elapsed_sec << "s\033[0m < \033[1;31m" << remaining << "s\033[0m]";
  }

  Rcpp::Rcout << " (\033[1;34m~" << std::fixed << std::setprecision(1) << speed << " it/s\033[0m)";
  Rcpp::Rcout.flush();

  if (t >= iter - 1) {
    Rcpp::Rcout << "\n\033[1;32mMCMC completed successfully!\033[0m\n";
    Rcpp::Rcout << "Total time: \033[1;36m" << elapsed_sec << " seconds\033[0m\n";
  }
}


// Structure of the fixed tree, read once from the node index matrix M (one row
// per leaf, one column per level, leaves in the first column, root column
// removed). parent(j) is the parent of node j + 1, or -1 for the children of
// the root; depth(j) is the number of edges between the root and node j + 1,
// so that depth = 1 for the children of the root, as in Section 2.3 of the
// paper. n_levels is the largest depth.
struct TreeInfo {
  arma::ivec parent;
  arma::ivec depth;
  int n_levels;
  std::vector<std::vector<int>> children;   // 0-based children of each node
  std::vector<int> top_down;                // nodes ordered by increasing depth
};

// The sampler supports uncompacted trees only: every node must occupy a single
// column of M, i.e. nodes with a single child are kept as separate nodes. All
// the trees used in the paper are of this kind. A compacted tree (a node
// repeated over several columns) or a missing entry stops the sampler here,
// rather than producing a chain on the wrong tree.
static TreeInfo tree_info_cpp(const arma::imat& M, int d) {
  const int n_row = M.n_rows;
  const int n_col = M.n_cols;

  arma::ivec col_of(d, arma::fill::value(-1));
  TreeInfo info;
  info.parent.set_size(d);
  info.parent.fill(-2);                       // -2: not yet seen
  info.depth.set_size(d);
  info.depth.zeros();

  for (int i = 0; i < n_row; i++) {
    for (int j = 0; j < n_col; j++) {
      const int node = M(i, j);
      if (node < 1 || node > d)
        Rcpp::stop("M contains an entry outside 1..d (missing or zero): the "
                   "sampler needs a complete node index matrix.");
      if (col_of(node - 1) == -1) col_of(node - 1) = j;
      else if (col_of(node - 1) != j)
        Rcpp::stop("node %d appears in more than one column of M: compacted "
                   "trees are not supported, keep nodes with a single child.",
                   node);
      const int par = (j == n_col - 1) ? -1 : M(i, j + 1);
      if (info.parent(node - 1) == -2) info.parent(node - 1) = par;
      else if (info.parent(node - 1) != par)
        Rcpp::stop("node %d has two different parents in M: not a tree.", node);
      info.depth(node - 1) = n_col - j;
    }
  }
  if (arma::any(info.parent == -2))
    Rcpp::stop("some columns of X do not correspond to any node of M.");
  info.n_levels = n_col;
  info.children.assign(d, std::vector<int>());
  for (int j = 0; j < d; j++)
    if (info.parent(j) > 0) info.children[info.parent(j) - 1].push_back(j);
  info.top_down.resize(d);
  for (int j = 0; j < d; j++) info.top_down[j] = j;
  std::stable_sort(info.top_down.begin(), info.top_down.end(),
                   [&](int a, int b) { return info.depth(a) < info.depth(b); });
  return info;
}

// Starting tree. By default the chain starts from the full tree (every node
// active), as in the submitted analyses; with init_minimal it starts from the
// coarsest tree, in which only the children of the root are active.
static void init_minimal_tree_cpp(const arma::imat& M, arma::imat& A_curr,
                                  arma::imat& M_curr) {
  const int last = M.n_cols - 1;
  A_curr.zeros();
  M_curr.zeros();
  for (int i = 0; i < (int)M.n_rows; i++) {
    const int top = M(i, last);
    A_curr(i, top - 1) = 1;
    M_curr(i, last)    = top;
  }
}

// Leaves of the current tree: active nodes none of whose children is active.
// Under the moves of the sampler (complete splits and merges) these are the
// leaves of T_gamma, on which the regression coefficients are defined.
static arma::uvec current_leaves_cpp(const arma::ivec& model,
                                     const arma::ivec& parent) {
  const int d = model.n_elem;
  std::vector<char> has_active_child(d, 0);
  for (int j = 0; j < d; j++)
    if (model(j) == 1 && parent(j) > 0) has_active_child[parent(j) - 1] = 1;
  std::vector<arma::uword> leaves;
  for (int j = 0; j < d; j++)
    if (model(j) == 1 && !has_active_child[j]) leaves.push_back(j);
  return arma::uvec(leaves);
}

// Prior on the subtree: level-shared splitting probabilities.
// A split of an active node v (all the children of v become active) is a single
// Bernoulli event. Its probability depends on the level that the split opens, the
// depth l = depth(v) + 1 of the children, and is shared by all the splits into
// that level: s_v | pi ~ Bern(pi_l), pi_l ~ Beta(alpha_l, beta_l), as in the
// depth-dependent splitting probabilities of Duan, Clancy and Szczesniak (2016,
// JCGS), but random and shared within a level. The children of the root are
// always active, so pi_1 does not enter the posterior. With adaptive_levels
// alpha_l = kappa exp(-tau l), beta_l = kappa (1 - exp(-tau l)) (kappa_0 and tau of
// Section 2.3, tau = -log(p0) / l_max); otherwise every level gets Beta(alpha0, beta0).
static void level_prior_cpp(int n_levels, bool adaptive_levels,
                            double tau, double kappa,
                            double alpha0, double beta0,
                            arma::vec& a_lvl, arma::vec& b_lvl) {
  a_lvl.set_size(n_levels);
  b_lvl.set_size(n_levels);
  for (int l = 1; l <= n_levels; l++) {
    if (adaptive_levels) {
      const double m = std::exp(-tau * (double)l);
      a_lvl(l - 1) = kappa * m;
      b_lvl(l - 1) = kappa * (1.0 - m);
    } else {
      a_lvl(l - 1) = alpha0;
      b_lvl(l - 1) = beta0;
    }
  }
  if (arma::any(a_lvl <= 0.0) || arma::any(b_lvl <= 0.0))
    Rcpp::stop("the Beta prior of the level splitting probabilities needs "
               "positive parameters (check tau > 0 and kappa > 0, or alpha0 > 0 "
               "and beta0 > 0).");
}

// Numbers of split (succ) and unsplit (fail) active nodes, by the level l of their
// children (index l - 1). Only the active nodes that have children in the tree
// are counted. Returns false if the tree is not valid: an active node with an
// inactive parent, or a node with only some of its children active.
static bool split_counts_cpp(const arma::ivec& model,
                             const arma::ivec& parent,
                             const arma::ivec& depth,
                             int n_levels,
                             arma::vec& succ, arma::vec& fail,
                             bool chain_aware = false) {
  const int d = model.n_elem;
  std::vector<int> n_child(d, 0), n_child_on(d, 0);
  for (int j = 0; j < d; j++) {
    const int par = parent(j);
    if (par == -1) {
      if (model(j) == 0) return false;          // children of the root: always active
      continue;
    }
    n_child[par - 1]++;
    if (model(j) == 1) {
      if (model(par - 1) == 0) return false;
      n_child_on[par - 1]++;
    }
  }
  succ.zeros(n_levels);
  fail.zeros(n_levels);
  for (int v = 0; v < d; v++) {
    if (model(v) == 0 || n_child[v] == 0) continue;
    if (n_child_on[v] > 0 && n_child_on[v] < n_child[v]) return false;
    // Chain-aware prior: a node with a single child is always split (the split
    // does not change the partition of the taxa) and does not enter pi_l.
    if (chain_aware && n_child[v] == 1) {
      if (n_child_on[v] == 0) return false;
      continue;
    }
    const int l = depth(v) + 1;                 // level opened by the split
    if (n_child_on[v] == n_child[v]) succ(l - 1) += 1.0;
    else                             fail(l - 1) += 1.0;
  }
  return true;
}

// Log prior of a tree, with the level probabilities integrated out:
// sum over levels of log B(alpha_l + S_l, beta_l + F_l) - log B(alpha_l, beta_l),
// S_l and F_l the numbers of split and unsplit active nodes whose children are at
// depth l; minus infinity for a tree that is not valid.
static double log_prior_tree_cpp(const arma::ivec& model,
                                 const arma::vec&  a_lvl,
                                 const arma::vec&  b_lvl,
                                 const arma::ivec& parent,
                                 const arma::ivec& depth,
                                 bool chain_aware = false) {
  const int n_levels = a_lvl.n_elem;
  arma::vec succ, fail;
  if (!split_counts_cpp(model, parent, depth, n_levels, succ, fail, chain_aware)) return R_NegInf;
  double lp = 0.0;
  for (int l = 0; l < n_levels; l++) {
    if (succ(l) + fail(l) == 0.0) continue;
    lp += R::lbeta(a_lvl(l) + succ(l), b_lvl(l) + fail(l)) - R::lbeta(a_lvl(l), b_lvl(l));
  }
  return lp;
}

// Draw of the level probabilities from their full conditional given the current
// tree, pi_l | gamma ~ Beta(alpha_l + S_l, beta_l + F_l). The chain on the tree
// does not use these draws (pi is integrated out in the Metropolis-Hastings
// step); they are returned so that the posterior of pi_l can be summarised.
static void draw_pi_levels_cpp(const arma::ivec& model,
                               const arma::ivec& parent,
                               const arma::ivec& depth,
                               const arma::vec&  a_lvl,
                               const arma::vec&  b_lvl,
                               arma::vec&        pi_lvl,
                               bool chain_aware = false) {
  const int n_levels = a_lvl.n_elem;
  arma::vec succ, fail;
  if (!split_counts_cpp(model, parent, depth, n_levels, succ, fail, chain_aware))
    Rcpp::stop("internal error: the current tree is not valid.");
  pi_lvl.set_size(n_levels);
  for (int l = 0; l < n_levels; l++)
    pi_lvl(l) = R::rbeta(a_lvl(l) + succ(l), b_lvl(l) + fail(l));
}

// Log ratio of the proposal probabilities, log q(gamma | gamma') - log q(gamma' | gamma),
// for a single-node split (do_add) or merge. The move type is chosen with
// probability p_add (split) or 1 - p_add (merge), unless only one type is
// available, in which case it is chosen with probability one; the node is then
// drawn uniformly among the eligible ones.
static double log_proposal_ratio_cpp(bool do_add,
                                     int nadd_curr, int ndel_curr, double padd_curr,
                                     int nadd_prop, int ndel_prop, double padd_prop) {
  const bool forced_curr = (nadd_curr == 0 || ndel_curr == 0);
  const bool forced_prop = (nadd_prop == 0 || ndel_prop == 0);
  const double type_fwd = forced_curr ? 1.0 : (do_add ? padd_curr : 1.0 - padd_curr);
  const double type_rev = forced_prop ? 1.0 : (do_add ? 1.0 - padd_prop : padd_prop);
  const double n_fwd = do_add ? nadd_curr : ndel_curr;
  const double n_rev = do_add ? ndel_prop : nadd_prop;
  if (n_rev <= 0.0 || type_rev <= 0.0) return R_NegInf;   // move not reversible
  return (std::log(type_rev) - std::log(n_rev)) - (std::log(type_fwd) - std::log(n_fwd));
}


// Returns the binary vector of the nodes included in the current tree.
static arma::ivec current_model_cpp(const arma::imat& A) {
  int d = A.n_cols;
  arma::ivec res(d);
  for (int j = 0; j < d; j++)
    res(j) = (arma::sum(A.col(j)) > 0) ? 1 : 0;
  return res;
}

// Proposed tree together with the number of admissible split and merge moves
// before and after the move, needed for the proposal ratio.
struct MoveResult {
  arma::imat A_prop;
  arma::imat M_prop;
  int numAdd_prop;
  int numDelete_prop;
  int numAdd_curr;
  int numDelete_curr;
};

// For each row of M, returns the node immediately below the current leaf, or -1
// if the row has no collapsed node left. These are the nodes that a split can open.
static arma::ivec leaf_children_cpp(const arma::imat& M) {
  int n_row = M.n_rows;
  int n_col = M.n_cols;
  arma::ivec lc(n_row, arma::fill::value(-1));

  for (int i = 0; i < n_row; i++) {
    bool has_zero = false;
    for (int j = 0; j < n_col; j++) {
      if (M(i, j) == 0) { has_zero = true; break; }
    }
    if (!has_zero) continue;

    for (int j = 0; j < n_col; j++) {
      if (M(i, j) != 0) { lc(i) = M(i, j); break; }
    }
  }
  return lc;
}

// For each row of M, returns the parent of the current leaf.
static arma::ivec leaf_parents_cpp(const arma::imat& M) {
  int n_row = M.n_rows;
  int n_col = M.n_cols;
  arma::ivec lp(n_row, arma::fill::value(-1));

  for (int i = 0; i < n_row; i++) {
    std::vector<int> nz_cols;
    for (int j = 0; j < n_col; j++)
      if (M(i, j) != 0) nz_cols.push_back(j);

      if (nz_cols.empty()) continue;
      if ((int)nz_cols.size() >= 2)
        lp(i) = M(i, nz_cols[1]);
  }
  return lp;
}

// Returns the children of a node in the tree.
static std::vector<int> check_children_cpp(int node, const arma::imat& M) {
  int n_row = M.n_rows;
  int n_col = M.n_cols;
  std::vector<int> ch;

  for (int j = 0; j < n_col; j++) {
    for (int i = 0; i < n_row; i++) {
      if (M(i, j) == node) {
        if (j == 0) return {};
        int child = M(i, j - 1);
        if (child == 0) return {};
        ch.push_back(child);
      }
    }
  }
  std::sort(ch.begin(), ch.end());
  ch.erase(std::unique(ch.begin(), ch.end()), ch.end());
  return ch;
}

// Returns the siblings of a node, that is the other children of its parent.
static std::vector<int> get_siblings_cpp(int node, const arma::imat& M) {
  int n_row = M.n_rows;
  int n_col = M.n_cols;

  int last_i = -1, last_j = -1;
  for (int j = 0; j < n_col; j++)
    for (int i = 0; i < n_row; i++)
      if (M(i, j) == node) { last_i = i; last_j = j; }

      if (last_i < 0) return {};

      std::vector<int> sib;
      int par_col = last_j + 1;

      if (par_col >= n_col) {
        for (int i = 0; i < n_row; i++) {
          int v = M(i, last_j);
          if (v != node && v != 0) sib.push_back(v);
        }
      } else {
        int NodePar = M(last_i, par_col);
        for (int i = 0; i < n_row; i++) {
          if (M(i, par_col) == NodePar) {
            int v = M(i, last_j);
            if (v != node && v != 0) sib.push_back(v);
          }
        }
      }

      std::sort(sib.begin(), sib.end());
      sib.erase(std::unique(sib.begin(), sib.end()), sib.end());
      return sib;
}


// Checks whether the siblings of a node have children of their own. A merge is
// allowed only when they do not.
static bool check_siblings_children_cpp(int node, const arma::imat& M) {
  auto sib = get_siblings_cpp(node, M);
  if (sib.empty()) return false;

  int n_row = M.n_rows;
  int n_col = M.n_cols;

  for (int s : sib) {
    int si = -1, sj = -1;
    for (int j = 0; j < n_col && si < 0; j++)
      for (int i = 0; i < n_row && si < 0; i++)
        if (M(i, j) == s) { si = i; sj = j; }

        if (si < 0) continue;

        int child_col = sj - 1;
        if (child_col < 0) return false;

        if (M(si, child_col) != 0) return true;
        else                        return false;
  }
  return false;
}

// Counts the rows of M that contain at least one collapsed node.
static int count_rows_with_zero_cpp(const arma::imat& M) {
  int count = 0;
  for (int i = 0; i < (int)M.n_rows; i++)
    for (int j = 0; j < (int)M.n_cols; j++)
      if (M(i, j) == 0) { count++; break; }
      return count;
}

// Returns the nodes that can be merged, that is the parents of the current leaves
// whose children are leaves with no descendants.
static std::vector<int> compute_uniq_leaf_p(const arma::imat& M) {
  arma::ivec lp = leaf_parents_cpp(M);

  std::set<int> s;
  for (int i = 0; i < (int)lp.n_elem; i++)
    if (lp(i) > 0) s.insert(lp(i));
    std::vector<int> uniq_leaf_p(s.begin(), s.end());


    std::vector<int> to_remove;
    for (int node : uniq_leaf_p) {
      auto children = check_children_cpp(node, M);
      for (int ch : children) {
        if (check_siblings_children_cpp(ch, M) ||
            !check_children_cpp(ch, M).empty()) {
            to_remove.push_back(node);
          break;
        }
      }
    }
    for (int r : to_remove)
      uniq_leaf_p.erase(
        std::remove(uniq_leaf_p.begin(), uniq_leaf_p.end(), r),
        uniq_leaf_p.end());

    return uniq_leaf_p;
}


// Proposes a new tree by splitting or merging up to N nodes, depending on do_add.
// Returns the updated A and M together with the move counts before and after.
static MoveResult move_tree_cpp(arma::imat Acurr, arma::imat Mcurr,
                                const arma::imat& M_fix,
                                int N, bool do_add) {
  int n_row = M_fix.n_rows;
  int n_col = M_fix.n_cols;

  arma::ivec lc_before = leaf_children_cpp(Mcurr);
  std::set<int> s_lc;
  for (int i = 0; i < (int)lc_before.n_elem; i++)
    if (lc_before(i) > 0) s_lc.insert(lc_before(i));
    std::vector<int> uniq_leaf_c(s_lc.begin(), s_lc.end());
    int numAddOld = (int)uniq_leaf_c.size();

    std::vector<int> uniq_leaf_p = compute_uniq_leaf_p(Mcurr);
    int numDeleteOld = (int)uniq_leaf_p.size();


    auto sample_n = [&](std::vector<int> pool, int n_samp) -> std::vector<int> {
      n_samp = std::min(n_samp, (int)pool.size());
      for (int i = 0; i < n_samp; i++) {
        int j = i + (int)(arma::randu() * (pool.size() - i));
        std::swap(pool[i], pool[j]);
      }
      return std::vector<int>(pool.begin(), pool.begin() + n_samp);
    };

    if (do_add) {
      if (numAddOld == 0) {
      } else {
        std::vector<int> samp = (numAddOld == 1)
        ? uniq_leaf_c
        : sample_n(uniq_leaf_c, N);

        for (int elem : samp) {
          int col_elem = -1;
          for (int j = 0; j < n_col && col_elem < 0; j++)
            for (int i = 0; i < n_row && col_elem < 0; i++)
              if (M_fix(i, j) == elem) col_elem = j;

              if (col_elem <= 0) continue;

              int colM = col_elem - 1;

              std::vector<int> idxrow;
              for (int i = 0; i < n_row; i++)
                if (M_fix(i, col_elem) == elem) idxrow.push_back(i);

                for (int i = 0; i < (int)idxrow.size(); i++) {
                  int child_node = M_fix(idxrow[i], colM);
                  Mcurr(idxrow[i], colM) = child_node;
                  if (child_node >= 1 && child_node - 1 < (int)Acurr.n_cols)
                    Acurr(idxrow[i], child_node - 1) = 1;
                }
        }
      }
    } else {
      if (numDeleteOld > 0) {
        std::vector<int> samp = (numDeleteOld == 1)
        ? uniq_leaf_p
        : sample_n(uniq_leaf_p, N);

        for (int elem : samp) {
          int col_elem = -1;
          for (int j = 0; j < n_col && col_elem < 0; j++)
            for (int i = 0; i < n_row && col_elem < 0; i++)
              if (M_fix(i, j) == elem) col_elem = j;

              if (col_elem <= 0) continue;

              int colM = col_elem - 1;

              std::vector<int> idxrow;
              for (int i = 0; i < n_row; i++)
                if (M_fix(i, col_elem) == elem) idxrow.push_back(i);

                for (int i = 0; i < (int)idxrow.size(); i++) {
                  int child_node = M_fix(idxrow[i], colM);
                  Mcurr(idxrow[i], colM) = 0;
                  if (child_node >= 1 && child_node - 1 < (int)Acurr.n_cols)
                    Acurr(idxrow[i], child_node - 1) = 0;
                }
        }
      }
    }

    arma::ivec lc_after = leaf_children_cpp(Mcurr);
    std::set<int> s_lc_after;
    for (int i = 0; i < (int)lc_after.n_elem; i++)
      if (lc_after(i) > 0) s_lc_after.insert(lc_after(i));
      int numAdd = (int)s_lc_after.size();

      std::vector<int> ulp_after = compute_uniq_leaf_p(Mcurr);
      int numDelete = (int)ulp_after.size();

      int aD = count_rows_with_zero_cpp(M_fix);

      return {Acurr, Mcurr,
              numAdd    - aD, numDelete,
              numAddOld - aD, numDeleteOld};
}

// ---------------------------------------------------------------------------
// Chain-aware moves. A node with a single child (a link of a chain, e.g. a genus
// with one species) is always split: splitting it does not change the partition
// of the taxa, hence neither the design matrix nor the likelihood. The trees
// visited are therefore "closed": every active node with a single child has its
// child active, and the leaves of T_gamma are leaves of T or nodes with at least
// two children. A split opens a leaf of T_gamma and follows the chains below
// its children; a merge closes a node with at least two children all of whose
// active descendants are links of chains or leaves of T_gamma. Equivalent to
// fitting on the tree with the chains compacted, with the levels kept as the
// depths of the taxonomic tree.

// Activates the single child of every active node with one child, top down.
static void chain_close_cpp(arma::ivec& model, const TreeInfo& tree) {
  for (int v : tree.top_down)
    if (model(v) == 1 && tree.children[v].size() == 1)
      model(tree.children[v][0]) = 1;
}

// Split candidates (leaves of T_gamma with children) and merge candidates.
static void chain_candidates_cpp(const arma::ivec& model, const TreeInfo& tree,
                                 std::vector<int>& add, std::vector<int>& del) {
  const int d = model.n_elem;
  add.clear(); del.clear();
  // simple(w): the active subtree below w is a chain ending in a leaf of T_gamma.
  std::vector<char> simple(d, 0);
  for (int k = d - 1; k >= 0; k--) {
    const int w = tree.top_down[k];
    if (model(w) == 0) continue;
    const auto& ch = tree.children[w];
    bool split = false;
    for (int c : ch) if (model(c) == 1) { split = true; break; }
    if (!split) { simple[w] = 1; if (!ch.empty()) add.push_back(w); }
    else if (ch.size() == 1) simple[w] = simple[ch[0]];
  }
  for (int u = 0; u < d; u++) {
    if (model(u) == 0 || tree.children[u].size() < 2) continue;
    bool ok = true;
    for (int c : tree.children[u]) if (model(c) == 0 || !simple[c]) { ok = false; break; }
    if (ok) del.push_back(u);
  }
  std::sort(add.begin(), add.end());
}

// A and M of a tree given its active nodes.
static void model_to_AM_cpp(const arma::ivec& model, const arma::imat& M_fix,
                            arma::imat& A, arma::imat& M) {
  A.zeros(M_fix.n_rows, model.n_elem);
  M.zeros(M_fix.n_rows, M_fix.n_cols);
  for (arma::uword i = 0; i < M_fix.n_rows; i++)
    for (arma::uword j = 0; j < M_fix.n_cols; j++) {
      const int node = M_fix(i, j);
      if (model(node - 1) == 1) { M(i, j) = node; A(i, node - 1) = 1; }
    }
}

// One chain-aware split (do_add) or merge of a node drawn uniformly (u in [0, 1)).
static MoveResult chain_move_cpp(const arma::ivec& model, const TreeInfo& tree,
                                 const arma::imat& M_fix, bool do_add, double u) {
  std::vector<int> add, del, add_p, del_p;
  chain_candidates_cpp(model, tree, add, del);
  arma::ivec prop = model;
  const std::vector<int>& pool = do_add ? add : del;
  if (!pool.empty()) {
    int idx = (int)std::floor(u * (double)pool.size());
    if (idx >= (int)pool.size()) idx = (int)pool.size() - 1;
    const int v = pool[idx];
    if (do_add) {
      for (int c : tree.children[v]) prop(c) = 1;
      chain_close_cpp(prop, tree);
    } else {
      std::vector<int> stack(tree.children[v].begin(), tree.children[v].end());
      while (!stack.empty()) {
        const int w = stack.back(); stack.pop_back();
        prop(w) = 0;
        for (int c : tree.children[w]) stack.push_back(c);
      }
    }
  }
  chain_candidates_cpp(prop, tree, add_p, del_p);
  MoveResult res;
  model_to_AM_cpp(prop, M_fix, res.A_prop, res.M_prop);
  res.numAdd_prop = (int)add_p.size();  res.numDelete_prop = (int)del_p.size();
  res.numAdd_curr = (int)add.size();    res.numDelete_curr = (int)del.size();
  return res;
}

// Probability of proposing a split and the tree depth metric it is based on.
struct AdaptResult {
  double add;
  double metric;
};

// Maps the normalised depth of the tree into a probability of proposing a split.
// Larger lambda pushes the sampler towards shallower trees.
static double fun_adaptive_moves_cpp(double depth, double lambda) {
  if (lambda > 0.0) {
    return (std::exp(-lambda * depth) - std::exp(-lambda))
    / (1.0 - std::exp(-lambda));
  } else {
    return 1.0 - depth;
  }
}


// Computes the mean depth of the active leaves, normalised by the number of levels,
// and the corresponding probability of proposing a split.
static AdaptResult adaptiveMoves_cpp(const arma::imat& A,
                                     const arma::imat& M,
                                     double lambda) {
  int n_row = M.n_rows;
  int L     = M.n_cols;

  std::vector<int> active_leaves;
  {
    int n_col_A = A.n_cols;
    std::vector<bool> is_leaf(n_col_A, false);
    for (int i = 0; i < (int)A.n_rows; i++)
      for (int j = 0; j < n_col_A; j++)
        if (A(i, j) == 1) { is_leaf[j] = true; break; }

        for (int j = 0; j < n_col_A; j++)
          if (is_leaf[j]) active_leaves.push_back(j + 1);
  }

  double nEntropy;

  if (active_leaves.empty()) {
    nEntropy = 0.5;
  } else {
    std::vector<double> depths;
    for (int node : active_leaves) {
      int d_val = -1;
      for (int k = 0; k < L; k++) {
        int orig_col = L - 1 - k;
        for (int i = 0; i < n_row; i++) {
          if (M(i, orig_col) == node) {
            d_val = k + 1;
            break;
          }
        }
        if (d_val >= 0) break;
      }
      if (d_val >= 0) depths.push_back((double)d_val);
    }

    if (depths.empty()) {
      nEntropy = 0.5;
    } else {
      double sum = 0.0;
      for (double v : depths) sum += v;
      nEntropy = (sum / (double)depths.size()) / (double)L;
    }
  }

  double pAdd = fun_adaptive_moves_cpp(nEntropy, lambda);
  return {pAdd, nEntropy};
}


// Log marginal likelihood of the Gaussian model, with beta and sigma integrated out
// under a ridge prior. Handles the null model and the cases with only compositional
// or only non compositional covariates. Returns -Inf if the Cholesky fails.
static double log_marg_cpp(const arma::mat& X_comp,
                           const arma::mat& Z,
                           const arma::vec& y,
                           double c_beta, double c_theta,
                           double a0, double b0, int n,
                           bool gprior) {

  const double term0 = -(n / 2.0) * std::log(2.0 * M_PI);

  bool has_X = (X_comp.n_cols > 0);
  bool has_Z = (Z.n_cols > 0);

  if (!has_X && !has_Z) {
    double S      = arma::dot(y, y);
    double log_lik = term0 - (a0 + (n - 1.0) / 2.0) * std::log(b0 + 0.5 * S);
    return log_lik;
  }

  arma::mat X_design;
  arma::vec prior_diag;

  if (!has_X && has_Z) {
    X_design   = Z;
    prior_diag = arma::vec(Z.n_cols, arma::fill::value(1.0 / c_theta));

  } else if (has_X && !has_Z) {
    X_design   = X_comp;
    prior_diag = arma::vec(X_comp.n_cols, arma::fill::value(1.0 / c_beta));

  } else {
    if (gprior)
      Rcpp::stop("G-prior not implemented for mixed compositional/non-compositional case");

    X_design = arma::join_rows(X_comp, Z);
    prior_diag = arma::join_vert(
      arma::vec(X_comp.n_cols, arma::fill::value(1.0 / c_beta)),
      arma::vec(Z.n_cols,      arma::fill::value(1.0 / c_theta))
    );
  }

  int k_total = X_design.n_cols;

  arma::mat XtX   = X_design.t() * X_design;
  arma::vec XtY   = X_design.t() * y;

  arma::mat Vn_inv = XtX;
  for (int j = 0; j < k_total; j++) Vn_inv(j, j) += prior_diag(j);

  arma::mat Vn_inv_chol;
  if (!arma::chol(Vn_inv_chol, Vn_inv)) return R_NegInf;

  double log_det_Vn_inv = 2.0 * arma::sum(arma::log(Vn_inv_chol.diag()));

  arma::mat Vn;
  if (!arma::inv_sympd(Vn, Vn_inv)) return R_NegInf;

  arma::vec mn    = Vn * XtY;
  double yty      = arma::dot(y, y);
  double mnVnmn   = arma::dot(mn, Vn_inv * mn);
  double bn       = b0 + 0.5 * (yty - mnVnmn);

  if (bn <= 0.0) return R_NegInf;

  double log_det_V0 = 0.0;
  if (has_X) log_det_V0 += (int)X_comp.n_cols * std::log(c_beta);
  if (has_Z) log_det_V0 += (int)Z.n_cols      * std::log(c_theta);

  double log_det_Vn = -log_det_Vn_inv;

  double term1 = 0.5 * (log_det_Vn - log_det_V0);
  double term2 = -(a0 + (n - 1.0) / 2.0) * std::log(bn);

  return term0 + term1 + term2;
}

// Log acceptance probability of the Metropolis-Hastings step in the Gaussian case,
// capped at 700 to avoid overflow.
static double accept_standard_cpp(const arma::mat& Xold,
                                  const arma::mat& Xnew,
                                  const arma::mat& Z,
                                  double c_beta, double c_theta,
                                  const arma::vec& y,
                                  double r21, double r12,
                                  double a0, double b0, int n,
                                  double log_prior_ratio,
                                  bool gprior, double /*g*/) {

  double log_post_old = log_marg_cpp(Xold, Z, y, c_beta, c_theta, a0, b0, n, gprior);
  double log_post_new = log_marg_cpp(Xnew, Z, y, c_beta, c_theta, a0, b0, n, gprior);

  double log_accept = (log_post_new - log_post_old)
    + (std::log(r21) - std::log(r12))
    + log_prior_ratio;

    return std::min(log_accept, 700.0);
}


// Gaussian log likelihood. Here sigma is the variance, not the standard deviation.
static double loglikelihood_cpp(const arma::vec& y,
                                const arma::vec& mu,
                                double sigma) {
  int n = y.n_elem;
  double sd      = std::sqrt(sigma);
  double log_sum = 0.0;
  for (int i = 0; i < n; i++)
    log_sum += R::dnorm(y(i), mu(i), sd, /*log=*/true);
  return log_sum;
}

// Draws from a multivariate normal. Uses the Cholesky factor when available and
// falls back on the spectral decomposition otherwise.
static arma::vec rmvnorm_cpp(const arma::vec& mu, const arma::mat& Sigma) {
  int k = mu.n_elem;
  arma::mat L;
  if (arma::chol(L, Sigma, "lower")) {
    return mu + L * arma::randn(k);
  }
  arma::vec eigval; arma::mat eigvec;
  arma::eig_sym(eigval, eigvec, Sigma);
  eigval = arma::clamp(eigval, 0.0, eigval.max());
  return mu + eigvec * arma::diagmat(arma::sqrt(eigval)) * arma::randn(k);
}

// Main sampler for the Gaussian case. Each iteration proposes a split or a merge on
// the tree, accepts it with a Metropolis-Hastings step based on the marginal
// likelihood, and then updates the inclusion probabilities, the regression
// coefficients and the error variance by Gibbs sampling.
// [[Rcpp::export]]
Rcpp::List relativeShiftMCMC_gaussian_cpp(
    arma::vec  y,
    arma::mat  X,
    arma::mat  Z,
    arma::imat A,
    arma::imat M,
    arma::vec  priors,
    int        N,
    int        num_iter,
    int        num_burn,
    int        num_thin,
    arma::mat  Xnew,
    arma::mat  Znew,
    bool       use_method_ols,
    bool       gprior,
    double     g,
    bool       adaptive_levels,
    double     tau,
    double     kappa,
    bool       adaptive_moves,
    double     lambda,
    bool       pb,
    bool       init_minimal = false,
    bool       store_trees  = true,
    bool       chain_aware  = false
) {

  auto start = std::chrono::steady_clock::now();

  const int n       = X.n_rows;
  const int d       = X.n_cols;
  const int p_theta = Z.n_cols;
  const bool has_Z  = (p_theta > 0);
  const bool has_new = (Xnew.n_cols > 0);
  const int  ntest   = has_new ? (int)Xnew.n_rows : 0;

  const double c_beta  = priors(0);
  const double c_theta = priors(1);
  const double a_sigma = priors(2);
  const double b_sigma = priors(3);
  const double alpha0  = priors(4);
  const double beta0_p = priors(5);

  if (N != 1)
    Rcpp::stop("N = %d: only single-node moves (N = 1) are implemented with "
               "the correct proposal ratio.", N);

  double sigma = 1.0 / R::rgamma(a_sigma, 1.0 / b_sigma);

  // Tree structure and prior inclusion probability of a node at each depth.
  const TreeInfo tree = tree_info_cpp(M, d);
  const int n_levels  = tree.n_levels;
  arma::vec a_lvl, b_lvl;
  level_prior_cpp(n_levels, adaptive_levels, tau, kappa, alpha0, beta0_p, a_lvl, b_lvl);
  arma::vec pi_lvl(n_levels, arma::fill::zeros);

  arma::vec theta(p_theta, arma::fill::zeros);
  if (has_Z) {
    for (int j = 0; j < p_theta; j++)
      theta(j) = R::rnorm(0.0, std::sqrt(c_theta * sigma));
  }

  arma::imat M_fix  = M;
  arma::imat M_curr = M;
  arma::imat A_curr = A;
  if (init_minimal) init_minimal_tree_cpp(M_fix, A_curr, M_curr);
  if (chain_aware) {
    arma::ivec m0 = current_model_cpp(A_curr);
    chain_close_cpp(m0, tree);
    model_to_AM_cpp(m0, M_fix, A_curr, M_curr);
  }

  // The marginal likelihood and the coefficients are defined on the leaves of
  // the current tree (Equation 2 of the paper): l indexes those leaves.
  arma::ivec model = current_model_cpp(A_curr);
  arma::uvec l     = current_leaves_cpp(model, tree.parent);
  int k = (int)l.n_elem;

  arma::mat Xsel = X.cols(l);
  arma::vec beta(d, arma::fill::zeros);

  if (use_method_ols && k > 0) {
    arma::vec y_res = y;
    if (has_Z) y_res -= Z * theta;
    arma::vec beta_sel = arma::pinv(Xsel.t() * Xsel) * (Xsel.t() * y_res);
    for (int j = 0; j < k; j++) beta(l(j)) = beta_sel(j);
  } else {
    for (int j = 0; j < d; j++)
      beta(j) = R::rnorm(0.0, std::sqrt(c_beta * sigma));
  }

  MoveResult init_move = chain_aware
    ? chain_move_cpp(model, tree, M_fix, /*do_add=*/false, 0.0)
    : move_tree_cpp(A_curr, M_curr, M_fix, N, /*do_add=*/false);
  int numAdd_curr    = init_move.numAdd_curr;
  int numDelete_curr = init_move.numDelete_curr;

  int print_freq;
  if (num_iter <= 500) {
    print_freq = 100;
    Rcpp::Rcout << "\033[1;33m";
    Rcpp::Rcout << "-----------------------------------------------------------------\n";
    Rcpp::Rcout << " WARNING: Only " << num_iter << " iterations requested.\n";
    Rcpp::Rcout << " For reliable MCMC results, consider increasing to at least 1000.\n";
    Rcpp::Rcout << "-----------------------------------------------------------------\n";
    Rcpp::Rcout << "\033[0m";
  } else {
    print_freq = static_cast<int>(std::pow(10, std::floor(std::log10(num_iter)) - 1));
    print_freq = std::max(200, print_freq);
  }

  if (pb) {
    Rcpp::Rcout << "\033[1;34mStarting MCMC with " << num_iter << " iterations...\033[0m\n";
  }


  int num_samples = 0;
  for (int t = 1; t <= num_iter; t++)
    if (t > num_burn && t % num_thin == 0) num_samples++;

    arma::mat model_out     (num_samples, d, arma::fill::zeros);
    arma::mat model_out_leaf(num_samples, d, arma::fill::zeros);
    arma::mat beta_out      (num_samples, d, arma::fill::zeros);
    arma::mat theta_out     (num_samples, std::max(p_theta, 1), arma::fill::zeros);
    arma::vec sigma_out     (num_samples, arma::fill::zeros);
    arma::vec pAccept       (num_samples, arma::fill::zeros);
    arma::vec cMove         (num_samples, arma::fill::zeros);
    arma::vec meanD         (num_samples, arma::fill::zeros);
    arma::mat pi_out        (num_samples, n_levels, arma::fill::zeros);
    arma::vec ll_out        (num_iter,    arma::fill::zeros);
    // A and M of every saved draw (p x d each): optional, since for large trees
    // they dominate the memory; the tree itself is always saved in model_out.
    std::vector<arma::imat> Asamples(store_trees ? num_samples : 0);
    std::vector<arma::imat> Msamples(store_trees ? num_samples : 0);

    arma::mat ypred_out;
    const bool save_pred = has_new && (p_theta == 0 || !Znew.is_empty());
    if (save_pred) ypred_out.set_size(ntest, num_samples);

    int it         = 0;
    int betmodelac = 0;

    for (int t = 1; t <= num_iter; t++) {

      arma::vec y_res = y;
      if (has_Z) y_res -= Z * theta;

      double pAdd  = 0.5;
      double metric = 0.0;
      if (adaptive_moves) {
        AdaptResult ent = adaptiveMoves_cpp(A_curr, M_curr, lambda);
        pAdd   = ent.add;
        metric = ent.metric;
      }

      // Tree move. A trivial tree with no split and no merge available is left
      // unchanged; otherwise the move type is forced when only one is available.
      bool   do_add   = false;
      double acc_prob = 0.0;
      if (numAdd_curr > 0 || numDelete_curr > 0) {
        if      (numDelete_curr == 0) do_add = true;
        else if (numAdd_curr    == 0) do_add = false;
        else                          do_add = (arma::randu() < pAdd);

        MoveResult res = chain_aware
          ? chain_move_cpp(model, tree, M_fix, do_add, arma::randu())
          : move_tree_cpp(A_curr, M_curr, M_fix, N, do_add);
        arma::imat A_prop   = res.A_prop;
        arma::imat M_prop   = res.M_prop;
        int numAdd_prop     = res.numAdd_prop;
        int numDelete_prop  = res.numDelete_prop;
        numAdd_curr         = res.numAdd_curr;
        numDelete_curr      = res.numDelete_curr;

        arma::ivec proposemodel = current_model_cpp(A_prop);

        double pAdd_prop   = 0.5;
        double metric_prop = 0.0;
        if (adaptive_moves) {
          AdaptResult ent_prop = adaptiveMoves_cpp(A_prop, M_prop, lambda);
          pAdd_prop   = ent_prop.add;
          metric_prop = ent_prop.metric;
        }
        const double log_q_ratio = log_proposal_ratio_cpp(
          do_add, numAdd_curr, numDelete_curr, pAdd,
          numAdd_prop, numDelete_prop, pAdd_prop);

        arma::uvec newl    = current_leaves_cpp(proposemodel, tree.parent);
        int        newk    = (int)newl.n_elem;
        arma::mat  Xselnew = (newk > 0) ? arma::mat(X.cols(newl))
          : arma::mat(n, 0, arma::fill::zeros);

        double log_prior_ratio =
          log_prior_tree_cpp(proposemodel, a_lvl, b_lvl, tree.parent, tree.depth, chain_aware) -
          log_prior_tree_cpp(model,        a_lvl, b_lvl, tree.parent, tree.depth, chain_aware);

        // The proposal ratio is added here, so accept_standard_cpp receives
        // r21 = r12 = 1.
        double acceptMH = accept_standard_cpp(
          Xsel, Xselnew, Z,
          c_beta, c_theta,
          y,
          1.0, 1.0,
          a_sigma, b_sigma, n,
          log_prior_ratio,
          gprior, g
        ) + log_q_ratio;

        acc_prob = std::exp(std::min(acceptMH, 0.0));
        double u = arma::randu();

        if (u < acc_prob) {
          model          = proposemodel;
          Xsel           = Xselnew;
          k              = newk;
          l              = newl;
          betmodelac++;
          A_curr         = A_prop;
          M_curr         = M_prop;
          numDelete_curr = numDelete_prop;
          numAdd_curr    = numAdd_prop;
          if (adaptive_moves) metric = metric_prop;
        }
      }

      // Coefficients on the leaves of the current tree.
      const arma::uvec& l_leaf = l;
      const int         k_leaf = k;
      arma::ivec leaf_model(d, arma::fill::zeros);
      for (arma::uword j = 0; j < l_leaf.n_elem; j++) leaf_model(l_leaf(j)) = 1;

      arma::vec beta_temp;

      if (k_leaf > 0) {
        arma::mat Xsel_leaf = X.cols(l_leaf);

        arma::mat XtX = Xsel_leaf.t() * Xsel_leaf;
        arma::vec Xty = Xsel_leaf.t() * y_res;

        if (gprior) {
          arma::mat XtX_reg = XtX;
          XtX_reg.diag() += 1e-8;
          arma::mat XtX_inv  = arma::inv_sympd(XtX_reg);
          arma::vec beta_ols = XtX_inv * Xty;
          double    scale    = g / (g + 1.0);
          arma::vec post_mean = scale * beta_ols;
          arma::mat post_var  = scale * sigma * XtX_inv;
          beta_temp = rmvnorm_cpp(post_mean, post_var);
        } else {
          arma::mat post_var_inv = XtX;
          post_var_inv.diag() += 1.0 / c_beta;
          arma::mat post_var  = arma::inv_sympd(post_var_inv);
          arma::vec post_mean = post_var * Xty;
          beta_temp = rmvnorm_cpp(post_mean, post_var * sigma);
        }

        beta.zeros();
        for (int j = 0; j < k_leaf; j++) beta(l_leaf(j)) = beta_temp(j);

        if (has_Z) {
          arma::vec y_res_theta = y - X * beta;
          arma::mat ZtZ         = Z.t() * Z;
          arma::mat pv_inv      = ZtZ / sigma;
          pv_inv.diag() += 1.0 / (c_theta * sigma);
          arma::mat post_var_theta  = arma::inv_sympd(pv_inv);
          arma::vec post_mean_theta = post_var_theta * (Z.t() * y_res_theta / sigma);
          theta = rmvnorm_cpp(post_mean_theta, post_var_theta);
        }

        {
          arma::vec mu = Xsel_leaf * beta_temp;
          if (has_Z) mu += Z * theta;
          ll_out(t - 1) = loglikelihood_cpp(y, mu, sigma);
        }

      } else {
        if (has_Z) {
          arma::mat ZtZ = Z.t() * Z;
          arma::mat pv_inv = ZtZ / sigma;
          pv_inv.diag() += 1.0 / (c_theta * sigma);
          arma::mat post_var_theta  = arma::inv_sympd(pv_inv);
          arma::vec post_mean_theta = post_var_theta * (Z.t() * y / sigma);
          theta = rmvnorm_cpp(post_mean_theta, post_var_theta);
        }
      }

      double RSS           = 0.0;
      double penalty_beta  = 0.0;
      double penalty_theta = 0.0;

      if (k_leaf > 0) {
        arma::mat Xsl = X.cols(l_leaf);
        arma::vec fit = Xsl * beta_temp;
        if (has_Z) fit += Z * theta;
        RSS          = arma::sum(arma::square(y - fit));
        penalty_beta = gprior ? 0.0 : arma::dot(beta_temp, beta_temp) / c_beta;
        if (has_Z) penalty_theta = arma::dot(theta, theta) / c_theta;
      } else {
        arma::vec fit = has_Z ? arma::vec(Z * theta) : arma::vec(n, arma::fill::zeros);
        RSS = arma::sum(arma::square(y - fit));
        if (has_Z) penalty_theta = arma::dot(theta, theta) / c_theta;
      }

      double an = a_sigma + (n + k_leaf + p_theta) / 2.0;
      double bn = b_sigma + 0.5 * (RSS + penalty_beta + penalty_theta);
      sigma = 1.0 / R::rgamma(an, 1.0 / bn);

      {
        arma::vec mu(n, arma::fill::zeros);
        if (k_leaf > 0) mu += X.cols(l_leaf) * beta_temp;
        if (has_Z)      mu += Z * theta;
        ll_out(t - 1) = loglikelihood_cpp(y, mu, sigma);
      }

      if (t > num_burn && t % num_thin == 0) {

        model_out.row(it)      = arma::conv_to<arma::rowvec>::from(model);
        model_out_leaf.row(it) = arma::conv_to<arma::rowvec>::from(leaf_model);
        beta_out.row(it)       = beta.t();
        if (has_Z) theta_out.row(it) = theta.t();
        sigma_out(it)  = sigma;
        draw_pi_levels_cpp(model, tree.parent, tree.depth, a_lvl, b_lvl, pi_lvl, chain_aware);
        pi_out.row(it) = pi_lvl.t();
        cMove(it)      = do_add ? 1.0 : 0.0;
        pAccept(it)    = acc_prob;
        if (store_trees) {
          Asamples[it] = A_curr;
          Msamples[it] = M_curr;
        }
        if (adaptive_moves) meanD(it) = metric;

        if (save_pred && k_leaf > 0) {
          arma::vec mu_pred = Xnew.cols(l_leaf) * beta_temp;
          if (has_Z) mu_pred += Znew * theta;
          for (int i = 0; i < ntest; i++)
            ypred_out(i, it) = R::rnorm(mu_pred(i), std::sqrt(sigma));
        }

        it++;
      }

      if (pb && (t % print_freq == 0 || t == num_iter) && t > 0) {
        print_progress(t, num_iter, pb, start);
      }

    }


    auto stop = std::chrono::steady_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(stop - start).count();

    const int n_store = store_trees ? num_samples : 0;
    Rcpp::List A_list(n_store), M_list(n_store);
    for (int s = 0; s < n_store; s++) {
      A_list[s] = Rcpp::wrap(Asamples[s]);
      M_list[s] = Rcpp::wrap(Msamples[s]);
    }

    return Rcpp::List::create(
      Rcpp::Named("model")           = model_out,
      Rcpp::Named("model_leaf")      = model_out_leaf,
      Rcpp::Named("beta")            = beta_out,
      Rcpp::Named("theta")           = has_Z ? Rcpp::wrap(theta_out) : R_NilValue,
      Rcpp::Named("sigma")           = sigma_out,
      Rcpp::Named("pi")              = pi_out,      // draws of the level splitting probabilities, one column per level 1..L (children depth)
      Rcpp::Named("level")           = tree.depth,  // depth of every node, 1 = child of the root
      Rcpp::Named("parent")          = tree.parent, // parent of every node, -1 = child of the root
      Rcpp::Named("ypred")           = save_pred ? Rcpp::wrap(ypred_out) : R_NilValue,
      Rcpp::Named("move")            = cMove,
      Rcpp::Named("accept")          = pAccept,
      Rcpp::Named("ll")              = ll_out,
      Rcpp::Named("M")               = M_list,
      Rcpp::Named("A")               = A_list,
      Rcpp::Named("nacc")            = betmodelac,
      Rcpp::Named("acceptance_rate") = (double)betmodelac / (double)num_iter,
      Rcpp::Named("metric")          = meanD,
      Rcpp::Named("prior_type")      = gprior ? "g-prior" : "ridge-prior",
      Rcpp::Named("g_value")         = gprior ? g : NA_REAL,
      Rcpp::Named("tau")             = tau,
      Rcpp::Named("Execution_Time")  = duration/1000000,
      Rcpp::Named("family")          = "gaussian"
    );
}


// [[Rcpp::depends(RcppArmadillo)]]

// Draws the Polya-Gamma latent variables by calling the sampler passed from R.
static arma::vec rpg_fast_cpp(int n, const arma::vec& eta, Rcpp::Function& rpg_func) {
  Rcpp::NumericVector result = rpg_func(n, 1.0, Rcpp::wrap(eta));
  return Rcpp::as<arma::vec>(result);
}

// Log marginal likelihood of the logistic model conditional on the Polya-Gamma
// variables, with beta integrated out under a normal prior.
static double log_marg_binary_cpp(const arma::mat& X,
                                  const arma::vec& kappa_pg,
                                  const arma::vec& omega_pg,
                                  double c,
                                  const arma::mat& Z,
                                  const arma::vec& theta,
                                  bool has_Z) {

  arma::vec r = kappa_pg;
  if (has_Z && theta.n_elem > 0) r -= omega_pg % (Z * theta);

  if (X.n_cols == 0) return 0.0;

  int k = X.n_cols;

  arma::vec sqrt_omega = arma::sqrt(omega_pg);
  arma::mat X_scaled   = X.each_col() % sqrt_omega;
  arma::mat Sigma_inv  = X_scaled.t() * X_scaled;
  for (int j = 0; j < k; j++) Sigma_inv(j, j) += 1.0 / c + 1e-8;

  arma::vec eigval;
  arma::mat eigvec;
  if (!arma::eig_sym(eigval, eigvec, Sigma_inv)) return R_NegInf;
  eigval = arma::clamp(eigval, 1e-10, arma::datum::inf);

  double term1 = -0.5 * arma::sum(arma::log(eigval));

  arma::mat Sigma = eigvec * arma::diagmat(1.0 / eigval) * eigvec.t();

  arma::vec XtK = X.t() * r;
  arma::vec mu  = Sigma * XtK;

  double term2 = 0.5 * arma::dot(mu, XtK);

  double term3 = -0.5 * k * std::log(c);

  double log_marg = term1 + term2 + term3;
  return std::isfinite(log_marg) ? log_marg : R_NegInf;
}

// Log acceptance probability of the Metropolis-Hastings step in the binary case.
static double accept_binary_cpp(const arma::mat& Xold,
                                const arma::mat& Xnew,
                                double c,
                                const arma::vec& kappa_pg,
                                double r21, double r12,
                                double log_prior_ratio,
                                const arma::vec& omega_pg,
                                const arma::mat& Z,
                                const arma::vec& theta,
                                bool has_Z) {
  double lp_old = log_marg_binary_cpp(Xold, kappa_pg, omega_pg, c, Z, theta, has_Z);
  double lp_new = log_marg_binary_cpp(Xnew, kappa_pg, omega_pg, c, Z, theta, has_Z);

  if (!std::isfinite(lp_old) && !std::isfinite(lp_new)) return R_NegInf;
  if (!std::isfinite(lp_old)) return R_PosInf;
  if (!std::isfinite(lp_new)) return R_NegInf;

  double log_accept = (lp_new - lp_old)
    + (std::log(r21) - std::log(r12))
    + log_prior_ratio;

    return std::max(std::min(log_accept, 700.0), -700.0);
}

// Main sampler for the binary case. Adds a Polya-Gamma augmentation step at the
// start of each iteration and then follows the same scheme as the Gaussian sampler,
// with beta and theta drawn from their conditionally Gaussian full conditionals.
// [[Rcpp::export]]
Rcpp::List relativeShiftMCMC_binary_cpp(
    arma::vec       y,
    arma::mat       X,
    arma::mat       Z,
    arma::imat      A,
    arma::imat      M,
    arma::vec       priors,
    int             N,
    int             num_iter,
    int             num_burn,
    int             num_thin,
    arma::mat       Xnew,
    arma::mat       Znew,
    bool            adaptive_levels,
    double          tau,
    double          kappa,
    bool            adaptive_moves,
    double          lambda,
    bool            details,
    bool            pb,
    Rcpp::Function  rpg_func,
    bool            init_minimal = false,
    bool            chain_aware  = false
) {
  auto start = std::chrono::steady_clock::now();

  const int n        = X.n_rows;
  const int d        = X.n_cols;
  const int p_theta  = Z.n_cols;
  const bool has_Z   = (p_theta > 0);
  const bool has_new = (Xnew.n_cols > 0);
  const int  ntest   = has_new ? (int)Xnew.n_rows : 0;

  const double c_beta  = priors(0);
  const double c_theta = priors(1);
  const double alpha0  = priors(2);
  const double beta0_p = priors(3);

  if (N != 1)
    Rcpp::stop("N = %d: only single-node moves (N = 1) are implemented with "
               "the correct proposal ratio.", N);

  // Tree structure and prior inclusion probability of a node at each depth.
  const TreeInfo tree = tree_info_cpp(M, d);
  const int n_levels  = tree.n_levels;
  arma::vec a_lvl, b_lvl;
  level_prior_cpp(n_levels, adaptive_levels, tau, kappa, alpha0, beta0_p, a_lvl, b_lvl);
  arma::vec pi_lvl(n_levels, arma::fill::zeros);

  arma::vec theta(p_theta, arma::fill::zeros);
  if (has_Z)
    for (int j = 0; j < p_theta; j++)
      theta(j) = R::rnorm(0.0, std::sqrt(c_theta));

  arma::imat M_fix  = M;
  arma::imat M_curr = M;
  arma::imat A_curr = A;
  if (init_minimal) init_minimal_tree_cpp(M_fix, A_curr, M_curr);
  if (chain_aware) {
    arma::ivec m0 = current_model_cpp(A_curr);
    chain_close_cpp(m0, tree);
    model_to_AM_cpp(m0, M_fix, A_curr, M_curr);
  }

  // The marginal likelihood and the coefficients are defined on the leaves of
  // the current tree (Equation 2 of the paper): l indexes those leaves.
  arma::ivec model = current_model_cpp(A_curr);
  arma::uvec l     = current_leaves_cpp(model, tree.parent);
  int k_model      = (int)l.n_elem;

  arma::vec beta(d, arma::fill::zeros);
  if (k_model > 0)
    for (int j = 0; j < k_model; j++)
      beta(l(j)) = R::rnorm(0.0, std::sqrt(c_beta));

  arma::mat Xsel = (k_model > 0) ? arma::mat(X.cols(l)) : arma::mat(n, 0);

  arma::vec eta_init = X * beta;
  if (has_Z) eta_init += Z * theta;
  arma::vec omega_pg = rpg_fast_cpp(n, eta_init, rpg_func);
  arma::vec kappa_pg = y - 0.5;

  MoveResult init_move = chain_aware
    ? chain_move_cpp(model, tree, M_fix, false, 0.0)
    : move_tree_cpp(A_curr, M_curr, M_fix, N, false);
  int numAdd_curr    = init_move.numAdd_curr;
  int numDelete_curr = init_move.numDelete_curr;

  int print_freq = (num_iter <= 500)
    ? 100
  : std::max(200, static_cast<int>(
      std::pow(10, std::floor(std::log10(num_iter)) - 1)));
  if (pb) Rcpp::Rcout << "\033[1;34mStarting MCMC...\033[0m\n";


  int num_samples = 0;
  for (int t = 1; t <= num_iter; t++)
    if (t > num_burn && t % num_thin == 0) num_samples++;

    arma::mat model_out (num_samples, d, arma::fill::zeros);
    arma::mat beta_out  (num_samples, d, arma::fill::zeros);
    arma::mat theta_out (num_samples, std::max(p_theta, 1), arma::fill::zeros);
    arma::vec pAccept   (num_samples, arma::fill::zeros);
    arma::vec cMove     (num_samples, arma::fill::zeros);
    arma::vec meanD     (num_samples, arma::fill::zeros);
    arma::mat pi_out    (num_samples, n_levels, arma::fill::zeros);
    arma::vec ll_out    (num_iter,    arma::fill::zeros);
    arma::vec mppi_model(d,           arma::fill::zeros);

    arma::mat ypred_out;
    const bool save_pred = has_new && (p_theta == 0 || !Znew.is_empty());
    if (save_pred) ypred_out.set_size(ntest, num_samples);

    int it         = 0;
    int betmodelac = 0;
    int actual_saves = 0;

    for (int t = 1; t <= num_iter; t++) {

      arma::vec eta = X * beta;
      if (has_Z) eta += Z * theta;
      omega_pg = rpg_fast_cpp(n, eta, rpg_func);
      kappa_pg = y - 0.5;

      double pAdd   = 0.5;
      double metric = 0.0;
      if (adaptive_moves) {
        AdaptResult ent = adaptiveMoves_cpp(A_curr, M_curr, lambda);
        pAdd   = ent.add;
        metric = ent.metric;
      }

      // Tree move. A trivial tree with no split and no merge available is left
      // unchanged; otherwise the move type is forced when only one is available.
      bool   do_add   = false;
      double acc_prob = 0.0;
      if (numAdd_curr > 0 || numDelete_curr > 0) {
        if      (numDelete_curr == 0) do_add = true;
        else if (numAdd_curr    == 0) do_add = false;
        else                          do_add = (Rcpp::runif(1)[0] < pAdd);

        MoveResult res = chain_aware
          ? chain_move_cpp(model, tree, M_fix, do_add, Rcpp::runif(1)[0])
          : move_tree_cpp(A_curr, M_curr, M_fix, N, do_add);
        arma::imat A_prop  = res.A_prop;
        arma::imat M_prop  = res.M_prop;
        int numAdd_prop    = res.numAdd_prop;
        int numDelete_prop = res.numDelete_prop;
        numAdd_curr        = res.numAdd_curr;
        numDelete_curr     = res.numDelete_curr;

        arma::ivec proposemodel = current_model_cpp(A_prop);
        arma::uvec newl         = current_leaves_cpp(proposemodel, tree.parent);
        int        newk         = (int)newl.n_elem;
        arma::mat  Xselnew      = (newk > 0) ? arma::mat(X.cols(newl))
          : arma::mat(n, 0);

        double pAdd_prop   = 0.5;
        double metric_prop = 0.0;
        if (adaptive_moves) {
          AdaptResult ent_prop = adaptiveMoves_cpp(A_prop, M_prop, lambda);
          pAdd_prop   = ent_prop.add;
          metric_prop = ent_prop.metric;
        }
        const double log_q_ratio = log_proposal_ratio_cpp(
          do_add, numAdd_curr, numDelete_curr, pAdd,
          numAdd_prop, numDelete_prop, pAdd_prop);

        double lp_ratio =
          log_prior_tree_cpp(proposemodel, a_lvl, b_lvl, tree.parent, tree.depth, chain_aware) -
          log_prior_tree_cpp(model,        a_lvl, b_lvl, tree.parent, tree.depth, chain_aware);

        // The proposal ratio is added here, so accept_binary_cpp receives
        // r21 = r12 = 1.
        double acceptMH = accept_binary_cpp(
          Xsel, Xselnew,
          c_beta, kappa_pg,
          1.0, 1.0,
          lp_ratio,
          omega_pg,
          Z, theta, has_Z
        ) + log_q_ratio;

        acc_prob = std::exp(std::min(acceptMH, 0.0));
        double u = Rcpp::runif(1)[0];

        if (u < acc_prob) {
          model          = proposemodel;
          Xsel           = Xselnew;
          k_model        = newk;
          l              = newl;
          betmodelac++;
          A_curr         = A_prop;
          M_curr         = M_prop;
          numDelete_curr = numDelete_prop;
          numAdd_curr    = numAdd_prop;
          if (adaptive_moves) metric = metric_prop;
        }
      }

      int k_active = k_model;
      arma::vec beta_temp(k_active > 0 ? k_active : 1, arma::fill::zeros);
      arma::vec sqrt_omega = arma::sqrt(omega_pg);

      if (k_active > 0) {

        arma::vec r_beta = kappa_pg;
        if (has_Z) r_beta -= omega_pg % (Z * theta);

        arma::mat X_scaled  = Xsel.each_col() % sqrt_omega;
        arma::mat Sigma_inv = X_scaled.t() * X_scaled;
        for (int j = 0; j < k_active; j++) Sigma_inv(j, j) += 1.0 / c_beta + 1e-8;

        arma::vec eigval;
        arma::mat eigvec;
        if (arma::eig_sym(eigval, eigvec, Sigma_inv)) {
          eigval = arma::clamp(eigval, 1e-10, arma::datum::inf);
          arma::mat Sigma = eigvec * arma::diagmat(1.0 / eigval) * eigvec.t();

          arma::vec XtK = Xsel.t() * r_beta;
          arma::vec mu  = Sigma * XtK;

          arma::mat L_samp = eigvec * arma::diagmat(1.0 / arma::sqrt(eigval));
          beta_temp = mu + L_samp * Rcpp::as<arma::vec>(Rcpp::rnorm(k_active));
        }

        beta.zeros();
        for (int j = 0; j < k_active; j++) beta(l(j)) = beta_temp(j);

        if (has_Z) {
          arma::vec r_theta = kappa_pg - omega_pg % (X * beta);

          arma::mat Z_scaled      = Z.each_col() % sqrt_omega;
          arma::mat Sig_inv_theta = Z_scaled.t() * Z_scaled;
          for (int j = 0; j < p_theta; j++) Sig_inv_theta(j, j) += 1.0 / c_theta + 1e-8;

          arma::vec eigval_t;
          arma::mat eigvec_t;
          if (arma::eig_sym(eigval_t, eigvec_t, Sig_inv_theta)) {
            eigval_t = arma::clamp(eigval_t, 1e-10, arma::datum::inf);
            arma::mat Sigma_t = eigvec_t * arma::diagmat(1.0 / eigval_t) * eigvec_t.t();

            arma::vec ZtK     = Z.t() * r_theta;
            arma::vec mu_theta = Sigma_t * ZtK;

            arma::mat Lt_samp = eigvec_t * arma::diagmat(1.0 / arma::sqrt(eigval_t));
            theta = mu_theta + Lt_samp * Rcpp::as<arma::vec>(Rcpp::rnorm(p_theta));
          }
        }

        arma::vec eta_ll = Xsel * beta_temp;
        if (has_Z) eta_ll += Z * theta;
        eta_ll = arma::clamp(eta_ll, -20.0, 20.0);
        ll_out(t - 1) = arma::sum(y % eta_ll - arma::log1p(arma::exp(eta_ll)));

      } else {
        beta.zeros();

        if (has_Z) {
          arma::vec r_theta = kappa_pg;

          arma::mat Z_scaled      = Z.each_col() % sqrt_omega;
          arma::mat Sig_inv_theta = Z_scaled.t() * Z_scaled;
          for (int j = 0; j < p_theta; j++) Sig_inv_theta(j, j) += 1.0 / c_theta + 1e-8;

          arma::vec eigval_t;
          arma::mat eigvec_t;
          if (arma::eig_sym(eigval_t, eigvec_t, Sig_inv_theta)) {
            eigval_t = arma::clamp(eigval_t, 1e-10, arma::datum::inf);
            arma::mat Sigma_t = eigvec_t * arma::diagmat(1.0 / eigval_t) * eigvec_t.t();

            arma::vec ZtK      = Z.t() * r_theta;
            arma::vec mu_theta = Sigma_t * ZtK;

            arma::mat Lt_samp = eigvec_t * arma::diagmat(1.0 / arma::sqrt(eigval_t));
            theta = mu_theta + Lt_samp * Rcpp::as<arma::vec>(Rcpp::rnorm(p_theta));

            arma::vec eta_theta = arma::clamp(Z * theta, -20.0, 20.0);
            ll_out(t - 1) = arma::sum(y % eta_theta - arma::log1p(arma::exp(eta_theta)));
          }
        } else {
          ll_out(t - 1) = arma::sum(-arma::log1p(arma::ones(n)));
        }
      }

      if (t > num_burn && t % num_thin == 0) {

        if (details)
          model_out.row(it) = arma::conv_to<arma::rowvec>::from(model);

        beta_out.row(it) = beta.t();
        if (has_Z) theta_out.row(it) = theta.t();
        draw_pi_levels_cpp(model, tree.parent, tree.depth, a_lvl, b_lvl, pi_lvl, chain_aware);
        pi_out.row(it) = pi_lvl.t();
        cMove(it)      = do_add ? 1.0 : 0.0;
        pAccept(it)    = acc_prob;
        if (adaptive_moves) meanD(it) = metric;

        mppi_model += arma::conv_to<arma::vec>::from(model);
        actual_saves++;

        if (save_pred) {
          arma::vec eta_pred(ntest, arma::fill::zeros);
          if (k_active > 0) eta_pred += Xnew.cols(l) * beta_temp;
          if (has_Z)        eta_pred += Znew * theta;
          eta_pred = arma::clamp(eta_pred, -10.0, 10.0);
          arma::vec prob_pred = 1.0 / (1.0 + arma::exp(-eta_pred));
          for (int i = 0; i < ntest; i++)
            ypred_out(i, it) = R::rbinom(1, prob_pred(i));
        }

        it++;
      }

      if (pb && (t % print_freq == 0 || t == num_iter)) {
        print_progress(t, num_iter, pb, start);
      }

    }

    auto stop     = std::chrono::steady_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(
      stop - start).count();

    int denom = (actual_saves > 0) ? actual_saves : 1;

    if (details) {
      return Rcpp::List::create(
        Rcpp::Named("model")           = model_out,
        Rcpp::Named("beta")            = beta_out,
        Rcpp::Named("theta")           = has_Z ? Rcpp::wrap(theta_out) : R_NilValue,
        Rcpp::Named("pi")              = pi_out,      // draws of the level splitting probabilities, one column per level 1..L (children depth)
        Rcpp::Named("level")           = tree.depth,  // depth of every node, 1 = child of the root
        Rcpp::Named("parent")          = tree.parent, // parent of every node, -1 = child of the root
        Rcpp::Named("ypred")           = save_pred ? Rcpp::wrap(ypred_out) : R_NilValue,
        Rcpp::Named("move")            = cMove,
        Rcpp::Named("accept")          = pAccept,
        Rcpp::Named("ll")              = ll_out,
        Rcpp::Named("nacc")            = betmodelac,
        Rcpp::Named("acceptance_rate") = (double)betmodelac / (double)num_iter,
        Rcpp::Named("metric")          = meanD,
        Rcpp::Named("tau")             = tau,
        Rcpp::Named("Execution_Time")  = duration / 1000000,
        Rcpp::Named("family")          = "binomial"
      );
    } else {
      return Rcpp::List::create(
        Rcpp::Named("mppi_model")      = mppi_model / (double)denom,
        Rcpp::Named("beta")            = beta_out,
        Rcpp::Named("theta")           = has_Z ? Rcpp::wrap(theta_out) : R_NilValue,
        Rcpp::Named("ypred")           = save_pred ? Rcpp::wrap(ypred_out) : R_NilValue,
        Rcpp::Named("ll")              = ll_out,
        Rcpp::Named("nacc")            = betmodelac,
        Rcpp::Named("acceptance_rate") = (double)betmodelac / (double)num_iter,
        Rcpp::Named("Execution_Time")  = duration / 1000000,
        Rcpp::Named("family")          = "binomial"
      );
    }
}
