# Plots of the taxonomic tree.

# tree_plot
# Draws the tree with the nodes shaded by their inclusion probability.
# M is expected to carry the root in its last column.
# @param M: node index matrix, root included
# @param mppi: inclusion probability of each node
tree_plot <- function(M, mppi) {
  edges <- c()
  for (col in 1:(ncol(M)-1)) {
    for (row in 1:nrow(M)) {
      edges <- c(edges, M[row, col], M[row, col + 1])
    }
  }
  edges <- matrix(edges, nrow = 2)
  edges <- edges[, !duplicated(t(apply(edges, 2, sort)))]
  g <- igraph::graph_from_edgelist(t(edges), directed = FALSE)
  igraph::V(g)$name <- as.character(1:igraph::vcount(g))
  node_probs <- mppi
  gray_palette <- grDevices::colorRampPalette(c("gray90", "black"))
  node_colors <- gray_palette(100)[as.numeric(cut(node_probs, breaks = 100))]
  get_luminance <- function(color) {
    rgb <- grDevices::col2rgb(color) / 255
    0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]
  }
  label_colors <- ifelse(get_luminance(node_colors) > 0.5, "black", "white")

  root_node <- M[, ncol(M)][1]
  layout <- igraph::layout_as_tree(g, root = root_node, circular = FALSE)

  edge_targets <- as.integer(igraph::ends(g, es = igraph::E(g))[,2])
  edge_alphas <- pmax(node_probs[edge_targets], 0.1)
  edge_colors <- grDevices::adjustcolor("black", alpha.f = edge_alphas)

  graphics::plot(g,
       layout = layout,
       vertex.color = node_colors,
       vertex.label = igraph::V(g)$name,
       vertex.label.color = label_colors,
       edge.color = edge_colors,
       edge.arrow.size = 0.5,
       vertex.size = 10
  )
}

#' Plot a taxonomic tree with node probabilities
#'
#' Draws a tree with every node shaded by a probability (for instance the
#' TCPPI of a BRS fit) and dotted branches below a threshold. The leaves are
#' spread evenly and every internal node sits above the mean position of its
#' children. For a fit, [plot.brs()] is simpler.
#'
#' @param M Node index matrix with the root in its last column, for instance
#'   `cbind(tree$M, max(tree$M) + 1)`.
#' @param mppi Probability of every node, the root included (last).
#' @param threshold Probability below which a branch is dotted.
#' @param size_node Size of the nodes.
#' @return Invisibly, the graph, its layout and the number of nodes and edges.
#' @export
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

  g <- igraph::graph_from_edgelist(t(edges), directed = FALSE)
  igraph::V(g)$name <- as.character(1:igraph::vcount(g))

  root_node <- M[1, ncol(M)]
  layout <- calculate_intersection_layout(g, root_node, M)

  node_probs <- mppi[1:igraph::vcount(g)]
  gray_palette <- grDevices::colorRampPalette(c("gray90", "black"))
  node_colors <- gray_palette(100)[pmax(1, pmin(100, as.numeric(cut(node_probs, breaks = 100))))]
  node_lty <- ifelse(node_probs < threshold, 3, 1)

  x_range <- range(layout[, 1])
  y_range <- range(layout[, 2])

  x_margin <- 0
  y_margin <- 0

  graphics::plot(NA,
       type = "n",
       xlim = c(x_range[1] - x_margin, x_range[2] + x_margin),
       ylim = c(y_range[1] - y_margin, y_range[2] + y_margin),
       xlab = "", ylab = "",
       axes = FALSE)

  draw_intersection_edges(g, layout, node_probs, threshold)

  graphics::points(layout[, 1], layout[, 2],
         pch = 21,
         bg = node_colors,
         col = "black",
         lwd = 1.5,
         # lty = node_lty,
         cex = size_node/8)

  invisible(list(
    graph = g,
    layout = layout,
    node_count = igraph::vcount(g),
    edge_count = igraph::ecount(g),
    root_node = root_node
  ))
}

# calculate_intersection_layout
# Layout for the tree plots. The leaves are spread evenly along the x axis and
# every internal node is placed above the mean position of its children, so
# that branches do not cross; the y coordinate is the depth of the node.
# @param g: tree as an igraph object
# @param root_node: index of the root
# @param M: node index matrix, used to order the leaves
calculate_intersection_layout <- function(g, root_node, M) {
  n_nodes <- igraph::vcount(g)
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
      children <- igraph::neighbors(g, node)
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

# draw_intersection_edges
# Draws the branches of the tree on an existing plot, shading each one by the
# inclusion probability of the node it leads to and dashing those below the
# threshold.
# @param g: tree as an igraph object
# @param layout: node coordinates
# @param node_probs: inclusion probability of each node
# @param threshold: probability below which a branch is dashed
draw_intersection_edges <- function(g, layout, node_probs, threshold) {
  # edge_list <- igraph::ends(g, es = igraph::E(g))
  edge_list <- igraph::as_edgelist(g)
  # print(igraph::as_edgelist(g))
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
    line_color <- grDevices::adjustcolor("black", alpha.f = alpha_val)

    graphics::segments(parent_x, parent_y, child_x, parent_y, col = line_color, lty = line_style, lwd = 1.5)
    graphics::segments(child_x, parent_y, child_x, child_y, col = line_color, lty = line_style, lwd = 1.5)
  }
}

# get_node_levels
# Depth of every node, obtained by breadth first traversal from the root.
# @param g: tree as an igraph object
# @param root_node: index of the root
get_node_levels <- function(g, root_node) {
  n_nodes <- igraph::vcount(g)
  levels <- rep(-1, n_nodes)
  levels[root_node] <- 0

  queue <- root_node
  while (length(queue) > 0) {
    current <- queue[1]
    queue <- queue[-1]

    neighbors <- igraph::neighbors(g, current)
    for (neighbor in neighbors) {
      if (levels[neighbor] == -1) {
        levels[neighbor] <- levels[current] + 1
        queue <- c(queue, neighbor)
      }
    }
  }

  return(levels)
}
