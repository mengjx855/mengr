#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20220425, 20261201 ####

# 20260720 v0.1.2: add calcu_correlation() and tidy_correlation().
# 20260916: standardize script metadata, function sections,
#           documentation, and naming style.
# 20260923: remove Chinese text from Roxygen documentation.
# 20261201: standardize function and argument names, reuse internal
#           utilities, simplify correlation analysis, and improve
#           network construction and export.


#### calc_correlation 20261201 ####

# 计算相关性矩阵及 long-format 相关性结果
#
# x              : 行为 sample、列为 variable 的数值矩阵
# y              : 可选的第二个数值矩阵
# method         : spearman / pearson / kendall
# adjust         : P 值多重检验校正方法
# output         : both / long / matrix
# remove_zero_var: 是否删除零方差及有效样本不足的 variable
# na_fill        : 缺失值替换值，NULL 表示保留缺失值
# ...            : 传递给 psych::corr.test() 的额外参数
#
# y = NULL 时计算 x 内部变量之间的相关性。
# 提供 y 时计算 x 与 y 变量之间的相关性。
# 两个矩阵均有行名时按样本 ID 对齐，否则按行顺序匹配。
# 单矩阵仅对非重复变量对进行 P 值校正。
# 双矩阵对所有 x-y 变量对进行 P 值校正。

#' @title Calculate Correlations between Variables
#' @description Calculate within-matrix or between-matrix
#'   correlations, raw P-values, and adjusted P-values.
#' @param x A sample-by-variable numeric matrix or data frame.
#' @param y An optional second sample-by-variable numeric matrix
#'   or data frame.
#' @param method Correlation method: "spearman", "pearson", or "kendall".
#' @param adjust Multiple-testing correction method.
#' @param output Output format: "both", "long", or "matrix".
#' @param remove_zero_var Whether to remove constant variables
#'   and variables with fewer than three valid observations.
#' @param na_fill Optional finite numeric value used to replace
#'   missing observations.
#' @param ... Additional arguments passed to `psych::corr.test()`.
#' @return Depending on `output`, a list containing correlation
#'   and P-value matrices (r, pval, and padj), a long-format
#'   data frame, or a list containing both representations
#'   (r, pval, padj, long_df, method, and adjust).
#' @export

calc_correlation <- function(
  x, y = NULL, method = c("spearman", "pearson", "kendall"),
  adjust = c(
    "BH", "holm", "hochberg", "hommel", "bonferroni",
    "BY", "fdr", "none"
  ),
  output = c("both", "long", "matrix"),
  remove_zero_var = TRUE, na_fill = NULL, 
  quiet = F, ...
) {
  # 1. Prepare input matrices
  method <- match.arg(method)
  adjust <- match.arg(adjust)
  output <- match.arg(output)
  
  x <- .check_profile(x)
  
  if (is.null(colnames(x))) colnames(x) <- paste0("X", seq_len(ncol(x)))
  
  if (!is.null(y)) {
    y <- .check_profile(y)
    if (is.null(colnames(y))) colnames(y) <- paste0("Y", seq_len(ncol(y)))
  }

  # 2. Align samples
  if (!is.null(y)) {
    if (!is.null(rownames(x)) && !is.null(rownames(y))) {
      sample_use <- intersect(rownames(x), rownames(y))
      
      if (quiet) {
        message(
          "Matched samples: ", length(sample_use),
          " (x: ", nrow(x), ", y: ", nrow(y), ")."
        )
      }
      
      x <- x[sample_use, , drop = FALSE]
      y <- y[sample_use, , drop = FALSE]
    } else if (nrow(x) != nrow(y)) {
      stop("x and y must have the same number of samples.")
    }
  }

  if (nrow(x) < 3L) {
    stop("Correlation analysis requires at least three samples.")
  }
  
  # 3. Handle missing values
  x[!is.finite(x)] <- NA_real_
  if (!is.null(y)) y[!is.finite(y)] <- NA_real_
  
  if (!is.null(na_fill)) {
    x[is.na(x)] <- na_fill
    if (!is.null(y)) y[is.na(y)] <- na_fill
  }
  
  # 4. Remove invalid variables
  if (isTRUE(remove_zero_var)) {
    keep_x <- apply(x, 2, \(v) {
      sum(is.finite(v)) >= 3L && stats::sd(v, na.rm = TRUE) > 0
    })
    x <- x[, keep_x, drop = FALSE]
    
    if (!is.null(y)) {
      keep_y <- apply(y, 2, \(v) {
        sum(is.finite(v)) >= 3L && stats::sd(v, na.rm = TRUE) > 0
      })
      y <- y[, keep_y, drop = FALSE]
    }
  }
  
  if (ncol(x) == 0L) {
    stop("No valid variables remained in x.")
  }
  
  if (!is.null(y) && ncol(y) == 0L) {
    stop("No valid variables remained in y.")
  }
  
  if (is.null(y) && ncol(x) < 2L) {
    stop("At least two variables are required in x.")
  }
  
  # 5. Calculate correlations
  # 在后续步骤中统一进行 P 值校正
  test <- psych::corr.test(
    x, y = y, method = method, adjust = "none", ci = FALSE, ...
  )
  
  r_mat <- test$r
  p_mat <- test$p
  
  # 6. Multiple testing correction
  q_mat <- p_mat
  
  if (is.null(y)) {
    # 单矩阵仅对非重复变量对进行校正
    idx <- lower.tri(p_mat)
    q_mat[idx] <- stats::p.adjust(p_mat[idx], method = adjust)
    q_mat[upper.tri(q_mat)] <- t(q_mat)[upper.tri(q_mat)]
  } else {
    # 双矩阵对全部 x-y 变量对进行校正
    q_mat[] <- stats::p.adjust(as.vector(p_mat), method = adjust)
  }
  
  result <- list(r = r_mat, pval = p_mat, padj = q_mat)
  
  if (output == "matrix") {
    return(result)
  }
  
  # 7. Convert results to long format
  idx <- if (is.null(y)) {
    which(lower.tri(r_mat))
  } else {
    seq_along(r_mat)
  }
  
  long_df <- data.frame(
    name_x = rownames(r_mat)[row(r_mat)[idx]],
    name_y = colnames(r_mat)[col(r_mat)[idx]],
    r    = r_mat[idx],
    pval = p_mat[idx],
    padj = q_mat[idx],
    check.names = FALSE
  ) |>
    dplyr::mutate(
      abs_r = abs(r),
      cor_type = dplyr::case_when(
        is.na(r) ~ NA_character_,
        r > 0 ~ "positive",
        r < 0 ~ "negative",
        TRUE ~ "zero"
      )
    ) |>
    dplyr::arrange(padj, dplyr::desc(abs_r))
  
  # 8. Format output
  if (output == "long") {
    return(long_df)
  }
  
  result$long_df <- long_df
  result$method <- method
  result$adjust <- adjust
  
  return(result)
}


#### tidy_correlation 20261201 ####

# 根据相关系数及 P 值筛选相关性矩阵
#
# r_mat      : 相关系数矩阵
# p_mat      : P 值或校正 P 值矩阵
# r_cut      : 相关系数绝对值阈值
# p_cut      : P 值阈值
# only_signif: 是否仅保留显著相关性
# remove_diag: 是否排除同名变量之间的相关性
#
# only_signif = FALSE:
#   根据显著相关性筛选行列，保留子矩阵中的原始结果。
# only_signif = TRUE:
#   不显著的相关系数设为 0，P 值设为 1。
#
# remove_diag = TRUE 时，不允许自相关参与显著性筛选。
# 显著性判定条件为 abs(r) >= r_cut 且 p < p_cut。

#' @title Filter Correlation Matrices
#' @description Filter correlation and P-value matrices according
#'   to correlation magnitude and statistical significance.
#' @param r_mat A named correlation matrix.
#' @param p_mat A named matrix of raw or adjusted P-values.
#' @param r_cut Minimum absolute correlation coefficient.
#' @param p_cut P-value significance threshold.
#' @param only_signif Whether to replace non-significant
#'   correlations with zero and their P-values with one.
#' @param remove_diag Whether to exclude correlations between
#'   variables with identical row and column names from selection.
#' @return A list containing the filtered matrices r_mat and p_mat.
#' @export

tidy_correlation <- function(
    r_mat, p_mat, r_cut = 0, p_cut = 0.05,
    only_signif = FALSE, remove_diag = FALSE
) {
  # 1. Prepare input matrices
  r_mat <- .check_profile(r_mat)
  p_mat <- .check_profile(p_mat)
  
  if (is.null(rownames(r_mat)) || is.null(colnames(r_mat)) ||
      is.null(rownames(p_mat)) || is.null(colnames(p_mat))) {
    stop("r_mat and p_mat must have row and column names.")
  }
  
  # 按照 r_mat 的行列顺序对齐两个矩阵
  common_rows <- intersect(rownames(r_mat), rownames(p_mat))
  common_cols <- intersect(colnames(r_mat), colnames(p_mat))
  r_mat <- r_mat[common_rows, common_cols, drop = FALSE]
  p_mat <- p_mat[common_rows, common_cols, drop = FALSE]

  # 2. Identify significant correlations
  signif_mat <- abs(r_mat) >= r_cut & p_mat < p_cut
  signif_mat[is.na(signif_mat)] <- FALSE
  
  # 排除同名变量之间的相关性
  if (isTRUE(remove_diag)) {
    self_mat <- outer(rownames(r_mat), colnames(r_mat), `==`)
    signif_mat[self_mat] <- FALSE
  }
  
  # 3. Filter rows and columns
  keep_rows <- rowSums(signif_mat) > 0
  keep_cols <- colSums(signif_mat) > 0
  r_mat <- r_mat[keep_rows, keep_cols, drop = FALSE]
  p_mat <- p_mat[keep_rows, keep_cols, drop = FALSE]
  
  # 4. Mask non-significant correlations
  if (isTRUE(only_signif)) {
    signif_mat <- signif_mat[keep_rows, keep_cols, drop = FALSE]
    r_mat[!signif_mat] <- 0
    p_mat[!signif_mat] <- 1
  }
  
  # 5. Format output
  result <- list(r_mat = r_mat, p_mat = p_mat)
  
  return(result)
}


#### tidy_graph_from_adjacency 20261201 ####

# 根据邻接矩阵构建网络并提取节点和边属性
#
# adjacency    : 网络邻接矩阵
# prefix       : 导出文件名称前缀
# mode         : 网络构建方式
# weighted     : 是否构建加权网络
# interaction  : 连边保留方式
#   all           : 保留所有连边
#   between_prefix: 仅保留不同节点前缀之间的连边
# prefix_length: 用于区分节点类型的前缀字符数量
# export       : 文件导出格式
#                none / cytoscape / gephi / both
# output_dir   : 文件输出目录
#
# association 保留原始边权重及其正负方向。
# weight 使用 association 的绝对值。
# 连边筛选后保留原始节点，包括孤立节点。
# 默认不导出文件。

#' @title Construct and Tidy a Graph from an Adjacency Matrix
#' @description Construct an igraph network from an adjacency
#'   matrix and extract edge and node attributes, with optional
#'   edge filtering and file export.
#' @param adjacency A square numeric adjacency matrix with
#'   identical row and column names.
#' @param prefix Prefix of exported network filenames.
#' @param mode Graph construction mode passed to
#'   `igraph::graph_from_adjacency_matrix()`.
#' @param weighted Whether to construct a weighted graph.
#' @param interaction Whether to retain all edges or only edges
#'   connecting nodes with different prefixes.
#' @param prefix_length Number of leading characters used to
#'   identify node types.
#' @param export Export format: "none", "cytoscape", "gephi",
#'   or "both".
#' @param output_dir Directory for exported network files.
#' @return A list containing graph, edge_df, node_df,
#'   and files.
#' @export

tidy_graph_from_adjacency <- function(
  adjacency, prefix = NULL,
  mode = c("undirected", "directed", "max", "min", "upper", "lower", "plus"),
  weighted = TRUE, interaction = c("all", "between_prefix"),
  prefix_length = 1, export = c("none", "cytoscape", "gephi", "both"),
  output_dir = "."
) {
  # 1. Prepare adjacency matrix
  mode <- match.arg(mode)
  interaction <- match.arg(interaction)
  export <- match.arg(export)
  adjacency <- .check_profile(adjacency)
  
  if (nrow(adjacency) != ncol(adjacency)) {
    stop("adjacency must be a square matrix.")
  }
  
  # 2. Construct network
  graph <- igraph::graph_from_adjacency_matrix(
    adjacency, mode = mode, diag = FALSE,
    weighted = if (isTRUE(weighted)) "weight" else NULL
  )
  
  # 保留原始关联方向，使用绝对值作为网络权重
  if (isTRUE(weighted)) {
    igraph::E(graph)$association <- igraph::E(graph)$weight
    igraph::E(graph)$weight <- abs(igraph::E(graph)$weight)
  }
  
  # 3. Filter edges by node prefixes
  if (interaction == "between_prefix") {
    edge_mat <- igraph::as_edgelist(graph, names = TRUE)
    
    source_prefix <- substr(edge_mat[, 1], 1, prefix_length)
    target_prefix <- substr(edge_mat[, 2], 1, prefix_length)
    
    graph <- igraph::delete_edges(
      graph, which(source_prefix == target_prefix)
    )
  }
  
  # 4. Extract edge and node attributes
  edge_mat <- igraph::as_edgelist(graph, names = TRUE)
  edge_n <- igraph::ecount(graph)
  
  edge_df <- data.frame(
    source = edge_mat[, 1],
    target = edge_mat[, 2],
    weight = if (isTRUE(weighted)) {
      igraph::E(graph)$weight
    } else {
      rep(1, edge_n)
    },
    association = if (isTRUE(weighted)) {
      igraph::E(graph)$association
    } else {
      rep(1, edge_n)
    },
    check.names = FALSE
  )
  
  node_df <- data.frame(
    node = igraph::V(graph)$name,
    degree = igraph::degree(graph),
    check.names = FALSE
  )
  
  # 5. Export network files
  file_list <- character()
  
  if (export != "none") {
    if (is.null(prefix) || !nzchar(prefix)) {
      stop("prefix is required when export is not 'none'.")
    }
    
    if (!dir.exists(output_dir)) {
      stop("output_dir does not exist: ", output_dir)
    }
    
    edge_file <- file.path(
      output_dir, paste0(prefix, "_network_edge.tsv")
    )
    
    node_file <- file.path(
      output_dir, paste0(prefix, "_network_node.tsv")
    )
    
    utils::write.table(
      edge_df, edge_file, sep = "\t",
      row.names = FALSE, quote = FALSE
    )
    
    utils::write.table(
      node_df, node_file, sep = "\t",
      row.names = FALSE, quote = FALSE
    )
    
    file_list <- c(
      edge = edge_file,
      node = node_file
    )
    
    if (export %in% c("cytoscape", "both")) {
      gml_file <- file.path(
        output_dir, paste0(prefix, "_network.gml")
      )
      
      igraph::write_graph(graph, gml_file, format = "gml")
      
      file_list <- c(file_list, cytoscape = gml_file)
    }
    
    if (export %in% c("gephi", "both")) {
      graphml_file <- file.path(
        output_dir, paste0(prefix, "_network.graphml")
      )
      
      igraph::write_graph(graph, graphml_file, format = "graphml")
      
      file_list <- c(file_list, gephi = graphml_file)
    }
  }
  
  # 6. Format output
  result <- list(
    graph = graph, edge_df = edge_df,
    node_df = node_df, files = file_list
  )
  
  return(result)
}
