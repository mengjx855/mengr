#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20221001, 20261129 ####

# 20221001: add support for different distance methods.
# 20231204: update functions and deprecate check_file_name().
# 20250107: add sample labels, legends, and grid options.
# 20250417: delegate ordination visualization to plot_dim().
# 20250418: add plot_pcoa_box().
# 20250617: add calc_adonis_r2().
# 20250701: update calc_betadisper().
# 20251111: add Hellinger transformation before distance calculation.
# 20251116: use labels() to retrieve distance matrix sample identifiers.
# 20260527: update PCoA-related functions.
# 20260819: move non-PCoA functions to diversity.R.
# 20260916: standardize documentation and variable naming.
# 20260923: clarify metadata argument names.
# 20261129: reuse calc_distance() and plot_dim(), simplify plotting
#           arguments, and standardize function and parameter names.


#### calc_pcoa 20261129 ####

# 根据丰度表或距离矩阵计算 PCoA
#
# profile       : 行为 feature、列为 sample 的丰度表
# distance      : 已计算的距离矩阵或 dist 对象，优先于 profile
# sample_meta   : 样本分组信息表
# sample_col    : 样本 ID 列名
# group_col     : 样本分组列名
# n_dim         : 输出的 PCoA 坐标轴数量
# cumulative_var: 累积解释度阈值，范围 (0, 100]
# dist_method   : 距离计算方法
# prefix        : 坐标轴名称前缀，NULL 使用 PC
# permanova     : 是否执行 PERMANOVA
# permutations  : PERMANOVA 置换次数
# ...           : 传递给 calc_distance() 的额外参数
#
# 特征值解释度以全部正特征值之和作为分母。
# cumulative_var 非 NULL 时，根据累积解释度确定输出轴数。
# 返回降维坐标、距离矩阵、特征值解释度及可选的 PERMANOVA 结果。

#' @title Calculate Principal Coordinates Analysis
#' @description Perform principal coordinates analysis (PCoA)
#'   from a feature abundance profile or a precomputed distance
#'   matrix, with optional PERMANOVA.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param distance A precomputed distance matrix or dist object.
#'   Takes precedence over profile.
#' @param sample_meta Sample metadata required when permanova = TRUE.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param n_dim Number of principal coordinate axes retained.
#' @param cumulative_var Optional cumulative explained-variance
#'   threshold expressed as a percentage.
#' @param dist_method Distance calculation method.
#' @param prefix Coordinate axis prefix. NULL uses "PC".
#' @param permanova Whether to perform PERMANOVA.
#' @param permutations Number of permutations used for PERMANOVA.
#' @param ... Additional arguments passed to `calc_distance()`.
#' @return A list containing sample coordinates, distances,
#'   eigenvalue percentages, axis labels, and optional PERMANOVA results.
#' @export

calc_pcoa <- function(
    profile = NULL, distance = NULL, sample_meta = NULL,
    sample_col = "sample", group_col = "group", n_dim = 2,
    cumulative_var = NULL, dist_method = "bray", prefix = NULL,
    permanova = FALSE, permutations = 999, ...
) {
  # 1. Prepare distance
  if (is.null(distance)) {
    if (is.null(profile)) {
      stop("Either profile or distance must be provided.")
    }
    
    distance <- calc_distance(
      profile = profile, dist_method = dist_method, ...
    )
  } else {
    distance <- stats::as.dist(distance)
  }
  
  n_sample <- attr(distance, "Size")
  
  if (n_sample < 2L) {
    stop("PCoA requires at least two samples.")
  }
  
  # 2. Perform PCoA
  # 指定累积解释度时，计算全部可用坐标轴
  if (is.null(cumulative_var)) {
    k <- min(n_dim, n_sample - 1L)
  } else {
    if (cumulative_var <= 0 || cumulative_var > 100) {
      stop("cumulative_var must be within (0, 100].")
    }
    
    k <- n_sample - 1L
  }
  
  pcoa <- stats::cmdscale(distance, k = k, eig = TRUE)
  
  # 3. Calculate eigenvalue percentages
  eig <- pcoa$eig
  positive_eig <- eig[eig > 0]
  
  if (length(positive_eig) == 0L) {
    stop("No positive eigenvalues were obtained from PCoA.")
  }
  
  pcoa_eig <- eig / sum(positive_eig) * 100
  
  # 根据累积解释度确定输出轴数
  if (!is.null(cumulative_var)) {
    cumulative_pct <- cumsum(positive_eig) /
      sum(positive_eig) * 100
    
    n_dim <- if (cumulative_var == 100) {
      length(positive_eig)
    } else {
      which(cumulative_pct >= cumulative_var)[1]
    }
  }
  
  n_dim <- min(n_dim, ncol(pcoa$points))
  
  # 4. Prepare sample coordinates
  if (is.null(prefix)) prefix <- "PC"
  
  axis_names <- paste0(prefix, seq_len(n_dim))
  
  pcoa_points <- data.frame(
    pcoa$points[, seq_len(n_dim), drop = FALSE],
    check.names = FALSE
  )
  
  colnames(pcoa_points) <- axis_names
  
  pcoa_points <- pcoa_points |>
    tibble::rownames_to_column("sample")
  
  result <- list(
    point = pcoa_points,
    dist = distance,
    eigenvalue = pcoa_eig,
    eig_lab = paste0(
      axis_names, "(", round(pcoa_eig[seq_len(n_dim)], 2), "%)"
    )
  )
  
  # 5. Perform PERMANOVA
  if (isTRUE(permanova)) {
    if (is.null(sample_meta)) {
      stop("sample_meta is required when permanova = TRUE.")
    }
    
    .check_columns(
      sample_meta, c(sample_col, group_col), object = "sample_meta"
    )
    
    # 按距离矩阵中的样本顺序整理 metadata
    sample_order <- labels(distance)
    
    meta <- sample_meta |>
      dplyr::transmute(
        sample = as.character(.data[[sample_col]]),
        group = factor(.data[[group_col]])
      ) |>
      dplyr::filter(sample %in% sample_order) |>
      dplyr::arrange(match(sample, sample_order))
    
    if (!identical(meta$sample, sample_order)) {
      stop("Sample metadata does not match the distance matrix.")
    }
    
    adonis <- vegan::adonis2(
      distance ~ group, data = meta, permutations = permutations
    )
    
    r2 <- adonis$R2[1]
    r2adj <- calc_adjusted_r2(adonis)
    pval <- adonis$`Pr(>F)`[1]
    
    # 构建用于绘图的统计标签
    plab <- if (is.na(pval)) {
      quote(italic(p) == "NA")
    } else if (pval < 0.001) {
      quote(italic(p) < 0.001)
    } else {
      bquote(italic(p) == .(pval))
    }
    
    result[["group"]] <- meta
    result[["adonis2"]] <- adonis
    result[["adonis2_r2"]] <- r2
    result[["adonis2_r2adj"]] <- r2adj
    result[["adonis2_pval"]] <- pval
    result[["adonis2_lab"]] <- bquote(
      "PERMANOVA: " * R^2 == .(round(r2, 4)) ~ "," ~ .(plab)
    )
  }
  
  return(result)
}


#### plot_pcoa 20261129 ####

# 绘制 PCoA 降维图
#
# profile     : 行为 feature、列为 sample 的丰度表
# sample_meta : 样本分组信息表
# distance    : 已计算的距离矩阵或 dist 对象，优先于 profile
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# group_level : 分组展示顺序
# group_color : 分组颜色向量
# keep_sample : 指定保留的样本
# keep_group  : 指定保留的分组
# dist_method : 距离计算方法
# transform   : 丰度转换方法，NULL 表示不转换
# title       : 图标题
# subtitle    : 图副标题
# xlab        : x 轴标题，默认显示第一轴解释度
# ylab        : y 轴标题，默认显示第二轴解释度
# legend_title: 图例标题
# permanova   : 是否执行 PERMANOVA
# permutations: PERMANOVA 置换次数
# dist_args   : 传递给 calc_distance() 的额外参数
# ...         : 传递给 plot_dim() 的绘图及主题参数
#
# 使用 calc_distance() 计算样本间距离。
# 使用 calc_pcoa() 完成降维及 PERMANOVA。
# 使用 plot_dim() 完成降维结果的可视化。

#' @title Draw Principal Coordinates Analysis Plots
#' @description Perform principal coordinates analysis and visualize
#'   sample relationships with optional PERMANOVA statistics.
#' @inheritParams calc_pcoa
#' @inheritParams calc_distance
#' @inheritParams plot_dim
#' @param keep_sample Optional sample identifiers retained for analysis.
#' @param keep_group Optional group names retained for analysis.
#' @param dist_args Additional arguments passed to `calc_distance()`.
#' @param ... Additional plotting and theme arguments passed to
#'   `plot_dim()`.
#' @return A ggplot object with plotting data, distances, eigenvalue
#'   percentages, and optional PERMANOVA results retained as attributes.
#' @export

plot_pcoa <- function(
  profile = NULL, sample_meta, distance = NULL,
  sample_col = "sample", group_col = "group",
  group_level = NULL, group_color = NULL,
  keep_sample = NULL, keep_group = NULL,
  dist_method = "bray", transform = "hellinger",
  title = NULL, subtitle = NULL,
  xlab = NULL, ylab = NULL, legend_title = NULL,
  permanova = TRUE, permutations = 999,
  dist_args = list(), ...
) {
  # 1. Prepare sample metadata
  .check_columns(sample_meta, c(sample_col, group_col), object = "sample_meta")
  
  meta <- sample_meta |>
    dplyr::transmute(
      sample = as.character(.data[[sample_col]]),
      group = as.character(.data[[group_col]])
    ) |>
    dplyr::filter(!is.na(sample), !is.na(group))
  
  # 根据指定样本及分组筛选 metadata
  if (!is.null(keep_sample)) {
    meta <- dplyr::filter(meta, sample %in% keep_sample)
  }
  
  if (!is.null(keep_group)) {
    meta <- dplyr::filter(meta, group %in% keep_group)
  }
  
  if (anyDuplicated(meta$sample)) {
    stop("Duplicated sample identifiers were found in sample_meta.")
  }
  
  # 2. Calculate or subset distance
  if (is.null(distance)) {
    if (is.null(profile)) {
      stop("Either profile or distance must be provided.")
    }
    
    # 在计算距离前筛选参与分析的样本
    sample_use <- intersect(meta$sample, colnames(profile))
    profile <- profile[, sample_use, drop = FALSE]
    
    distance <- do.call(
      calc_distance,
      c(
        list(
          profile = profile,
          dist_method = dist_method,
          transform = transform
        ),
        dist_args
      )
    )
    
    distance_label <- dist_method

  } else {
    distance <- stats::as.dist(distance)
    distance_label <- attr(distance, "method")
    
    distance_sample <- labels(distance)
    sample_use <- distance_sample[distance_sample %in% meta$sample]
    
    # 仅在需要筛选样本时转换为完整距离矩阵
    if (!identical(sample_use, distance_sample)) {
      distance <- stats::as.dist(
        as.matrix(distance)[sample_use, sample_use, drop = FALSE]
      )
    }
  }
  
  # 3. Perform PCoA and PERMANOVA
  pcoa <- calc_pcoa(
    distance = distance, sample_meta = meta,
    n_dim = 2, prefix = "X",
    permanova = permanova, permutations = permutations
  )
  
  if (ncol(pcoa$point) < 3L) {
    stop("Fewer than two positive PCoA axes were obtained.")
  }
  
  # 4. Prepare plotting data
  plot_df <- pcoa$point |>
    dplyr::left_join(meta, by = "sample")
  
  # 设置分组展示顺序
  if (is.null(group_level)) {
    group_level <- unique(plot_df$group)
  }
  
  group_level <- group_level[group_level %in% plot_df$group]
  
  if (!all(plot_df$group %in% group_level)) {
    stop("group_level must include all retained groups.")
  }
  
  plot_df$group <- factor(plot_df$group, levels = group_level)
  
  # 5. Prepare plot labels
  if (is.null(xlab)) {
    xlab <- paste0("PCoA1 (", round(pcoa$eigenvalue[1], 2), "%)")
  }
  
  if (is.null(ylab)) {
    ylab <- paste0("PCoA2 (", round(pcoa$eigenvalue[2], 2), "%)")
  }
  
  if (is.null(legend_title)) legend_title <- "Group"
  
  if (is.null(title)) {
    title <- if (is.null(distance_label)) { "PCoA" } else {
      paste0(stringr::str_to_sentence(distance_label), "-distance PCoA")
    }
  }
  
  # 直接使用 calc_pcoa() 生成的 PERMANOVA 标签
  if (isTRUE(permanova) && is.null(subtitle)) {
    subtitle <- pcoa$adonis2_lab
  }
  
  # 6. Draw ordination plot
  # 保留默认绘图设置，允许用户通过 ... 覆盖
  plot_args <- utils::modifyList(
    list(label_size = 3, aspect.ratio = 3 / 4),
    list(...), keep.null = TRUE
  )
  
  p <- do.call(
    plot_dim,
    c(
      list(
        data = plot_df,
        group_level = group_level,
        group_color = group_color,
        title = title, subtitle = subtitle,
        xlab = xlab, ylab = ylab,
        legend_title = legend_title
      ),
      plot_args
    )
  )
  
  # 7. Attach analysis results
  attr(p, "plot_df") <- plot_df
  attr(p, "distance") <- pcoa$dist
  attr(p, "eigenvalue") <- pcoa$eigenvalue
  
  if (isTRUE(permanova)) {
    attr(p, "adonis2") <- pcoa$adonis2
  }
  
  return(p)
}
