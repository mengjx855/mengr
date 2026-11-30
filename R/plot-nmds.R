#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20250307, 20261129 ####

# 20250417: delegate ordination visualization to plot_dim().
# 20251129: consider adding ANOSIM to NMDS.
# 20260419: update ANOSIM input to use distance matrices.
# 20260827: update NMDS analysis and visualization.
# 20260916: standardize documentation and function style.
# 20260923: clarify metadata argument names.
# 20261129: add calc_nmds(), reuse calc_distance() and plot_dim(),
#           and standardize function and parameter names.

#### calc_nmds 20261129 ####

# 根据丰度表或距离矩阵计算 NMDS
#
# profile     : 行为 feature、列为 sample 的丰度表
# distance    : 已计算的距离矩阵或 dist 对象，优先于 profile
# sample_meta : 样本分组信息表
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# n_dim       : NMDS 降维维度
# dist_method : 距离计算方法
# prefix      : 坐标轴名称前缀，NULL 使用 NMDS
# anosim      : 是否执行 ANOSIM
# permutations: ANOSIM 置换次数
# trymax      : NMDS 最大随机起始尝试次数
# ...         : 传递给 calc_distance() 的额外参数
#
# 使用 vegan::metaMDS() 完成 NMDS 降维。
# 使用 vegan::anosim() 检验组间群落结构差异。
# 返回降维坐标、距离矩阵、Stress 及可选的 ANOSIM 结果。

#' @title Calculate Non-metric Multidimensional Scaling
#' @description Perform non-metric multidimensional scaling (NMDS)
#'   from a feature abundance profile or a precomputed distance
#'   matrix, with optional analysis of similarities (ANOSIM).
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param distance A precomputed distance matrix or dist object.
#'   Takes precedence over profile.
#' @param sample_meta Sample metadata required when anosim = TRUE.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param n_dim Number of NMDS dimensions.
#' @param dist_method Distance calculation method.
#' @param prefix Coordinate axis prefix. NULL uses "NMDS".
#' @param anosim Whether to perform ANOSIM.
#' @param permutations Number of permutations used for ANOSIM.
#' @param trymax Maximum number of random starts attempted by NMDS.
#' @param ... Additional arguments passed to `calc_distance()`.
#' @return A list containing sample coordinates, distances, stress,
#'   the fitted NMDS object, and optional ANOSIM results.
#' @export
calc_nmds <- function(
  profile = NULL, distance = NULL, sample_meta = NULL,
  sample_col = "sample", group_col = "group", n_dim = 2,
  dist_method = "bray", prefix = NULL,
  anosim = FALSE, permutations = 999, trymax = 100, ...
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
  
  if (n_sample <= n_dim) {
    stop("The number of samples must exceed the NMDS dimensionality.")
  }
  
  # 2. Perform NMDS
  nmds <- vegan::metaMDS(
    distance, k = n_dim, trace = 0, trymax = trymax
  )
  
  # 3. Prepare sample coordinates
  if (is.null(prefix)) prefix <- "NMDS"
  
  nmds_points <- data.frame(
    nmds$points, check.names = FALSE
  )
  
  axis_names <- paste0(prefix, seq_len(ncol(nmds_points)))
  
  colnames(nmds_points) <- axis_names
  
  nmds_points <- nmds_points |>
    tibble::rownames_to_column("sample")
  
  result <- list(
    point = nmds_points,
    dist = distance,
    stress = nmds$stress,
    nmds = nmds,
    stress_lab = bquote("Stress =" ~ .(round(nmds$stress, 4)))
  )
  
  # 4. Perform ANOSIM
  if (isTRUE(anosim)) {
    if (is.null(sample_meta)) {
      stop("sample_meta is required when anosim = TRUE.")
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
    
    anosim_result <- vegan::anosim(
      distance, grouping = meta$group,
      permutations = permutations
    )
    
    r <- unname(anosim_result$statistic)
    pval <- anosim_result$signif
    
    # 构建用于绘图的统计标签
    plab <- if (is.na(pval)) {
      quote(italic(p) == "NA")
    } else if (pval < 0.001) {
      quote(italic(p) < 0.001)
    } else {
      bquote(italic(p) == .(pval))
    }
    
    result[["group"]] <- meta
    result[["anosim"]] <- anosim_result
    result[["anosim_r"]] <- r
    result[["anosim_pval"]] <- pval
    result[["anosim_lab"]] <- bquote(
      "ANOSIM: " * R == .(round(r, 4)) ~ "," ~ .(plab)
    )
  }
  
  return(result)
}


#### plot_nmds 20261129 ####

# 绘制 NMDS 降维图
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
# xlab        : x 轴标题
# ylab        : y 轴标题
# legend_title: 图例标题
# anosim      : 是否执行 ANOSIM
# permutations: ANOSIM 置换次数
# trymax      : NMDS 最大随机起始尝试次数
# dist_args   : 传递给 calc_distance() 的额外参数
# ...         : 传递给 plot_dim() 的绘图及主题参数
#
# 使用 calc_distance() 计算样本间距离。
# 使用 calc_nmds() 完成降维及 ANOSIM。
# 使用 plot_dim() 完成降维结果的可视化。

#' @title Draw Non-metric Multidimensional Scaling Plots
#' @description Perform non-metric multidimensional scaling
#'   and visualize sample relationships with stress and optional
#'   ANOSIM statistics.
#' @inheritParams calc_nmds
#' @inheritParams calc_distance
#' @inheritParams plot_dim
#' @param keep_sample Optional sample identifiers retained for analysis.
#' @param keep_group Optional group names retained for analysis.
#' @param dist_args Additional arguments passed to `calc_distance()`.
#' @param ... Additional plotting and theme arguments passed to
#'   `plot_dim()`.
#' @return A ggplot object with plotting data, distances, stress,
#'   the fitted NMDS object, and optional ANOSIM results retained
#'   as attributes.
#' @export

plot_nmds <- function(
  profile = NULL, sample_meta, distance = NULL,
  sample_col = "sample", group_col = "group",
  group_level = NULL, group_color = NULL,
  keep_sample = NULL, keep_group = NULL,
  dist_method = "bray", transform = "hellinger",
  title = NULL, subtitle = NULL,
  xlab = NULL, ylab = NULL, legend_title = NULL,
  anosim = TRUE, permutations = 999, trymax = 100,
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
  
  # 3. Perform NMDS and ANOSIM
  nmds <- calc_nmds(
    distance = distance, sample_meta = meta,
    n_dim = 2, prefix = "X",
    anosim = anosim, permutations = permutations,
    trymax = trymax
  )
  
  # 4. Prepare plotting data
  plot_df <- nmds$point |>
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
  if (is.null(xlab)) xlab <- "NMDS1"
  if (is.null(ylab)) ylab <- "NMDS2"
  if (is.null(legend_title)) legend_title <- "Group"
  
  if (is.null(title)) {
    title <- if (is.null(distance_label)) { "NMDS" } else {
      paste0(stringr::str_to_sentence(distance_label), "-distance NMDS")
    }
  }
  
  # 直接使用 calc_nmds() 生成的统计标签
  if (is.null(subtitle)) {
    subtitle <- nmds$stress_lab
    
    if (isTRUE(anosim)) {
      subtitle <- bquote(
        .(nmds$stress_lab) ~ "," ~ .(nmds$anosim_lab)
      )
    }
  }
  
  # 6. Draw ordination plot
  # 保留默认绘图设置，允许用户通过 ... 覆盖
  plot_args <- utils::modifyList(
    list(label_size = 2, aspect.ratio = 3 / 4),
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
  attr(p, "distance") <- nmds$dist
  attr(p, "NMDS") <- nmds$nmds
  attr(p, "stress") <- nmds$stress
  
  if (isTRUE(anosim)) {
    attr(p, "anosim") <- nmds$anosim
  }
  
  return(p)
}
