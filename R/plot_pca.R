#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20230915, 20261201 ####

# 20250107: add group labels, legend, label size, and grid options.
# 20250115: add sample labels and update group-label parameters.
# 20250317: update functions.
# 20250417: delegate plotting to plot_dim().
# 20250419: add sample and group selection options to plot_pca().
# 20250526: update functions.
# 20260916: rename PCA functions to lowercase and standardize
#           documentation and naming.
# 20260923: clarify metadata argument names and remove Chinese
#           text from Roxygen documentation.
# 20261201: standardize function and argument names, reuse internal
#           utilities, refine PCA calculations, and update plot_dim()
#           integration.


#### calc_pca 20261201 ####

# 计算 PCA 坐标及解释方差百分比
#
# profile        : 行为 feature、列为 sample 的数值矩阵
# n_dim          : 返回的 PCA 轴数
# cumulative_var : 累积解释方差百分比阈值，NULL 表示使用 n_dim
# remove_zero_var: 是否删除零方差 feature
# na_fill        : 缺失值替换值，NULL 表示不填充
#
# PCA 使用中心化和标准化后的数据。
# cumulative_var 使用 (0, 100] 的百分比尺度。
# 累积解释度使用原始精度计算，仅展示时进行舍入。

#' @title Calculate Principal Component Analysis
#' @description Perform principal component analysis on a
#'   feature-by-sample matrix and extract sample coordinates
#'   and explained variance percentages.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param n_dim Number of principal components retained.
#' @param cumulative_var Optional cumulative explained variance
#'   threshold expressed as a percentage.
#' @param remove_zero_var Whether to remove zero-variance features.
#' @param na_fill Optional value used to replace missing observations.
#' @return A list containing sample coordinates, the number of
#'   retained dimensions, explained variance percentages, and axis labels.
#' @export

calc_pca <- function(
  profile, n_dim = 2, cumulative_var = NULL,
  remove_zero_var = TRUE, na_fill = 0
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  if (ncol(profile) < 2L) {
    stop("PCA requires at least two samples.")
  }
  
  if (!is.null(na_fill)) {
    profile[is.na(profile)] <- na_fill
  }
  
  # 删除零方差 feature
  if (isTRUE(remove_zero_var)) {
    keep <- apply(profile, 1, stats::sd) > 0
    profile <- profile[keep, , drop = FALSE]
  }
  
  if (nrow(profile) == 0L) {
    stop("No valid features remained for PCA.")
  }
  
  # 2. Perform PCA
  pca <- stats::prcomp(t(profile), center = TRUE, scale. = TRUE)
  
  # 3. Calculate explained variance percentages
  eigenvalue <- pca$sdev^2 / sum(pca$sdev^2) * 100

  # 根据累积解释度确定输出轴数
  if (!is.null(cumulative_var)) {
    if (cumulative_var <= 0 || cumulative_var > 100) {
      stop("cumulative_var must be within (0, 100].")
    }
    cumulative_pct <- cumsum(eigenvalue)
    cumulative_pct[length(cumulative_pct)] <- 100
    n_dim <- which(cumulative_pct >= cumulative_var)[1]
  }
  
  n_dim <- min(n_dim, ncol(pca$x))
  
  if (n_dim < 1L) {
    stop("At least one principal component must be retained.")
  }
  
  # 4. Prepare sample coordinates
  pca_points <- data.frame(
    pca$x[, seq_len(n_dim), drop = FALSE],
    check.names = FALSE
  ) |>
    tibble::rownames_to_column("sample")
  
  axis_names <- paste0("PC", seq_len(n_dim))
  
  # 5. Format output
  result <- list(
    point = pca_points, n_dim = n_dim,
    eigenvalue = eigenvalue,
    eig_lab = paste0(
      axis_names, " (", round(eigenvalue[seq_len(n_dim)], 2), "%)"
    )
  )
  
  return(result)
}


#### plot_pca 20261201 ####

# 绘制 PCA 降维图
#
# profile        : 行为 feature、列为 sample 的数值矩阵
# sample_meta    : 样本分组信息表
# sample_col     : 样本 ID 列名
# group_col      : 样本分组列名
# group_level    : 分组展示顺序
# group_color    : 分组颜色向量
# keep_sample    : 指定保留的样本
# keep_group     : 指定保留的分组
# title          : 图标题
# subtitle       : 图副标题
# xlab           : x 轴标题，默认显示第一轴解释度
# ylab           : y 轴标题，默认显示第二轴解释度
# legend_title   : 图例标题
# remove_zero_var: 是否删除零方差 feature
# na_fill        : 缺失值替换值
# ...            : 传递给 plot_dim() 的绘图及主题参数
#
# 在 PCA 计算前完成样本及分组筛选。
# 使用 calc_pca() 完成 PCA 降维。
# 使用 plot_dim() 完成降维结果的可视化。

#' @title Draw Principal Component Analysis Plots
#' @description Perform principal component analysis and visualize
#'   sample relationships using the first two principal components.
#' @inheritParams calc_pca
#' @inheritParams plot_dim
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param keep_sample Optional sample identifiers retained for analysis.
#' @param keep_group Optional group names retained for analysis.
#' @param ... Additional plotting and theme arguments passed to
#'   `plot_dim()`.
#' @return A ggplot object with plotting data and explained variance
#'   percentages retained as attributes.
#' @export

plot_pca <- function(
  profile, sample_meta, sample_col = "sample", group_col = "group",
  group_level = NULL, group_color = NULL,
  keep_sample = NULL, keep_group = NULL,
  title = NULL, subtitle = NULL, 
  xlab = NULL, ylab = NULL, legend_title = NULL,
  remove_zero_var = TRUE, na_fill = 0, ...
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
  
  # 2. Align profile and metadata
  aligned <- .align_profile_meta(profile, meta, sample_col = "sample")
  profile <- aligned$profile
  meta <- aligned$sample_meta
  
  # 3. Perform PCA
  pca <- calc_pca(
    profile, n_dim = 2, na_fill = na_fill,
    remove_zero_var = remove_zero_var
  )
  
  if (pca$n_dim < 2L) {
    stop("Fewer than two principal components were obtained.")
  }
  
  # 4. Prepare plotting data
  plot_df <- pca$point |>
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
  if (is.null(xlab)) xlab <- pca$eig_lab[1]
  if (is.null(ylab)) ylab <- pca$eig_lab[2]
  if (is.null(title)) title <- "Principal Component Analysis"
  if (is.null(legend_title)) legend_title <- "Group"
  
  # 6. Draw ordination plot
  # 保留默认绘图设置，允许用户通过 ... 覆盖
  plot_args <- utils::modifyList(
    list(label_size = 3, aspect.ratio = 3/4),
    list(...), keep.null = TRUE
  )

  p <- do.call(
    plot_dim, c(
      list(
        data = plot_df, group_level = group_level, group_color = group_color,
        title = title, subtitle = subtitle, xlab = xlab, ylab = ylab,
        legend_title = legend_title
      ),
      plot_args
    )
  )
  
  # 7. Attach analysis results
  attr(p, "plot_df") <- plot_df
  attr(p, "eigenvalue") <- pca$eigenvalue
  
  return(p)
}
