#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20250308, 20261205 ####

# 20250327: update parameters and add group mean abundance.
# 20250517: rename script from calcu_stamp to plot_stamp.
# 20260301: update parameters and add multiple-group analysis.
# 20260502: update functions.
# 20260916: standardize documentation and naming style.
# 20260923: clarify metadata arguments and standardize documentation.
# 20261205: rename calcu_ to calc_, reuse internal utilities,
#           standardize statistical thresholds and result columns,
#           optimize group mean calculation and STAMP visualization.

#### .check_stamp_input 20261205 ####

# 整理 STAMP 差异分析输入数据
#
# profile    : 行为 feature、列为 sample 的数值矩阵
# sample_meta: 样本信息表
# sample_col : 样本 ID 列名
# group_col  : 样本分组列名
# group_level: 指定保留的分组及顺序
# two_group  : 是否仅允许两个分组

.check_stamp_input <- function(
    profile, sample_meta, sample_col, group_col,
    group_level = NULL, two_group = FALSE
) {
  # 1. Prepare sample metadata
  .check_columns(
    sample_meta, c(sample_col, group_col), object = "sample_meta"
  )
  
  meta <- data.frame(
    sample = as.character(sample_meta[[sample_col]]),
    group = as.character(sample_meta[[group_col]]),
    check.names = FALSE
  )
  
  meta <- dplyr::filter(meta, !is.na(sample), !is.na(group))
  
  # 2. Align profile and metadata
  aligned <- .align_profile_meta(profile, meta)
  profile <- .check_profile(aligned$profile)
  meta <- aligned$sample_meta
  
  # 3. Prepare group levels
  if (is.null(group_level)) {
    group_level <- unique(meta$group)
  }
  
  group_level <- as.character(group_level)
  
  if (!all(group_level %in% meta$group)) {
    stop("Some group levels were not found in matched samples.")
  }
  
  group_level <- unique(group_level)
  
  if (length(group_level) < 2L) {
    stop("At least two groups are required.")
  }
  
  if (isTRUE(two_group) && length(group_level) != 2L) {
    stop("This function only supports two-group comparisons.")
  }
  
  keep <- meta$group %in% group_level
  
  profile <- profile[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]
  meta$group <- factor(meta$group, levels = group_level)
  
  # 4. Calculate group mean abundance
  mean_df <- lapply(group_level, \(x) {
    rowMeans(profile[, meta$group == x, drop = FALSE], na.rm = TRUE)
  }) |>
    stats::setNames(group_level) |>
    data.frame(check.names = FALSE)
  
  mean_df <- data.frame(
    name = rownames(profile), mean_df, check.names = FALSE
  )
  
  # 5. Format output
  result <- list(
    profile = profile,
    sample_meta = meta,
    group_level = group_level,
    mean_df = mean_df
  )
  
  return(result)
}


#### .add_p_q_label 20261205 ####

# 整理统计检验结果中的 P 值及显著性标签
#
# data: 包含 p 列的统计检验结果
#
# pval: 原始 P 值
# padj: BH-adjusted P value
# plab: 原始 P 值显著性标签
# qlab: 校正 P 值显著性标签

.add_p_q_label <- function(data) {
  data <- data |>
    dplyr::ungroup() |>
    dplyr::rename(pval = p) |>
    dplyr::mutate(
      plab = add_plab(pval, format = 1),
      padj = stats::p.adjust(pval, method = "BH"),
      qlab = add_plab(padj, format = 1)
    ) |>
    dplyr::relocate(plab, padj, qlab, .after = pval) |>
    dplyr::select(-dplyr::any_of(".y.")) |>
    dplyr::rename_with(~ gsub("\\.", "_", .x))
  
  return(data)
}


#### calc_stamp 20261205 ####

# 计算两组 feature 的差异及置信区间
#
# profile     : 行为 feature、列为 sample 的数值矩阵
# sample_meta : 样本信息表
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# comparison  : 两个比较组，第一个组 vs 第二个组
# method      : wilcox / t
# var_equal   : t-test 是否假设两组方差相等
# exact       : Wilcoxon 检验是否使用 exact P value
# q_cut       : 校正 P 值阈值
# p_cut       : 原始 P 值阈值，优先于 q_cut
# add_enriched: 是否添加差异方向
#
# method = "t":
#   estimate 为两组算术均值之差。
#   conf_low 和 conf_high 为均值差的置信区间。
#
# method = "wilcox":
#   estimate 为 Hodges-Lehmann location shift estimate。
#   conf_low 和 conf_high 为位置差的置信区间。
#
# comparison 中第一个组为 numerator，第二个组为 denominator。
# estimate > 0 表示偏向第一个组。
# estimate < 0 表示偏向第二个组。

#' @title Calculate Two-Group Differences for STAMP Plots
#' @description Perform two-group differential analysis using
#'   Wilcoxon rank-sum tests or two-sample t-tests, and calculate
#'   group means, effect estimates, confidence intervals,
#'   and adjusted P values.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param comparison Two groups ordered as numerator and denominator.
#' @param method Statistical test: "wilcox" or "t".
#' @param var_equal Whether to assume equal variances for t-tests.
#' @param exact Whether to calculate exact Wilcoxon P values.
#' @param q_cut Adjusted P-value threshold.
#' @param p_cut Raw P-value threshold. Takes precedence over q_cut.
#' @param add_enriched Whether to report the enriched group.
#' @return A feature-level data frame containing group means,
#'   effect estimates, confidence intervals, test statistics,
#'   raw and adjusted P values, and optional enrichment directions.
#' @export

calc_stamp <- function(
  profile, sample_meta, sample_col = "sample", group_col = "group",
  comparison = NULL, method = c("wilcox", "t"),
  var_equal = FALSE, exact = NULL,
  q_cut = .2, p_cut = NULL, add_enriched = TRUE
) {
  # 1. Prepare analysis input
  method <- match.arg(method)
  
  data <- .check_stamp_input(
    profile, sample_meta, sample_col, group_col,
    group_level = comparison, two_group = TRUE
  )
  
  profile <- data$profile
  meta <- data$sample_meta
  comparison <- data$group_level
  mean_df <- data$mean_df
  
  # 2. Prepare long-format data
  test_df <- .profile_long(profile) |>
    dplyr::left_join(meta, by = "sample") |>
    dplyr::group_by(name)
  
  # 3. Perform statistical tests
  if (method == "t") {
    result_df <- rstatix::t_test(
      test_df, value ~ group,
      var.equal = var_equal, detailed = TRUE
    ) |>
      dplyr::select(-dplyr::any_of(c("estimate1", "estimate2")))
    
    result_df$method <- if (isTRUE(var_equal)) {
      "Two Sample t-test"
    } else {
      "Welch Two Sample t-test"
    }
    
  } else {
    result_df <- rstatix::wilcox_test(
      test_df, value ~ group,
      exact = exact, detailed = TRUE
    )
  }
  
  # 4. Adjust P values and add group means
  result_df <- result_df |>
    .add_p_q_label() |>
    dplyr::left_join(mean_df, by = "name") |>
    dplyr::relocate(
      dplyr::all_of(comparison), .after = estimate
    )
  
  # 5. Determine enrichment direction
  if (isTRUE(add_enriched)) {
    p <- if (is.null(p_cut)) result_df$padj else result_df$pval
    cutoff <- if (is.null(p_cut)) q_cut else p_cut
    
    result_df$enriched <- dplyr::case_when(
      result_df$estimate > 0 & p < cutoff ~ comparison[1],
      result_df$estimate < 0 & p < cutoff ~ comparison[2],
      TRUE ~ "none"
    )
  }
  
  # 6. Attach analysis information
  attr(result_df, "comparison") <- comparison
  attr(result_df, "method") <- method
  
  return(result_df)
}

#### plot_stamp 20261205 ####

# 绘制 STAMP 风格差异分析图
#
# data       : calc_stamp() 生成的差异分析结果
# top_n      : 按绝对效应量筛选前 top_n 个 feature
# comparison : 两个比较组及顺序
# group_color: 两个分组的颜色
# left_xlab  : 左侧图横坐标标题
# left_title : 左侧图标题
# mid_xlab   : 中间图横坐标标题
# mid_title  : 中间图标题
# right_xlab : 右侧图横坐标标题
# right_title: 右侧图标题
# show_label : 右侧需要展示的统计量列名
# ...        : 传递给 ggplot2::theme() 的额外参数
#
# 左侧：两组 mean abundance。
# 中间：效应量及置信区间。
# 右侧：P 值、校正 P 值或显著性标签。
#
# top_n = NULL 时保留全部 feature。
# mid_xlab = NULL 时根据统计方法自动生成横坐标标题。

#' @title Draw STAMP-Style Differential Analysis Plots
#' @description Visualize group means, effect estimates,
#'   confidence intervals, and significance statistics
#'   using a three-panel STAMP-style layout.
#' @param data A differential analysis result data frame.
#' @param top_n Number of features retained by absolute effect size.
#'   NULL retains all features.
#' @param comparison Two comparison groups.
#' @param group_color Named or unnamed vector of group colors.
#' @param left_xlab X-axis label of the left panel.
#' @param left_title Title of the left panel.
#' @param mid_xlab X-axis label of the middle panel.
#'   NULL determines the label from the analysis method.
#' @param mid_title Title of the middle panel.
#' @param right_xlab X-axis label of the right panel.
#' @param right_title Title of the right panel.
#' @param show_label Column displayed in the right panel.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A patchwork plot object with plotting data retained
#'   in the plot_df attribute.
#' @export

plot_stamp <- function(
  data, top_n = 10, comparison = NULL,
  group_color = c("#E69F00", "#56B4E9"),
  left_xlab = "Mean proportion (%)",
  left_title = "Relative abundance (%)",
  mid_xlab = NULL, mid_title = "95% confidence intervals",
  right_xlab = "", right_title = "FDR",
  show_label = "padj", ...
) {
  # 1. Prepare analysis information
  method <- attr(data, "method")
  
  if (is.null(comparison)) {
    comparison <- attr(data, "comparison")
  }
  
  data <- data.frame(data, check.names = FALSE)
  
  if (is.null(comparison)) {
    .check_columns(data, c("group1", "group2"))
    comparison <- as.character(unlist(data[1, c("group1", "group2")]))
  }
  
  .check_columns(
    data,
    c("name", "estimate", "conf_low", "conf_high", comparison, show_label)
  )
  
  if (!"enriched" %in% colnames(data)) {
    data$enriched <- "none"
  }
  
  if (is.null(mid_xlab)) {
    mid_xlab <- if (identical(method, "wilcox")) {
      "Location shift (%)"
    } else if (identical(method, "t")) {
      "Difference in mean proportions (%)"
    } else {
      "Effect estimate"
    }
  }
  
  # 2. Prepare plotting data
  plot_df <- data |>
    dplyr::filter(is.finite(estimate)) |>
    dplyr::mutate(
      abs_estimate = abs(estimate),
      enriched = dplyr::coalesce(enriched, "none")
    ) |>
    dplyr::arrange(dplyr::desc(abs_estimate))
  
  if (!is.null(top_n)) {
    plot_df <- utils::head(plot_df, top_n)
  }
  
  if (nrow(plot_df) == 0L) {
    stop("No valid features remained for plotting.")
  }
  
  plot_df <- plot_df |>
    dplyr::arrange(dplyr::desc(estimate)) |>
    dplyr::mutate(
      name = factor(name, levels = name)
    )
  
  name_level <- levels(plot_df$name)
  
  # 3. Prepare group mean abundance
  abundance_df <- plot_df |>
    dplyr::select(name, dplyr::all_of(comparison)) |>
    tidyr::pivot_longer(
      cols = -name, names_to = "group", values_to = "value"
    ) |>
    dplyr::mutate(
      group = factor(group, levels = comparison)
    )
  
  group_color <- .resolve_group_colors(comparison, group_color)
  group_color <- c(group_color, none = "grey80")
  
  # 4. Prepare background stripes
  stripe_id <- which(seq_len(nrow(plot_df)) %% 2L == 0L)
  stripe_df <- data.frame(
    ymin = stripe_id - .5,
    ymax = stripe_id + .5
  )
  
  stripe_layer <- ggplot2::geom_rect(
    data = stripe_df, ggplot2::aes(ymin = ymin, ymax = ymax),
    xmin = -Inf, xmax = Inf, fill = "grey95", color = NA,
    inherit.aes = FALSE
  )
  
  # 5. Prepare common theme
  common_theme <- ggplot2::theme(
    panel.background = ggplot2::element_rect(fill = "transparent"),
    panel.grid = ggplot2::element_blank(),
    axis.ticks.length = grid::unit(.4, "lines"),
    axis.ticks = ggplot2::element_line(color = "black"),
    axis.line = ggplot2::element_line(color = "black"),
    axis.title.x = ggplot2::element_text(color = "black", size = 12),
    axis.text = ggplot2::element_text(color = "black", size = 12),
    plot.title = ggplot2::element_text(
      size = 12, color = "black", hjust = .5,
      margin = ggplot2::margin(0, 0, .3, 0, "cm")
    )
  )
  
  # 6. Draw mean abundance panel
  p1 <- ggplot2::ggplot(
    abundance_df, ggplot2::aes(value, name, fill = group)
  ) +
    stripe_layer +
    ggplot2::geom_col(
      position = "dodge", width = .7, color = "black"
    ) +
    ggplot2::scale_y_discrete(
      limits = name_level,
      labels = \(x) stringr::str_wrap(x, width = 35),
      expand = c(0, .5)
    ) +
    ggplot2::scale_fill_manual(
      values = group_color, breaks = comparison
    ) +
    ggplot2::labs(y = "", x = left_xlab, title = left_title) +
    common_theme +
    ggplot2::theme(
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(
        size = 10, color = "black",
        vjust = .5, hjust = .5
      ),
      legend.position = "bottom",
      legend.background = ggplot2::element_rect(fill = "transparent"),
      legend.direction = "horizontal",
      legend.key.width = grid::unit(.7, "cm"),
      legend.key.height = grid::unit(.4, "cm")
    )
  
  # 7. Draw effect estimate and confidence interval panel
  p2 <- ggplot2::ggplot(
    plot_df, ggplot2::aes(estimate, name, fill = enriched)
  ) +
    stripe_layer +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = conf_low, xmax = conf_high),
      width = .3, linewidth = .3, orientation = "y"
    ) +
    ggplot2::geom_point(shape = 21, size = 4) +
    ggplot2::geom_vline(
      xintercept = 0, linetype = "dashed",
      color = "black", linewidth = .3
    ) +
    ggplot2::scale_y_discrete(
      limits = name_level, expand = c(0, .5)
    ) +
    ggplot2::scale_fill_manual(values = group_color) +
    ggplot2::labs(y = "", x = mid_xlab, title = mid_title) +
    common_theme +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      legend.position = "none"
    )
  
  # 8. Draw significance label panel
  label_vec <- plot_df[[show_label]]
  
  plot_df$label <- if (is.numeric(label_vec)) {
    sprintf("%.4f", label_vec)
  } else {
    as.character(label_vec)
  }
  
  p3 <- ggplot2::ggplot(
    plot_df, ggplot2::aes(x = 0, y = name, label = label)
  ) +
    ggplot2::geom_text(
      color = "black", vjust = .5,
      fontface = "bold", size = 4
    ) +
    ggplot2::scale_y_discrete(
      limits = name_level, expand = c(0, .5)
    ) +
    ggplot2::labs(x = right_xlab, title = right_title) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 12, color = "black", hjust = .5,
        margin = ggplot2::margin(0, 0, .3, 0, "cm")
      )
    )
  
  # 9. Combine panels
  p <- patchwork::wrap_plots(
    p1, p2, p3, nrow = 1, widths = c(5, 5, 1)
  ) &
    ggplot2::theme(...)
  
  # 10. Attach plotting data
  attr(p, "plot_df") <- plot_df
  
  return(p)
}


#### calc_stamp_multiple 20261205 ####

# 计算多组 feature 的总体差异
#
# profile    : 行为 feature、列为 sample 的数值矩阵
# sample_meta: 样本信息表
# sample_col : 样本 ID 列名
# group_col  : 样本分组列名
# group_level: 指定保留的分组及顺序
# method     : kruskal / anova
#
# method = "kruskal":
#   使用 Kruskal-Wallis rank sum test。
#
# method = "anova":
#   使用 one-way analysis of variance。
#
# 两种检验均为 omnibus test，不进行事后两两比较。
# 输出各组均值及总体检验结果。

#' @title Calculate Multiple-Group Differences
#' @description Perform feature-level omnibus tests using
#'   Kruskal-Wallis tests or one-way ANOVA and report group
#'   means, test statistics, and adjusted P values.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param group_level Optional group selection and ordering.
#' @param method Statistical test: "kruskal" or "anova".
#' @return A feature-level data frame containing group means,
#'   omnibus test statistics, raw and adjusted P values,
#'   and significance labels.
#' @export

calc_stamp_multiple <- function(
  profile, sample_meta, sample_col = "sample", group_col = "group",
  group_level = NULL, method = c("kruskal", "anova")
) {
  # 1. Prepare analysis input
  method <- match.arg(method)
  
  data <- .check_stamp_input(
    profile, sample_meta, sample_col, group_col,
    group_level = group_level, two_group = FALSE
  )
  
  profile <- data$profile
  meta <- data$sample_meta
  group_level <- data$group_level
  mean_df <- data$mean_df
  
  # 2. Prepare long-format data
  test_df <- .profile_long(profile) |>
    dplyr::left_join(meta, by = "sample") |>
    dplyr::group_by(name)
  
  # 3. Perform omnibus tests
  if (method == "kruskal") {
    test_result_df <- rstatix::kruskal_test(
      test_df, value ~ group
    )
    
  } else {
    test_result_df <- rstatix::anova_test(
      test_df, value ~ group
    ) |>
      data.frame(check.names = FALSE) |>
      dplyr::select(
        -dplyr::any_of(c("p<.05", "Effect"))
      ) |>
      dplyr::mutate(method = "ANOVA-test")
  }
  
  # 4. Adjust P values and add group means
  result_df <- test_result_df |>
    .add_p_q_label()
  
  result_df <- dplyr::left_join(
    mean_df, result_df, by = "name"
  )
  
  # 5. Attach analysis information
  attr(result_df, "group_level") <- group_level
  attr(result_df, "method") <- method
  
  return(result_df)
}
