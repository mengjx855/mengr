#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20260929, 20261129 ####

# 20260929: create a new file plot-boxplot.R to store the general boxplot function.
# 20261029: remove obsolete parameter documentation and clarify statistical comparisons.
# 20261129: reuse internal utilities and standardize function documentation and code style.

#### plot_boxplot 20261129 ####

# 绘制箱线图，可添加样本散点及统计检验结果
#
# data           : 用于绘图的数据框
# x              : x 轴对应的列名
# y              : y 轴对应的数值列名
# fill           : 箱体填充颜色对应的列名，默认与 x 相同
# palette        : 分组颜色向量，支持命名或非命名向量
# overall_method : 整体检验方法，none、anova 或 kruskal.test
# pairwise_method: 两两检验方法，none、t.test 或 wilcox.test
# comparisons    : 两两比较的分组组合，例如 list(c("Con", "Mod"))
# overall_args   : 传递给 stat_compare_means() 的额外参数
# pairwise_args  : 传递给 geom_signif() 的额外参数
# add_points     : 是否添加样本散点
# point_size     : 散点大小
# point_width    : 散点在 x 轴方向的抖动宽度
# point_fill     : 散点填充颜色；NULL 时继承分组颜色
# box_width      : 箱体宽度
# show_legend    : 是否显示填充颜色图例
# title          : 图标题
# xlab           : x 轴标题
# ylab           : y 轴标题
# expand_y       : y 轴顶部额外扩展的比例
# ...            : 传递给 ggplot2::theme() 的额外主题参数
#
# 整体检验和两两检验均基于 x 轴分组，与 fill 无关。
# 两两比较默认返回未经多重检验校正的 P 值。
# 每行数据视为一个独立观测值；配对检验需要提前正确排列数据。
# 返回 ggplot 对象。

#' @title Draw Grouped Boxplots with Statistical Comparisons
#' @description Draw grouped boxplots with individual observations,
#'   optional overall statistical tests, and selected pairwise comparisons.
#'   Statistical comparisons are based on x-axis groups independently
#'   of the fill variable. Pairwise P values are not adjusted for
#'   multiple comparisons.
#' @param data A data frame containing plotting data.
#' @param x Column used for the x-axis.
#' @param y Numeric column used for the y-axis.
#' @param fill Column used for box fill. Defaults to x.
#' @param palette Optional named or unnamed vector of group colors.
#' @param overall_method Overall test: "none", "anova", or "kruskal.test".
#' @param pairwise_method Pairwise test: "none", "t.test", or "wilcox.test".
#' @param comparisons List of group pairs for pairwise comparisons.
#' @param overall_args Additional arguments passed to
#'   `ggpubr::stat_compare_means()`.
#' @param pairwise_args Additional arguments passed to
#'   `ggsignif::geom_signif()`.
#' @param add_points Whether to display individual observations.
#' @param point_size Size of individual points.
#' @param point_width Horizontal jitter width of individual points.
#' @param point_fill Point fill color. NULL inherits the group palette.
#' @param box_width Width of boxplots.
#' @param show_legend Whether to display the fill legend.
#' @param title Plot title.
#' @param xlab X-axis label.
#' @param ylab Y-axis label.
#' @param expand_y Additional upper y-axis space as a fraction
#'   of the plotted y-range.
#' @param ... Additional arguments passed to `ggplot2::theme()`,
#'   allowing customization of the default plot theme.
#' @return A ggplot object.
#' @examples
#' \dontrun{
#' plot_boxplot(iris, x = "Species", y = "Sepal.Length")
#' plot_boxplot(
#'   iris, x = "Species", y = "Sepal.Length",
#'   overall_method = "anova", pairwise_method = "t.test",
#'   comparisons = list(c("setosa", "versicolor"), c("versicolor", "virginica"))
#' )
#' }
#' @importFrom rlang .data
#' @export

plot_boxplot <- function(
    data, x, y, fill = x, palette = NULL,
    overall_method = c("none", "anova", "kruskal.test"),
    pairwise_method = c("none", "t.test", "wilcox.test"),
    comparisons = NULL, overall_args = list(), pairwise_args = list(),
    add_points = TRUE, point_size = 3, point_width = .15,
    point_fill = "white", box_width = .65, show_legend = FALSE, 
    title = NULL, xlab = NULL, ylab = NULL, expand_y = 0, ...
) {
  # 1. Prepare plotting data
  ## match.arg() 从指定选项中选择统计方法，默认使用第一个选项
  overall_method <- match.arg(overall_method)
  pairwise_method <- match.arg(pairwise_method)
  
  .check_columns(data, c(x, y, fill), object = "data")
  
  ## 箱线图要求 y 为数值型变量
  if (!is.numeric(data[[y]])) {
    stop("The y-axis variable must be numeric.")
  }
  
  if (expand_y < 0) {
    stop("expand_y must be non-negative.")
  }
  
  # 检查两两比较组合及对应分组名称
  if (pairwise_method != "none") {
    if (is.null(comparisons) || length(comparisons) == 0L) {
      stop("Please provide comparisons for pairwise testing.")
    }
    if (!is.list(comparisons) || any(lengths(comparisons) != 2L)) {
      stop("comparisons must be a list of group pairs.")
    }
    if (!all(unlist(comparisons) %in% data[[x]])) {
      stop("Some comparison groups are not present in the x-axis variable.")
    }
  }
  
  # 2. Prepare group colors
  if (!is.null(palette)) {
    
    # factor 保留原有分组顺序，字符变量按默认离散尺度顺序排列
    group_level <- if (is.factor(data[[fill]])) {
      levels(droplevels(data[[fill]]))
    } else {
      sort(unique(as.character(data[[fill]])))
    }
    
    palette <- .resolve_group_colors(group_level, palette)
  }
  
  # 3. Draw basic boxplots
  p <- ggplot2::ggplot(
    data, ggplot2::aes(x = .data[[x]], y = .data[[y]], fill = .data[[fill]])
  ) +
    ggplot2::geom_boxplot(
      width = box_width, linewidth = .4, 
      median.linewidth = .4, outlier.shape = NA
    )
  
  # 4. Add individual observations
  if (isTRUE(add_points)) {
    # x 和 fill 相同时直接抖动，否则按 fill 分组错开散点
    position <- if (identical(x, fill)) {
      ggplot2::position_jitter(width = point_width, height = 0)
    } else {
      ggplot2::position_jitterdodge(
        jitter.width = point_width, jitter.height = 0, dodge.width = .75
      )
    }
    
    point_args <- list(
      mapping = ggplot2::aes(group = .data[[fill]]),
      position = position, shape = 21, size = point_size,
      color = "black", stroke = .4
    )
    
    # point_fill = NULL 时继承全局分组颜色
    if (!is.null(point_fill)) {
      point_args$fill <- point_fill
    }
    
    p <- p + do.call(ggplot2::geom_point, point_args)
  }
  
  # 5. Add overall statistical comparison
  if (overall_method != "none") {
    method_label <- switch(
      overall_method, 
      anova = "ANOVA",
      kruskal.test = "Kruskal-Wallis test"
    )
    
    label_mapping <- ggplot2::aes(
      x = .data[[x]], y = .data[[y]],
      label = paste0(
        "'", !!method_label, ",'~italic(p)~'='~",
        ggplot2::after_stat(p.format)
      )
    )
    
    # 使用 overall_args 覆盖默认统计检验及标签参数
    args <- utils::modifyList(
      list(
        mapping = label_mapping, method = overall_method, 
        label.x.npc = "left", label.y.npc = "top",
        size = 3.2, inherit.aes = FALSE, parse = TRUE
      ),
      overall_args
    )
    
    p <- p + do.call(ggpubr::stat_compare_means, args)
  }
  
  # 6. Add pairwise statistical comparisons
  if (pairwise_method != "none") {
    # P < 0.001 使用科学计数法，其余保留三位小数
    p_formatter <- function(p) {
      p_lab <- ifelse(
        p < .001, scales::scientific(p, digits = 2),
        sprintf("%.3f", p)
      )
      sprintf("italic(p)~'='~'%s'", p_lab)
    }
    
    # 使用 pairwise_args 覆盖默认检验及显著性括号参数
    args <- utils::modifyList(
      list(
        mapping = ggplot2::aes(x = .data[[x]], y = .data[[y]]),
        comparisons = comparisons, test = pairwise_method,
        step_increase = .09, textsize = 3.2,
        tip_length = .02, vjust = .1, size = .4,
        parse = TRUE, map_signif_level = p_formatter,
        inherit.aes = FALSE
      ),
      pairwise_args
    )
    p <- p + do.call(ggsignif::geom_signif, args)
  }
  
  # 7. Set colors and publication-style theme
  if (!is.null(palette)) {
    p <- p + ggplot2::scale_fill_manual(values = palette)
  }
  
  p <- p +
    ggplot2::labs(title = title, x = xlab, y = ylab) +
    ggpubr::theme_pubr() +
    ggplot2::theme(
      axis.ticks.length = grid::unit(2, "mm"),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = .4),
      axis.line = ggplot2::element_line(color = "black", linewidth = .4),
      plot.title = ggplot2::element_text(face = "bold", hjust = .5)
    ) +
    ggplot2::theme(...)
  
  if (!isTRUE(show_legend)) {
    p <- p + ggplot2::guides(fill = "none")
  }
  
  # 8. Expand upper y-axis limits
  if (expand_y > 0) {
    # 获取包含统计检验标签及显著性括号的实际绘图范围
    pb <- ggplot2::ggplot_build(p)
    y_range <- pb$layout$panel_params[[1]]$y.range
    ylim <- c(y_range[1], y_range[2] + diff(y_range) * expand_y)
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  }
  
  return(p)
}
