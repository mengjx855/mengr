#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20250417, 20261129 ####

# 20250417: create plot_dim() for general ordination visualization.
# 20250617: support automatic coordinate column identification.
# 20260526: update ordination visualization functions.
# 20260916: standardize documentation and function style.
# 20260923: update Roxygen documentation.
# 20261129: simplify plotting layers, refine parameter names,
#           reuse internal utilities, and support theme customization.


#### plot_dim 20261129 ####

# 绘制二维降维分析结果
#
# data           : 包含 sample、坐标和 group 的数据框
# x_col          : x 轴坐标列，默认第 2 列
# y_col          : y 轴坐标列，默认第 3 列
# group_level    : 分组顺序，默认按照数据出现顺序
# group_color    : 分组颜色向量，默认自动生成
# display_type   : 展示方式，line 或 point
# region_type    : 分组区域类型，ellipse、encircle 或 none
# ellipse_level  : 统计椭圆的置信水平
# encircle_expand: encircle 边界扩展程度
# encircle_shape : encircle 边界平滑参数
# label_group    : 是否添加分组标签
# label_sample   : 是否添加样本标签
# label_size     : 标签大小
# point_size     : 散点大小
# line_width     : 连接线及分组边界线宽
# title          : 图标题
# subtitle       : 图副标题
# xlab           : x 轴标题
# ylab           : y 轴标题
# legend_title   : 图例标题
# show_legend    : 是否显示图例
# show_grid      : 是否显示网格线
# show_origin    : 是否显示 x = 0 和 y = 0 基准线
# theme          : 绘图主题，default 或 pubr
# ...            : 传递给 ggplot2::theme() 的额外参数
#
# display_type = "line" 时，将样本连接至对应分组的中心点。
# display_type = "point" 时，仅绘制样本散点。
# 支持统计椭圆、几何边界、分组标签及样本标签。
# 返回 ggplot 对象，并保留绘图数据和分组中心坐标。

#' @title Visualize Two-Dimensional Ordination Results
#' @description Draw grouped ordination plots with optional centroid
#'   connections, statistical ellipses, group enclosures, and labels.
#' @param data A data frame containing sample, group, and coordinate columns.
#' @param x_col X-coordinate column. NULL uses the second column.
#' @param y_col Y-coordinate column. NULL uses the third column.
#' @param group_level Optional order of group levels.
#' @param group_color Optional named or unnamed vector of group colors.
#' @param display_type Display mode: "line" or "point".
#' @param region_type Group region geometry: "ellipse", "encircle", or "none".
#' @param ellipse_level Confidence level of the statistical ellipse.
#' @param encircle_expand Expansion of the group enclosure.
#' @param encircle_shape Smoothness parameter of the group enclosure.
#' @param label_group Whether to label group centroids.
#' @param label_sample Whether to label individual samples.
#' @param label_size Size of sample and group labels.
#' @param point_size Size of sample points.
#' @param line_width Width of centroid connections and group boundaries.
#' @param title Plot title.
#' @param subtitle Plot subtitle.
#' @param xlab X-axis label.
#' @param ylab Y-axis label.
#' @param legend_title Legend title.
#' @param show_legend Whether to display the legend.
#' @param show_grid Whether to display panel grid lines.
#' @param show_origin Whether to display horizontal and vertical
#'   reference lines at zero.
#' @param theme Plot theme preset: "default" or "pubr".
#' @param ... Additional arguments passed to `ggplot2::theme()`,
#'   allowing customization of the default plot theme.
#' @return A ggplot object with plotting data and group centroids
#'   retained in the `plot_df` and `centroid_df` attributes.
#' @export

plot_dim <- function(
  data, x_col = NULL, y_col = NULL, 
  group_level = NULL, group_color = NULL,
  display_type = c("line", "point"),
  region_type = c("ellipse", "encircle", "none"),
  ellipse_level = .75, encircle_expand = 0, encircle_shape = 1,
  label_group = FALSE, label_sample = FALSE,
  label_size = 2, point_size = 1.5, line_width = .5,
  title = NULL, subtitle = NULL,
  xlab = "PC1", ylab = "PC2", legend_title = NULL,
  show_legend = TRUE, show_grid = FALSE, show_origin = TRUE,
  theme = c("default", "pubr"), ...
) {
  # 1. Prepare plotting data
  display_type <- match.arg(display_type)
  region_type <- match.arg(region_type)
  theme <- match.arg(theme)
  
  data <- data.frame(data, check.names = FALSE)
  .check_columns(data, c("sample", "group"), object = "data")

  # 默认使用第 2、3 列作为二维坐标
  if (is.null(x_col)) x_col <- colnames(data)[2]
  if (is.null(y_col)) y_col <- colnames(data)[3]
  
  .check_columns(data, c(x_col, y_col), object = "data")
  
  data <- data |>
    dplyr::rename(
      X1 = dplyr::all_of(x_col),
      X2 = dplyr::all_of(y_col)
    )

  # 2. Prepare group levels and colors
  if (is.null(group_level)) {
    group_level <- unique(as.character(data$group))
  }
  
  group_level <- group_level[!is.na(group_level)]
  group_color <- .resolve_group_colors(group_level, group_color)
  
  data <- data |>
    dplyr::mutate(group = factor(group, levels = group_level))
  
  # 3. Calculate group centroids
  centroid_df <- data |>
    dplyr::group_by(group) |>
    dplyr::summarise(
      X1mean = mean(X1, na.rm = TRUE),
      X2mean = mean(X2, na.rm = TRUE),
      .groups = "drop"
    )
  
  # line 模式需要将样本坐标与分组中心坐标匹配
  plot_df <- if (display_type == "line") {
    dplyr::left_join(data, centroid_df, by = "group")
  } else {
    data
  }
  
  # 4. Initialize ordination plot
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(x = X1, y = X2, color = group)
  )
  
  # 添加经过原点的水平及垂直基准线
  if (isTRUE(show_origin)) {
    p <- p +
      ggplot2::geom_vline(
        xintercept = 0, linetype = "longdash", linewidth = .4, color = "grey50"
      ) +
      ggplot2::geom_hline(
        yintercept = 0, linetype = "longdash", linewidth = .4, color = "grey50"
      )
  }
  
  # 5. Connect samples to group centroids
  if (display_type == "line") {
    p <- p +
      ggplot2::geom_segment(
        ggplot2::aes(xend = X1mean, yend = X2mean),
        linewidth = line_width, show.legend = FALSE
      )
  }

  # 6. Draw group regions
  if (region_type == "ellipse") {
    p <- p +
      ggplot2::stat_ellipse(
        ggplot2::aes(fill = group, color = group), geom = "polygon", 
        alpha = .05, level = ellipse_level, linetype = 2,
        linewidth = line_width, show.legend = FALSE
      )
  }
  
  if (region_type == "encircle") {
    p <- p +
      ggalt::geom_encircle(
        ggplot2::aes(fill = group), 
        alpha = .05, expand = encircle_expand,
        s_shape = encircle_shape, show.legend = FALSE
      ) +
      ggalt::geom_encircle(
        ggplot2::aes(color = group),
        expand = encircle_expand, s_shape = encircle_shape,
        lty = 2, size = line_width, show.legend = FALSE
      )
  }
  
  # 7. Draw sample points and group centroids
  p <- p +
    ggplot2::geom_point(
      size = point_size, show.legend = display_type == "point"
    )
  
  if (display_type == "line") {
    p <- p +
      ggplot2::geom_point(
        data = centroid_df,
        ggplot2::aes(x = X1mean, y = X2mean, color = group),
        size = 2 * point_size, inherit.aes = FALSE
      )
  }
  
  # 8. Add group and sample labels
  if (isTRUE(label_group)) {
    p <- p +
      ggrepel::geom_label_repel(
        data = centroid_df,
        ggplot2::aes(x = X1mean, y = X2mean, label = group, fill = group),
        color = "black", size = label_size,
        show.legend = FALSE, min.segment.length = 10,
        inherit.aes = FALSE
      )
    
    show_legend <- FALSE
  }
  
  if (isTRUE(label_sample)) {
    p <- p +
      ggrepel::geom_text_repel(
        data = data, ggplot2::aes(x = X1, y = X2, label = sample),
        color = "black", size = label_size,
        show.legend = FALSE, inherit.aes = FALSE
      )
  }
  
  # 9. Set colors and plot labels
  p <- p +
    ggplot2::scale_color_manual(values = group_color, drop = FALSE) +
    ggplot2::scale_fill_manual(values = group_color, drop = FALSE) +
    ggplot2::labs(
      title = title, subtitle = subtitle, x = xlab, y = ylab,
      color = legend_title, fill = legend_title
    )
  
  # 10. Set plot theme
  if (theme == "pubr") {
    p <- p +
      ggpubr::theme_pubr() +
      ggplot2::theme(
        plot.margin = grid::unit(c(2, 2, 2, 2), "mm"),
        plot.title = ggplot2::element_text(hjust = .5, size = 12, face = "bold"),
        legend.position = "right"
      )
  } else {
    p <- p +
      ggplot2::theme_bw() +
      ggplot2::theme(
        axis.ticks = ggplot2::element_line(linewidth = .5, color = "black"),
        axis.ticks.length = grid::unit(2, "mm"),
        axis.title = ggplot2::element_text(size = 12, color = "black"),
        axis.text = ggplot2::element_text(size = 12, color = "black"),
        axis.line = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(hjust = .5, size = 12, face = "bold"),
        plot.subtitle = ggplot2::element_text(hjust = .5, size = 12, color = "black"),
        plot.margin = grid::unit(c(2, 2, 2, 2), "mm"),
        panel.border = ggplot2::element_rect(linewidth = .5, color = "black", fill = NA),
        panel.background = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        legend.background = ggplot2::element_blank(),
        legend.text = ggplot2::element_text(size = 10, color = "black"),
        legend.title = ggplot2::element_text(size = 10, color = "black")
      )
  }
  
  # 设置图例
  if (isFALSE(show_legend)) {
    p <- p + ggplot2::guides(color = "none", fill = "none")
  }
  
  # 设置网格线
  if (isTRUE(show_grid)) {
    p <- p +
      ggplot2::theme(
        panel.grid.major = ggplot2::element_line(linewidth = .5, color = "grey90"),
        panel.grid.minor = ggplot2::element_blank()
      )
  } else {
    p <- p +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank()
      )
  }
  
  # 用户自定义主题，允许覆盖默认设置
  p <- p + ggplot2::theme(...)
  
  # 11. Attach plotting data
  attr(p, "plot_df") <- data
  attr(p, "centroid_df") <- centroid_df
  
  return(p)
}
