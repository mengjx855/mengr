#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20231113, 20261202 ####

# 20260916: standardize script metadata, function sections,
#           documentation, and naming style.
# 20260923: remove Chinese text from Roxygen documentation.
# 20260925: add plot_circlepack(), document it, and rename
#           this composition-plot file.
# 20261202: unify composition data preparation, refine category
#           ordering and color assignment, and support theme customization.

#### .check_composition 20261202 ####

# 整理类别组成数据及颜色
#
# data      : 包含类别名称及数值的数据框
# name_col  : 类别名称列名
# value_col : 数值列名
# name_level: 类别顺序，优先于 decreasing
# decreasing: 是否按照数值降序排列
# top_n     : 最大展示类别数量，包含 Other
# other_name: 合并后的剩余类别名称
# other_last: 是否强制将 Other 放在最后
# fill      : 类别填充颜色
#
# 返回整理后的 plot_df 及对应的 fill_color。


.check_composition <- function(
  data, name_col, value_col, name_level = NULL,
  decreasing = TRUE, top_n = NULL, other_name = "Other",
  other_last = TRUE, fill = "auto"
) {
  # 1. Prepare composition data
  data <- data.frame(data, check.names = FALSE)
  .check_columns(data, c(name_col, value_col), object = "data")
  
  plot_df <- data.frame(
    name = as.character(data[[name_col]]),
    value = as.numeric(as.character(data[[value_col]])),
    check.names = FALSE
  ) |>
    dplyr::filter(!is.na(name), name != "", is.finite(value), value > 0) |>
    dplyr::group_by(name) |>
    dplyr::summarise(value = sum(value), .groups = "drop")
  
  if (nrow(plot_df) == 0L) {
    stop("No valid rows remained after filtering.")
  }
  
  # 2. Arrange categories
  if (!is.null(name_level)) {
    plot_df <- dplyr::arrange(plot_df, match(name, name_level))
  } else if (isTRUE(decreasing)) {
    plot_df <- dplyr::arrange(plot_df, dplyr::desc(value))
  } else {
    plot_df <- dplyr::arrange(plot_df, value)
  }
  
  # 3. Collapse remaining categories into Other
  if (!is.null(top_n) && nrow(plot_df) > top_n) {
    keep_name <- utils::head(plot_df$name, top_n - 1L)
    plot_df$name <- ifelse(
      plot_df$name %in% keep_name,
      plot_df$name, other_name
    )
    
    plot_df <- plot_df |>
      dplyr::group_by(name) |>
      dplyr::summarise(value = sum(value), .groups = "drop")
    
    # 根据合并后的类别及数值重新排序
    if (!is.null(name_level)) {
      plot_df <- dplyr::arrange(plot_df, match(name, name_level))
    } else if (isTRUE(decreasing)) {
      plot_df <- dplyr::arrange(plot_df, dplyr::desc(value))
    } else {
      plot_df <- dplyr::arrange(plot_df, value)
    }
  }
  
  # 将 Other 强制放在最后
  if (isTRUE(other_last)) {
    plot_df <- dplyr::arrange(plot_df, name == other_name)
  }
  
  # 4. Calculate proportions
  plot_df <- plot_df |>
    dplyr::mutate(percent = value / sum(value))
  
  # 5. Resolve category colors
  if (identical(fill, "auto")) {
    fill <- c(
      "#fed439", "#709ae1", "#8a9197", "#d2af81",
      "#fd7446", "#d5e4a2", "#197ec0", "#f05c3b",
      "#46732e", "#71d0f5", "#370335", "#075149",
      "#c80813", "#91331f", "#1a9993", "#fd8cc1"
    )
    
    # fill <- c(
    #   "#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3",
    #   "#a6d854", "#ffd92f", "#8dd3c7", "#fdb462",
    #   "#80b1d3", "#fccde5", "#d9ef8b", "#fee391"
    # )
  } else if (identical(fill, "hue")) {
    fill <- NULL
  }
  
  fill_color <- .resolve_group_colors(plot_df$name, fill)
  
  # 6. Format output
  result <- list(
    plot_df = plot_df,
    fill_color = fill_color
  )
  
  return(result)
}


#### plot_pie 20261201 ####

# 绘制类别组成饼图
#
# data          : 包含类别名称及数值的数据框
# name_col      : 类别名称列名
# value_col     : 数值列名
# name_level    : 类别顺序
# decreasing    : 是否按照数值降序排列
# top_n         : 最大展示类别数量，包含 Other
# other_name    : 合并后的剩余类别名称
# other_last    : 是否将 Other 放在最后
# add_count     : 是否在标签中显示数值
# add_percent   : 是否在标签中显示百分比
# label_circular: 是否旋转标签
# label_flip    : 是否使用另一种圆形标签方向
# title         : 图标题
# border_color  : 扇区边框颜色
# border_width  : 扇区边框粗细
# fill          : 扇区填充颜色
# label_size    : 标签文字大小
# hemisphere    : 是否扩展径向范围以产生环形效果
# start         : 起始角度，单位为 degree
# percent_digits: 百分比标签的小数位数
# ...           : 传递给 ggplot2::theme() 的额外参数

#' @title Draw Composition Pie Charts
#' @description Visualize categorical composition as a pie chart,
#'   with optional category aggregation and percentage labels.
#' @param data A data frame containing category names and values.
#' @param name_col Column containing category names.
#' @param value_col Column containing numeric values.
#' @param name_level Optional category order, taking precedence
#'   over decreasing.
#' @param decreasing Whether to sort categories by decreasing value.
#' @param top_n Maximum number of displayed categories, including Other.
#' @param other_name Name of the residual category.
#' @param other_last Whether to place the residual category last.
#' @param add_count Whether to include category values in labels.
#' @param add_percent Whether to include percentages in labels.
#' @param label_circular Whether to rotate labels around the circle.
#' @param label_flip Whether to use radial rather than tangential
#'   label orientation when label_circular is TRUE.
#' @param title Plot title.
#' @param border_color Slice border color.
#' @param border_width Slice border width.
#' @param fill Fill colors: "auto", "hue", or a named or unnamed
#'   color vector.
#' @param label_size Label text size.
#' @param hemisphere Whether to extend the radial range to produce
#'   a ring-shaped layout.
#' @param start Starting angle in degrees.
#' @param percent_digits Number of decimal places in percentage labels.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object with processed composition data
#'   retained in the plot_df attribute.
#' @export

plot_pie <- function(
  data, name_col = "name", value_col = "n", name_level = NULL,
  decreasing = TRUE, top_n = NULL, other_name = "Other",
  other_last = TRUE, add_count = FALSE, add_percent = TRUE,
  label_circular = FALSE, label_flip = FALSE, title = NULL, 
  border_color = "white", border_width = .6, fill = "auto",
  label_size = 3, hemisphere = FALSE, start = 0,
  percent_digits = 1, ...
) {
  # 1. Prepare composition data
  prepared <- .check_composition(
    data = data, name_col = name_col, value_col = value_col,
    name_level = name_level, decreasing = decreasing,
    top_n = top_n, other_name = other_name,
    other_last = other_last, fill = fill
  )
  plot_df <- prepared$plot_df
  fill_color <- prepared$fill_color
  
  # 2. Calculate label positions and angles
  plot_df <- plot_df |>
    dplyr::mutate(
      y_position = cumsum(percent) - 0.5 * percent,
      angle_position = (y_position + start / 360) %% 1,
      angle = ifelse(
        angle_position < 0.5,
        360 * angle_position + 180,
        360 * angle_position
      )
    )
  
  # 3. Prepare category labels
  plot_df$label <- plot_df$name
  
  if (isTRUE(add_count)) {
    plot_df$label <- paste0(
      plot_df$label, ", ",
      prettyNum(plot_df$value, big.mark = ",")
    )
  }
  
  if (isTRUE(add_percent)) {
    plot_df$label <- paste0(
      plot_df$label, ", ",
      round(plot_df$percent * 100, percent_digits), "%"
    )
  }
  
  # 4. Draw pie chart
  # 使用明确的扇区起止位置，确保扇区与标签顺序一致
  p <- ggplot2::ggplot(plot_df) +
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = 2.5, xmax = 3.5,
        ymin = y_position - 0.5 * percent,
        ymax = y_position + 0.5 * percent,
        fill = name
      ),
      color = border_color, linewidth = border_width,
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = fill_color) +
    ggplot2::coord_polar("y", start = start * pi / 180) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void() +
    ggplot2::theme(
      aspect.ratio = 1,
      plot.title = ggplot2::element_text(
        color = "black", face = "bold",
        size = 8 + label_size, hjust = .5
      )
    )
  
  # 5. Draw category labels
  if (isTRUE(label_circular)) {
    plot_df$label_angle <- if (isTRUE(label_flip)) {
      270 - plot_df$angle
    } else {
      -plot_df$angle
    }
    
    p <- p +
      ggplot2::geom_text(
        data = plot_df,
        ggplot2::aes(
          x = 3.5, y = y_position,
          label = label, angle = label_angle
        ),
        size = label_size, hjust = .5
      )
    
  } else {
    p <- p +
      ggplot2::geom_text(
        data = plot_df,
        ggplot2::aes(x = 3.5, y = y_position, label = label),
        size = label_size, hjust = .5
      )
  }
  
  if (isTRUE(hemisphere)) {
    p <- p + ggplot2::lims(x = c(0, 3.5))
  }
  
  p <- p + ggplot2::theme(...)
  
  # 6. Attach plotting data
  attr(p, "plot_df") <- plot_df
  
  return(p)
}


#### plot_circlepack 20261201 ####

# 绘制类别组成圆形堆积图
#
# data           : 包含类别名称及数值的数据框
# name_col       : 类别名称列名
# value_col      : 数值列名
# name_level     : 类别顺序
# decreasing     : 是否按照数值降序排列
# top_n          : 最大展示类别数量，包含 Other
# other_name     : 合并后的剩余类别名称
# other_last     : 是否将 Other 放在最后
# add_count      : 是否在标签中显示数值
# add_percent    : 是否在标签中显示百分比
# title          : 图标题
# fill           : 圆形填充颜色
# border_color   : 圆形边框颜色
# border_size    : 圆形边框线宽
# fill_alpha     : 填充透明度
# label_size     : 标签文字大小
# label_color    : 标签文字颜色
# label_face     : 标签字体样式
# min_label_value: 显示标签所需的最小数值
# show_legend    : 是否显示图例
# root_name      : 内部根节点名称
# percent_digits : 百分比标签的小数位数
# seed           : 布局计算的随机种子
# ...            : 传递给 ggplot2::theme() 的额外参数
#
# 圆的面积与类别数值成比例。
# 圆的位置仅由布局算法决定，不代表类别之间的生物学关系。

#' @title Draw Circle-Packing Composition Plots
#' @description Visualize categorical composition using packed
#'   circles with areas proportional to category values.
#' @inheritParams plot_pie
#' @param border_size Circle border line width.
#' @param fill_alpha Circle fill opacity.
#' @param label_color Label text color.
#' @param label_face Label font face.
#' @param min_label_value Minimum category value required
#'   to display a label.
#' @param show_legend Whether to display the category legend.
#' @param root_name Name of the internal root node.
#'   Must not match any displayed category.
#' @param seed Random seed used for circle-packing layout.
#'   The caller's random-number state is restored after calculation.
#' @details Duplicate categories are combined by summing their values.
#'   Missing or empty names and non-positive or non-finite values
#'   are excluded. Circle areas represent category values, whereas
#'   circle positions do not represent statistical or biological
#'   relationships.
#' @return A ggraph and ggplot object with processed composition
#'   data retained in the plot_df attribute.
#' @seealso [ggraph::ggraph()] and [ggraph::create_layout()]
#' @export

plot_circlepack <- function(
  data, name_col = "name", value_col = "n", name_level = NULL,
  decreasing = TRUE, top_n = NULL, other_name = "Other",
  other_last = TRUE, add_count = TRUE, add_percent = FALSE,
  title = NULL, fill = "auto", border_color = "white",
  border_size = .5, fill_alpha = .9, label_size = 3,
  label_color = "black", label_face = "plain", min_label_value = 1,
  show_legend = FALSE, root_name = "Total", percent_digits = 1,
  seed = 2026, ...
) {
  # 1. Prepare composition data
  prepared <- .check_composition(
    data = data, name_col = name_col, value_col = value_col,
    name_level = name_level, decreasing = decreasing,
    top_n = top_n, other_name = other_name,
    other_last = other_last, fill = fill
  )
  
  plot_df <- prepared$plot_df
  fill_color <- prepared$fill_color

  # 2. Prepare category labels
  plot_df$label <- plot_df$name
  
  if (isTRUE(add_count)) {
    plot_df$label <- paste0(
      plot_df$label, "\n(n=",
      prettyNum(plot_df$value, big.mark = ","), ")"
    )
  }
  
  if (isTRUE(add_percent)) {
    plot_df$label <- paste0(
      plot_df$label, "\n",
      round(plot_df$percent * 100, percent_digits), "%"
    )
  }
  
  # 3. Construct hierarchical graph
  if (root_name %in% plot_df$name) {
    stop("root_name must not match a category name.")
  }
  
  # 构建根节点及类别叶节点
  nodes <- dplyr::bind_rows(
    tibble::tibble(
      name = root_name, 
      value = 0,
      category = NA_character_,
      label = NA_character_
    ),
    plot_df |>
      dplyr::transmute(
        name = name,
        value = value,
        category = name,
        label = label
      )
  )
  
  edges <- tibble::tibble(
    from = rep(1L, nrow(plot_df)),
    to = seq.int(2L, nrow(nodes))
  )
  
  graph <- tidygraph::tbl_graph(
    nodes = nodes, edges = edges, directed = TRUE
  )
  
  # 4. Calculate circle-packing layout
  # 使用局部随机种子，不改变外部随机数状态
  layout <- withr::with_seed(
    seed,
    ggraph::create_layout(
      graph, layout = "circlepack", weight = value
    )
  )
  
  # 5. Calculate plotting limits
  # 根据叶节点圆形边界计算正方形展示范围
  leaf_df <- layout[layout$leaf, , drop = FALSE]
  
  xlim <- range(c(
    leaf_df$x - leaf_df$r,
    leaf_df$x + leaf_df$r
  ))
  
  ylim <- range(c(
    leaf_df$y - leaf_df$r,
    leaf_df$y + leaf_df$r
  ))
  
  center_x <- mean(xlim)
  center_y <- mean(ylim)
  
  radius <- max(diff(xlim), diff(ylim)) / 2 * 1.05
  
  # 6. Draw circle-packing plot
  p <- ggraph::ggraph(layout) +
    ggraph::geom_node_circle(
      ggplot2::aes(filter = leaf, fill = category),
      color = border_color, linewidth = border_size,
      alpha = fill_alpha, show.legend = show_legend
    ) +
    ggraph::geom_node_text(
      ggplot2::aes(filter = leaf & value >= min_label_value, label = label),
      size = label_size, color = label_color, fontface = label_face, 
      lineheight = .9, show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = fill_color, breaks = plot_df$name, drop = FALSE
    ) +
    ggplot2::coord_fixed(
      ratio = 1, expand = FALSE, clip = "on", 
      xlim = center_x + c(-radius, radius),
      ylim = center_y + c(-radius, radius)
    ) +
    ggplot2::labs(title = title, fill = NULL) +
    ggplot2::theme_void() +
    ggplot2::theme(
      aspect.ratio = 1,
      legend.position = if (show_legend) "right" else "none",
      plot.title = ggplot2::element_text(
        color = "black", face = "bold",
        size = 8 + label_size, hjust = .5
      ),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    ) +
    ggplot2::theme(...)
  
  # 7. Attach plotting data
  attr(p, "plot_df") <- plot_df
  
  return(p)
}

#### plot_sankey 20261221 ####

# 绘制桑基图，展示不同分类变量之间的组成及对应关系
# 支持原始数据和已经汇总的频数或丰度数据
#
# data       : 输入数据框
# vars       : 分类变量名称，按照展示顺序排列
# value      : 数值列名称，NULL 时按照记录数统计
# top_n      : 各变量保留的类别数量，支持单个数值或命名向量
# label      : 节点标签，支持 name、count、percent
# na_label   : 缺失值标签，不参与低频类别合并
# other      : 低频类别合并后的标签
# colors     : 自定义颜色，命名颜色向量
# space      : 节点之间的间隔
# width      : 节点宽度
# text_size  : 标签字体大小
# flow_fill  : 流带颜色
# flow_alpha : 流带透明度
# smooth     : 流带平滑程度

#' @title Plot a Sankey Diagram
#' @description Visualize the composition and relationships among
#'   multiple categorical variables using a Sankey diagram.
#'   Both individual observations and summarized data are supported.
#' @param data A data frame.
#' @param vars Character vector of categorical variables in display order.
#' @param value Optional column name containing numeric weights.
#'   If NULL, each observation is assigned a weight of 1.
#' @param top_n Number of major categories retained for each variable.
#'   A single number or a named numeric vector.
#' @param label Node labels: "name", "count", or "percent".
#' @param na_label Label for missing values.
#' @param other Label for low-frequency categories.
#' @param colors Named vector of node colors.
#' @param space Spacing between nodes.
#' @param width Node width.
#' @param text_size Node label size.
#' @param flow_fill Flow color.
#' @param flow_alpha Flow transparency.
#' @param smooth Flow smoothness.
#' @return A ggplot object.
#' @export

plot_sankey <- function(
  data, vars, value = NULL, top_n = NULL, label = "name",
  na_label = "Unknown", other = "Other", colors = NULL,
  space = NULL, width = 0.08, text_size = 2.5,
  flow_fill = "grey75", flow_alpha = 0.5, smooth = 8
) {
  label <- match.arg(label, c("name", "count", "percent"))
  
  # 1. Prepare data
  df <- data |>
    dplyr::ungroup() |>
    dplyr::select(dplyr::all_of(vars)) |>
    dplyr::mutate(
      dplyr::across(
        dplyr::everything(),
        \(x) tidyr::replace_na(
          dplyr::na_if(trimws(as.character(x)), ""), na_label
        )
      )
    )
  
  df$.weight <- if (is.null(value)) {
    rep(1, nrow(df))
  } else {
    data[[value]]
  }
  
  df <- df |>
    dplyr::filter(is.finite(.weight), .weight > 0)
  
  if (nrow(df) == 0L) {
    stop("No valid observations for plotting.")
  }
  
  # 2. Collapse low-frequency categories
  if (!is.null(top_n)) {
    if (is.null(names(top_n))) {
      stopifnot(length(top_n) == 1L)
      top_n <- setNames(rep(top_n, length(vars)), vars)
    }
    
    for (i in names(top_n)) {
      freq <- tapply(df$.weight, df[[i]], sum)
      
      keep <- freq |>
        sort(decreasing = TRUE) |>
        names() |>
        setdiff(c(na_label, other)) |>
        head(top_n[[i]])
      
      df[[i]] <- ifelse(
        df[[i]] %in% c(keep, na_label),
        df[[i]], other
      )
    }
  }
  
  # 3. Summarize data
  df <- df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(vars))) |>
    dplyr::summarise(
      .weight = sum(.weight),
      .groups = "drop"
    )
  
  total <- sum(df$.weight)
  
  # 4. Prepare Sankey data
  # 添加变量名称前缀，区分不同层级中的同名节点
  plot_df <- df |>
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(vars),
        \(x) paste0(dplyr::cur_column(), "__", x)
      )
    ) |>
    ggsankey::make_long(dplyr::all_of(vars), value = .weight) |>
    dplyr::group_by(x, node) |>
    dplyr::mutate(
      n = sum(.data$value),
      proportion = n / total,
      category = substring(node, nchar(as.character(x)) + 3L)
    ) |>
    dplyr::ungroup()
  
  # 5. Order nodes by frequency
  # 各层级按照频数降序排列，Other 和 Unknown 置于末尾
  node_order <- plot_df |>
    dplyr::distinct(x, node, category, n) |>
    dplyr::mutate(
      type = dplyr::case_when(
        category == na_label ~ 3,
        category == other ~ 2,
        TRUE ~ 1
      )
    ) |>
    dplyr::arrange(x, type, dplyr::desc(n)) |>
    dplyr::pull(node)
  
  # 6. Prepare node labels
  plot_df <- plot_df |>
    dplyr::mutate(
      node = factor(node, levels = rev(node_order)),
      next_node = factor(next_node, levels = rev(node_order)),
      label_text = switch(
        label,
        name = category,
        count = paste0(
          category, " (", scales::comma(n), ")"
        ),
        percent = paste0(
          category, " (",
          scales::percent(proportion, accuracy = 0.1), ")"
        )
      )
    )
  
  # 7. Prepare colors
  categories <- unique(plot_df$category)
  
  node_colors <- setNames(
    grDevices::hcl.colors(length(categories), "Dynamic"),
    categories
  )
  
  node_colors[na_label] <- "#D9D9D9"
  node_colors[other] <- "#969696"
  
  if (!is.null(colors)) {
    node_colors[names(colors)] <- colors
  }
  
  # 8. Plot Sankey diagram
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = x, next_x = next_x,
      node = node, next_node = next_node,
      value = .data$value,
      fill = category, label = label_text
    )
  ) +
    ggsankey::geom_sankey(
      node.color = "black", width = width,
      flow.fill = flow_fill, flow.alpha = flow_alpha,
      lwd = 0.2, space = space, smooth = smooth,
      show.legend = FALSE
    ) +
    ggsankey::geom_sankey_text(
      size = text_size, color = "black",
      width = width, space = space, hjust = -0.08
    ) +
    ggplot2::scale_fill_manual(values = node_colors) +
    ggplot2::scale_x_discrete(
      labels = stringr::str_to_sentence(
        stringr::str_replace_all(vars, "_", " ")
      ),
      expand = ggplot2::expansion(add = c(0.1, 1))
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggsankey::theme_sankey(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        color = "black", size = 10, face = "bold"
      ),
      legend.position = "none",
      plot.margin = ggplot2::margin(5, 10, 5, 5)
    )
  
  return(p)
}


#### plot_treemap()	层级矩形树图 ####


#### plot_sunburst()	多层旭日图 ####


#### plot_stacked_bar()	堆积柱状图 ####