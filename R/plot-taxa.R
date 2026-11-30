#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20220918, 20261129 ####

# 20260828: move plot-related functions to profile-taxa.R.
# 20260916: standardize documentation and safely forward `...`
#           in plot_compos_multiple().
# 20260923: clarify metadata argument names and remove Chinese
#           text from Roxygen documentation.
# 20261129: standardize function arguments, reuse profile and taxonomy
#           utilities, simplify composition plots, and fix statistical
#           annotations in plot_taxa_boxplot().


#### plot_compos 20261129 ####

# 根据 feature 丰度表和 taxonomy 绘制分类组成图
#
# profile       : 行为 feature、列为 sample 的丰度表
# taxonomy      : feature 分类注释表
# sample_meta   : 样本分组信息表
# display       : 按 group 或 sample 绘制组成图
# feature_col   : taxonomy 中 feature ID 所在列
# sample_col    : 样本 ID 列名
# group_col     : 样本分组列名
# taxa_col      : 用于汇总的分类层级列
# top_n         : 保留的分类数量，包含 Other
# top_list      : 指定保留的分类
# group_level   : 分组展示顺序
# sample_level  : 样本展示顺序
# taxa_level    : 分类展示顺序
# taxa_color    : 分类颜色向量
# bar_width     : 柱状图宽度
# title         : 图标题
# legend_title  : 图例标题
# remove_unknown: 是否删除未明确注释的分类
# ...           : 传递给 ggplot2::theme() 的额外参数
#
# 使用 taxa_trans() 完成分类汇总、相对丰度转换及 top taxa 筛选。
# 使用 .profile_long() 将丰度矩阵转换为长格式。

#' @title Plot Taxonomic Composition
#' @description Visualize taxonomic composition across individual
#'   samples or sample groups using stacked relative-abundance bars.
#' @inheritParams taxa_trans
#' @param display Whether to display composition by group or sample.
#' @param sample_level Optional order of samples.
#' @param taxa_level Optional order of taxonomic categories.
#' @param taxa_color Optional named or unnamed vector of taxon colors.
#' @param bar_width Width of stacked bars.
#' @param title Plot title.
#' @param legend_title Legend title.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

plot_compos <- function(
    profile, taxonomy, sample_meta = NULL, display = c("group", "sample"),
    feature_col = "name", sample_col = "sample", group_col = "group",
    taxa_col = "family", top_n = 12, top_list = NULL,
    group_level = NULL, sample_level = NULL, taxa_level = NULL, 
    taxa_color = NULL, bar_width = .75, title = NULL, legend_title = NULL,
    remove_unknown = FALSE, ...
) {
  # 1. Prepare taxonomic composition
  display <- match.arg(display)
  
  if (display == "group" && is.null(sample_meta)) {
    stop("sample_meta is required when display = 'group'.")
  }
  
  other_name <- paste0(tolower(substr(taxa_col, 1, 1)), "__Other")
  
  data <- taxa_trans(
    profile = profile, taxonomy = taxonomy, sample_meta = sample_meta,
    feature_col = feature_col, taxa_col = taxa_col,
    sample_col = sample_col, group_col = group_col,
    top_n = top_n, top_list = top_list, other_name = other_name,
    collapse_group = display == "group",
    trans_ra = TRUE, remove_unknown = remove_unknown
  )
  
  if (nrow(data) == 0L) {
    stop("No taxa remained for plotting.")
  }
  
  # 2. Set taxon levels and colors
  if (is.null(taxa_level)) {
    taxa_level <- names(sort(rowSums(data, na.rm = TRUE)))
  }
  
  if (is.null(taxa_color)) {
    taxa_color <- c(
      "#4E79A7", "#A0CBE8", "#F28E2B", "#FFBE7D", "#59A14F",
      "#8CD17D", "#B6992D", "#F1CE63", "#499894", "#86BCB6",
      "#E15759", "#FF9D9A", "#79706E", "#BAB0AC", "#D37295",
      "#FABFD2", "#B07AA1", "#D4A6C8", "#9D7660", "#D7B5A6"
    )
  }
  
  if (is.null(names(taxa_color))) {
    taxa_color <- rev(rep(taxa_color, length.out = length(taxa_level)))
  }
  taxa_color <- .resolve_group_colors(taxa_level, taxa_color)
  
  # 3. Prepare plotting data
  plot_df <- .profile_long(data)
  
  if (display == "group") {
    if (is.null(group_level)) group_level <- colnames(data)
    
    plot_df <- plot_df |>
      dplyr::rename(group = sample) |>
      dplyr::mutate(group = factor(group, levels = group_level))
    
    x_col <- "group"
    
  } else {
    if (is.null(sample_level)) sample_level <- colnames(data)
    
    plot_df <- plot_df |>
      dplyr::mutate(sample = factor(sample, levels = sample_level))
    
    x_col <- "sample"
  }
  
  plot_df$name <- factor(plot_df$name, levels = taxa_level)
  
  # 4. Prepare plot labels
  if (is.null(title)) {
    title <- paste0(stringr::str_to_sentence(taxa_col), " level composition")
  }
  
  if (is.null(legend_title)) {
    legend_title <- paste0(stringr::str_to_sentence(taxa_col), " taxa")
  }
  
  # 5. Draw composition plot
  p <- ggpubr::ggbarplot(
    plot_df, x = x_col, y = "value", fill = "name", color = "#000000",
    position = ggplot2::position_stack(), linewidth = .4, width = bar_width,
    palette = taxa_color, legend = "right", x.text.angle = 90
  ) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(
      x = "", y = "Relative Abundance (%)",
      title = title, fill = legend_title
    ) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(linewidth = .4, color = "#000000"),
      axis.ticks = ggplot2::element_line(linewidth = .4, color = "#000000"),
      axis.text = ggplot2::element_text(size = 10, color = "#000000"),
      axis.title = ggplot2::element_text(size = 10, color = "#000000"),
      plot.title = ggplot2::element_text(
        size = 10, color = "#000000", face = "bold", hjust = .5
      ),
      legend.text = ggplot2::element_text(
        size = 10, color = "#000000", face = "italic"
      ),
      legend.title = ggplot2::element_text(size = 10, color = "#000000"),
      legend.key.spacing.y = grid::unit(1, "mm"),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::theme(...)
  
  return(p)
}


#### plot_compos_multiple 20261129 ####

# 一次绘制多个分类层级的组成图
#
# profile    : 行为 feature、列为 sample 的丰度表
# taxonomy   : feature 分类注释表
# sample_meta: 样本分组信息表
# display    : 按 group 或 sample 绘制组成图
# feature_col: taxonomy 中 feature ID 所在列
# sample_col : 样本 ID 列名
# group_col  : 样本分组列名
# taxa_cols  : 需要绘制的分类层级列，NULL 时自动识别
# nrow       : 组合图的行数
# ...        : 传递给 plot_compos() 的额外参数
#
# 默认自动识别 phylum、class、order、family、genus 和 species。
# 支持完整分类层级名称及 p、c、o、f、g、s 等简写形式

#' @title Plot Multiple Taxonomic Compositions
#' @description Generate taxonomic composition plots at multiple
#'   taxonomic ranks and combine them into a single figure.
#' @inheritParams plot_compos
#' @param taxa_cols Taxonomic rank columns to plot.
#'   NULL automatically detects standard taxonomic ranks.
#' @param nrow Number of rows in the combined figure.
#' @param ... Additional arguments passed to `plot_compos()`.
#' @return A combined ggplot object.
#' @export

plot_compos_multiple <- function(
    profile, taxonomy, sample_meta = NULL, display = "group",
    feature_col = "name", sample_col = "sample", group_col = "group",
    taxa_cols = NULL, nrow = 2, ...
) {
  # 1. Detect taxonomic rank columns
  if (is.null(taxa_cols)) {
    rank_patterns <- c(
      phylum  = "^(phylum|p)$",
      class   = "^(class|c)$",
      order   = "^(order|o)$",
      family  = "^(family|f)$",
      genus   = "^(genus|g)$",
      species = "^(species|s)$"
    )
    
    col_raw <- setdiff(colnames(taxonomy), feature_col)
    col_std <- tolower(col_raw)
    col_std <- gsub("_+$", "", col_std)
    
    taxa_cols <- purrr::map_chr(rank_patterns, \(x) {
      hit <- which(grepl(x, col_std))
      if (length(hit)) col_raw[hit[1]] else NA_character_
    })
    
    taxa_cols <- unname(taxa_cols[!is.na(taxa_cols)])
  }
  
  if (!length(taxa_cols)) {
    stop("No taxonomy rank columns were detected.")
  }
  
  .check_columns(taxonomy, taxa_cols, object = "taxonomy")
  
  # 2. Draw composition plots
  p_list <- purrr::map(taxa_cols, \(x) {
    plot_compos(
      profile = profile, taxonomy = taxonomy,
      sample_meta = sample_meta, display = display,
      feature_col = feature_col,
      sample_col = sample_col, group_col = group_col,
      taxa_col = x, ...
    )
  })
  
  # 3. Combine plots
  p <- patchwork::wrap_plots(p_list, nrow = nrow)
  
  return(p)
}


#### plot_compos_manual 20261129 ####

# 根据已经汇总的丰度表绘制组成图
#
# profile        : 行为 taxa 或 feature、列为 sample 的丰度表
# sample_meta    : 样本分组信息表
# display        : 按 group 或 sample 绘制组成图
# sample_col     : 样本 ID 列名
# group_col      : 样本分组列名
# top_n          : 保留的分类数量，包含 Others
# out_all        : 是否展示全部分类
# group_level    : 分组展示顺序
# sample_level   : 样本展示顺序
# taxa_level     : 分类展示顺序
# taxa_color     : 内置调色板名称或自定义颜色向量
# bar_width      : 柱状图宽度
# title          : 图标题
# legend_title   : 图例标题
# other_name     : 低丰度分类合并后的名称
# collapse_method: 分组丰度汇总方法
# remove_unknown : 是否删除未明确注释的分类
# base           : 相对丰度缩放基数
# ...            : 传递给 ggplot2::theme() 的额外参数
#
# 输入已经完成分类汇总，不需要 taxonomy。
# 默认先按 group 合并丰度，再进行相对丰度转换。

#' @title Plot Composition from an Aggregated Profile
#' @description Visualize the composition of an aggregated
#'   feature or taxon abundance profile across samples or groups.
#' @inheritParams plot_compos
#' @param out_all Whether to display all features without
#'   collapsing low-abundance features.
#' @param taxa_color A built-in palette name or a named or unnamed
#'   vector of colors.
#' @param other_name Label for the aggregated residual category.
#' @param collapse_method Method used to summarize samples by group.
#' @param base Scaling constant for relative abundance.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

plot_compos_manual <- function(
    profile, sample_meta = NULL, display = c("group", "sample"),
    sample_col = "sample", group_col = "group", top_n = 12, out_all = FALSE,
    group_level = NULL, sample_level = NULL, taxa_level = NULL, 
    taxa_color = "category20", bar_width = .75, title = NULL, 
    legend_title = NULL, other_name = "Others", collapse_method = "mean",
    remove_unknown = FALSE, base = 100, ...
) {
  # 1. Prepare profile
  display <- match.arg(display)
  
  if (display == "group" && is.null(sample_meta)) {
    stop("sample_meta is required when display = 'group'.")
  }
  
  profile <- .check_profile(profile)
  
  if (any(profile < 0, na.rm = TRUE)) {
    stop("Composition plots require non-negative abundances.")
  }
  
  profile <- profile[
    rowSums(profile, na.rm = TRUE) != 0,
    colSums(profile, na.rm = TRUE) != 0,
    drop = FALSE
  ]
  
  if (isTRUE(out_all)) top_n <- Inf
  
  # 2. Remove unknown taxa
  unknown_pattern <- paste0(
    "^([a-zA-Z]__)?(na|nan|null|none)?$|",
    "unknown|unclassified|unidentified|unassigned|uncultured|metagenome"
  )
  
  if (isTRUE(remove_unknown)) {
    profile <- profile[
      !grepl(unknown_pattern, rownames(profile), ignore.case = TRUE),
      , drop = FALSE
    ]
  }
  
  if (nrow(profile) == 0L) {
    stop("No taxa remained for plotting.")
  }
  
  # 3. Calculate relative abundance
  if (display == "group") {
    data <- profile_collapse(
      profile = profile, sample_meta = sample_meta,
      sample_col = sample_col, group_col = group_col,
      method = collapse_method
    ) |>
      profile_trans_ra(base = base, remove_empty = TRUE)
    
  } else {
    data <- profile_trans_ra(
      profile = profile, base = base, remove_empty = TRUE
    )
  }
  
  # 4. Collapse low-abundance taxa
  # top_n 包含 Others，未知分类不参与 top taxa 筛选
  if (is.finite(top_n) && top_n > 0) {
    select_taxa <- names(
      sort(rowSums(data, na.rm = TRUE), decreasing = TRUE)
    )
    
    select_taxa <- select_taxa[
      !grepl("unknown|unclass", select_taxa, ignore.case = TRUE)
    ]
    
    select_taxa <- utils::head(select_taxa, top_n - 1)
    
    data <- data.frame(data, check.names = FALSE) |>
      tibble::rownames_to_column("name") |>
      dplyr::mutate(name = ifelse(name %in% select_taxa, name, other_name)) |>
      dplyr::group_by(name) |>
      dplyr::summarise(
        dplyr::across(
          dplyr::everything(),
          \(x) sum(x, na.rm = TRUE)
        ),
        .groups = "drop"
      ) |>
      tibble::column_to_rownames("name")
  }
  
  # 5. Set taxon levels and colors
  if (is.null(taxa_level)) {
    taxa_level <- names(
      sort(rowSums(data, na.rm = TRUE), decreasing = TRUE)
    ) |> rev()
  }
  
  pals <- list(
    category20 = c(
      "#4E79A7", "#A0CBE8", "#F28E2B", "#FFBE7D", "#59A14F",
      "#8CD17D", "#B6992D", "#F1CE63", "#499894", "#86BCB6",
      "#E15759", "#FF9D9A", "#79706E", "#BAB0AC", "#D37295",
      "#FABFD2", "#B07AA1", "#D4A6C8", "#9D7660", "#D7B5A6"
    ),
    set3 = c(
      "#80b1d3", "#b3de69", "#fdb462", "#8dd3c7", "#bc80bd",
      "#fb8072", "#ffed6f", "#fccde5", "#bebada", "#ccebc5",
      "#ffffb3", "#d9d9d9"
    ),
    npj = c(
      "#3C5488", "#00A087", "#E64B35", "#4DBBD5", "#F39B7F",
      "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85"
    ),
    custom1 = c(
      "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
      "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC"
    ),
    custom2 = c(
      "#6B8E8D", "#C27D38", "#B85450", "#8E6C8A", "#7A9E59",
      "#D0A85C", "#7F8C8D", "#A67C52", "#C08A80", "#A4B494"
    ),
    custom3 = c(
      "#3B5BA5", "#57A0D3", "#6CC3A0", "#A1C349", "#F2C14E",
      "#F78154", "#D8576B", "#8D5A97", "#5D576B", "#B8B8B8"
    )
  )
  
  if (length(taxa_color) == 1L && taxa_color %in% names(pals)) {
    taxa_color <- pals[[taxa_color]]
  }
  
  # 保留原有未命名颜色向量的反向排列方式
  if (!is.null(taxa_color) && is.null(names(taxa_color))) {
    taxa_color <- rev(rep(taxa_color, length.out = length(taxa_level)))
  }
  
  taxa_color <- .resolve_group_colors(taxa_level, taxa_color)
  
  # 6. Prepare plotting data
  plot_df <- .profile_long(data)
  
  if (display == "group") {
    if (is.null(group_level)) group_level <- colnames(data)
    
    plot_df <- plot_df |>
      dplyr::rename(group = sample) |>
      dplyr::mutate(group = factor(group, levels = group_level))
    
    x_col <- "group"
    
  } else {
    if (is.null(sample_level)) sample_level <- colnames(data)
    
    plot_df <- plot_df |>
      dplyr::mutate(sample = factor(sample, levels = sample_level))
    
    x_col <- "sample"
  }
  
  plot_df$name <- factor(plot_df$name, levels = taxa_level)
  
  ylab <- if (base == 100) {
    "Relative Abundance (%)"
  } else {
    "Relative Abundance"
  }
  
  # 7. Draw composition plot
  p <- ggpubr::ggbarplot(
    plot_df, x = x_col, y = "value", fill = "name", color = "#000000",
    position = ggplot2::position_stack(), linewidth = .4, width = bar_width,
    palette = taxa_color, legend = "right", x.text.angle = 0
  ) +
    ggplot2::scale_y_continuous(expand = c(.02, 0)) +
    ggplot2::scale_x_discrete(expand = c(0, .5)) +
    ggplot2::labs(
      x = "", y = ylab, title = title, fill = legend_title
    ) +
    ggplot2::theme(
      axis.ticks.length = grid::unit(2, "mm"),
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(linewidth = .5, color = "#000000"),
      axis.text = ggplot2::element_text(size = 12, color = "#000000"),
      axis.title = ggplot2::element_text(size = 12, color = "#000000"),
      panel.background = ggplot2::element_rect(
        fill = NA, linewidth = .5, color = "#000000"
      ),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = .5, size = 12, face = "bold"),
      legend.text = ggplot2::element_text(
        size = 12, color = "#000000", face = "italic"
      ),
      legend.title = ggplot2::element_text(size = 12, color = "#000000"),
      legend.key.spacing.y = grid::unit(1, "mm"),
    ) +
    ggplot2::theme(...)
  
  return(p)
}


#### plot_taxa_boxplot 20261129 ####

# 对 profile 中每个 taxa 或 feature 绘制分组箱线图
#
# profile     : 行为 taxa 或 feature、列为 sample 的丰度表
# sample_meta : 样本分组信息表
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# group_level : 分组展示顺序
# group_color : 分组颜色向量
# transform   : 丰度转换方法，NULL / log10 / log2 / sqrt
# xlab        : x 轴标题
# ylab        : y 轴标题
# ...         : 传递给 plot_boxplot() 的统计、绘图及主题参数
#
# 使用 .align_profile_meta() 完成样本匹配。
# 使用 .profile_long() 将丰度矩阵转换为长格式。
# 使用 plot_boxplot() 绘制各 feature 的分组箱线图。
# 返回由多个 ggplot 对象组成的 list。

#' @title Plot Taxon Abundance Boxplots
#' @description Generate group-wise boxplots for individual taxa
#'   or features, with optional abundance transformation and
#'   statistical comparisons.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param group_level Optional order of group levels.
#' @param group_color Optional named or unnamed vector of group colors.
#' @param transform Abundance transformation method: "log10",
#'   "log2", or "sqrt". NULL disables transformation.
#' @param xlab X-axis label.
#' @param ylab Y-axis label.
#' @param ... Additional statistical, plotting, and theme arguments
#'   passed to `plot_boxplot()`.
#' @return A list of ggplot objects, one for each retained feature.
#' @export

plot_taxa_boxplot <- function(
    profile, sample_meta, sample_col = "sample", group_col = "group",
    group_level = NULL, group_color = NULL, transform = NULL,
    xlab = "", ylab = "Relative Abundance (%)", ...
) {
  # 1. Prepare profile and metadata
  aligned <- .align_profile_meta(profile, sample_meta, sample_col)
  
  profile <- .check_profile(aligned$profile)
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  # 删除全零 feature 和 sample
  profile <- profile[
    rowSums(profile != 0, na.rm = TRUE) > 0,
    colSums(profile != 0, na.rm = TRUE) > 0,
    drop = FALSE
  ]
  
  # 2. Transform abundance profile
  if (!is.null(transform)) {
    transform <- match.arg(
      tolower(transform), c("log10", "log2", "sqrt")
    )
    
    profile <- switch(
      transform,
      log10 = profile_trans_log10(profile),
      log2 = profile_trans_log2(profile),
      sqrt = profile_trans_sqrt(profile)
    )
  }
  
  feature_names <- rownames(profile)
  
  # 3. Prepare plotting data
  meta <- sample_meta |>
    dplyr::transmute(
      sample = as.character(.data[[sample_col]]),
      group = as.character(.data[[group_col]])
    ) |>
    dplyr::filter(
      sample %in% colnames(profile),
      !is.na(group)
    )
  
  if (is.null(group_level)) {
    group_level <- unique(meta$group)
  }
  
  group_level <- group_level[group_level %in% meta$group]
  
  meta <- meta |>
    dplyr::filter(group %in% group_level) |>
    dplyr::mutate(
      group = factor(group, levels = group_level)
    )
  
  data <- .profile_long(profile) |>
    dplyr::inner_join(meta, by = "sample")
  
  # 4. Set group colors
  if (is.null(group_color)) {
    group_color <- c(
      "#1f78b4", "#33a02c", "#e31a1c", "#ff7f00",
      "#6a3d9a", "#ffff99", "#b15928", "#a6cee3",
      "#b2df8a", "#fb9a99", "#fdbf6f", "#cab2d6"
    )
  }
  
  group_color <- .resolve_group_colors(group_level, group_color)
  
  # 5. Draw feature-level boxplots
  plot_args <- utils::modifyList(
    list(
      pairwise_method = "wilcox.test", point_size = 2.5, point_width = .25,
      box_width = .6, point_fill = NULL, show_legend = FALSE,
      plot.title = ggplot2::element_text(
        hjust = .5, size = 14, face = "bold.italic"
      )
    ),
    list(...),
    keep.null = TRUE
  )
  
  p_list <- purrr::map(feature_names, \(x) {
    plot_df <- data |>
      dplyr::filter(name == x) |>
      dplyr::select(sample, group, value)
    
    p <- do.call(
      plot_boxplot,
      c(
        list(
          data = plot_df, x = "group", y = "value", fill = "group", 
          palette = group_color, title = x, xlab = xlab, ylab = ylab
        ),
        plot_args
      )
    )
    
    return(p)
  })
  
  return(p_list)
}
