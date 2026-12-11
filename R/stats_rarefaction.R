#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20220529, 20261130 ####

# 20260916: standardize script metadata, function sections,
#           documentation, and naming style.
# 20260923: clarify metadata argument names and remove Chinese
#           text from Roxygen documentation.
# 20261130: standardize function names, reuse internal utilities,
#           refine rarefaction calculations, and support theme customization.


#### calc_specaccum 20261130 ####

# 计算物种或 feature 累积曲线
#
# profile     : 行为 feature、列为 sample 的丰度表
# permutations: random 方法的随机排列次数
# method      : 累积曲线计算方法
#               random / collector / exact / rarefaction / coleman
#
# 返回累计样本数量、feature richness 及其标准差。

#' @title Calculate Species Accumulation Curves
#' @description Calculate species or feature accumulation curves
#'   across increasing numbers of samples.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param permutations Number of random permutations used by
#'   the random accumulation method.
#' @param method Species accumulation method: "random", "collector",
#'   "exact", "rarefaction", or "coleman".
#' @return A data frame containing sample_n, richness, and sd.
#' @export

calc_specaccum <- function(
  profile, permutations = 99,
  method = c("random", "collector", "exact", "rarefaction", "coleman")
) {
  # 1. Prepare profile
  method <- match.arg(method)
  profile <- .check_profile(profile)
  
  # 2. Calculate species accumulation curve
  specaccum <- vegan::specaccum(
    t(profile),
    method = method, permutations = permutations
  )

  # 部分计算方法不返回标准差
  sd_vec <- specaccum$sd
  
  if (is.null(sd_vec)) {
    sd_vec <- rep(NA_real_, length(specaccum$sites))
  }
  
  # 3. Format output
  result <- data.frame(
    sample_n = specaccum$sites, 
    richness = specaccum$richness,
    sd = sd_vec,
    check.names = FALSE
  )
  
  return(result)
}


#### plot_specaccum 20261130 ####

# 绘制物种或 feature 累积曲线
#
# data        : calc_specaccum() 返回的结果
# sample_col  : 累计样本数量列名
# richness_col: richness 列名
# sd_col      : 标准差列名
# color       : 曲线及误差线颜色
# add_errorbar: 是否绘制误差线
# add_ribbon  : 是否绘制误差带
# fill        : 误差带填充颜色
# linetype    : 曲线线型
# xlab        : x 轴标题
# ylab        : y 轴标题
# title       : 图标题
# ...         : 传递给 ggplot2::theme() 的额外参数
#
# 误差线及误差带表示 richness ± SD。
# 同时启用两种误差展示方式时，优先使用 ribbon。

#' @title Plot Species Accumulation Curves
#' @description Visualize species accumulation curves with
#'   optional standard deviation error bars or ribbons.
#' @param data A data frame returned by `calc_specaccum()`.
#' @param sample_col Column containing cumulative sample numbers.
#' @param richness_col Column containing feature richness.
#' @param sd_col Column containing standard deviations.
#' @param color Curve and error-bar color.
#' @param add_errorbar Whether to draw error bars.
#' @param add_ribbon Whether to draw an uncertainty ribbon.
#' @param fill Ribbon fill color.
#' @param linetype Curve line type.
#' @param xlab X-axis label.
#' @param ylab Y-axis label.
#' @param title Plot title.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

plot_specaccum <- function(
  data, sample_col = "sample_n",
  richness_col = "richness", sd_col = "sd",
  color = "#de2726", add_errorbar = TRUE, add_ribbon = FALSE,
  fill = "#fcbba1", linetype = "solid",
  xlab = "Cumulative samples", ylab = "Cumulative features",
  title = "Species accumulation curve", ...
) {
  # 1. Prepare plotting data
  .check_columns(
    data, c(sample_col, richness_col, sd_col), object = "data"
  )
  
  plot_df <- data |>
    dplyr::transmute(
      sample_n = .data[[sample_col]],
      richness = .data[[richness_col]],
      sd = .data[[sd_col]]
    )
  
  # 2. Draw uncertainty ranges
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(sample_n, richness)
  )
  
  if (isTRUE(add_ribbon)) {
    p <- p +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = richness - sd, ymax = richness + sd),
        fill = fill, show.legend = FALSE
      )
  } else if (isTRUE(add_errorbar)) {
    p <- p +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = richness - sd, ymax = richness + sd),
        width = .6, linewidth = .4, color = color, show.legend = FALSE
      )
  }
  
  # 3. Draw accumulation curve
  p <- p +
    ggplot2::geom_line(
      linewidth = .4, color = color,
      linetype = linetype, show.legend = FALSE
    ) +
    ggplot2::labs(x = xlab, y = ylab, title = title) +
    ggplot2::scale_x_continuous(expand = c(.02, .02)) +
    ggplot2::scale_y_continuous(expand = c(.02, .02)) +
    ggpubr::theme_pubr() +
    ggplot2::theme(
      aspect.ratio = 1,
      axis.ticks.length = grid::unit(2, "mm")
    ) +
    ggplot2::theme(...)
  
  return(p)
}


#### calc_specaccum_by_group 20261130 ####

# 分组计算物种或 feature 累积曲线
#
# profile     : 行为 feature、列为 sample 的丰度表
# sample_meta : 样本分组信息表
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# group_level : 参与分析的分组及其顺序
# permutations: random 方法的随机排列次数
# method      : 累积曲线计算方法
#
# 使用 .align_profile_meta() 完成样本匹配。
# 使用 calc_specaccum() 独立计算各分组的累积曲线。

#' @title Calculate Species Accumulation Curves by Group
#' @description Calculate species or feature accumulation curves
#'   independently for selected sample groups.
#' @inheritParams calc_specaccum
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param group_level Optional groups retained for analysis
#'   and their order.
#' @return A data frame containing sample_n, richness, sd, and group.
#' @export

calc_specaccum_by_group <- function(
  profile, sample_meta, sample_col = "sample", group_col = "group",
  group_level = NULL, permutations = 99,
  method = c("random", "collector", "exact", "rarefaction", "coleman")
) {
  # 1. Prepare profile and metadata
  method <- match.arg(method)
  
  aligned <- .align_profile_meta(profile, sample_meta, sample_col)
  profile <- aligned$profile
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  group_vec <- as.character(sample_meta[[group_col]])
  
  if (is.null(group_level)) {
    group_level <- unique(group_vec)
  }
  
  group_level <- group_level[group_level %in% group_vec]
  
  # 2. Calculate accumulation curves by group
  result <- purrr::map_dfr(group_level, \(g) {
    profile_g <- profile[, group_vec %in% g, drop = FALSE]
    
    calc_specaccum(profile_g, permutations = permutations, method = method) |>
      dplyr::mutate(group = g)
  })
  
  return(result)
}


#### plot_specaccum_by_group 20261130 ####

# 绘制分组物种或 feature 累积曲线
#
# data        : calc_specaccum_by_group() 返回的结果
# sample_col  : 累计样本数量列名
# richness_col: richness 列名
# sd_col      : 标准差列名
# group_col   : 分组列名
# group_level : 分组展示顺序
# group_color : 分组颜色向量
# add_errorbar: 是否绘制误差线
# label_group : 是否在曲线末端标记组名
# add_ribbon  : 是否绘制误差带
# fill        : 误差带填充颜色
# linetype    : 曲线线型
# xlab        : x 轴标题
# ylab        : y 轴标题
# title       : 图标题
# ...         : 传递给 ggplot2::theme() 的额外参数

#' @title Plot Species Accumulation Curves by Group
#' @description Visualize group-specific species accumulation
#'   curves with optional uncertainty ranges and group labels.
#' @inheritParams plot_specaccum
#' @param data A data frame returned by `calc_specaccum_by_group()`.
#' @param group_col Column containing group labels.
#' @param group_level Optional order of group levels.
#' @param group_color Optional named or unnamed vector of group colors.
#' @param label_group Whether to label the endpoint of each group curve.
#' @return A ggplot object.
#' @export

plot_specaccum_by_group <- function(
  data, sample_col = "sample_n",
  richness_col = "richness", sd_col = "sd",
  group_col = "group", group_level = NULL, group_color = NULL,
  add_errorbar = TRUE, label_group = FALSE, add_ribbon = FALSE,
  fill = "grey85", linetype = "solid",
  xlab = "Number of samples", ylab = "Number of features",
  title = "Species accumulation curve", ...
) {
  # 1. Prepare plotting data
  .check_columns(
    data, c(sample_col, richness_col, sd_col, group_col),
    object = "data"
  )
  
  plot_df <- data |>
    dplyr::transmute(
      sample_n = .data[[sample_col]],
      richness = .data[[richness_col]],
      sd = .data[[sd_col]],
      group = as.character(.data[[group_col]])
    )
  
  # 设置分组顺序及颜色
  if (is.null(group_level)) {
    group_level <- unique(plot_df$group)
  }
  
  group_level <- group_level[group_level %in% plot_df$group]
  
  plot_df <- plot_df |>
    dplyr::filter(group %in% group_level) |>
    dplyr::mutate(
      group = factor(group, levels = group_level)
    )
  
  group_color <- .resolve_group_colors(group_level, group_color)
  
  # 2. Draw uncertainty ranges
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(sample_n, richness, color = group, group = group)
  )
  
  if (isTRUE(add_ribbon)) {
    p <- p +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = richness - sd, ymax = richness + sd),
        fill = fill, color = NA, show.legend = FALSE
      )
  } else if (isTRUE(add_errorbar)) {
    p <- p +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = richness - sd, ymax = richness + sd),
        width = .3, linewidth = .4, show.legend = FALSE
      )
  }
  
  # 3. Draw group-specific curves
  p <- p +
    ggplot2::geom_line(linewidth = .4, linetype = linetype) +
    ggplot2::scale_color_manual(values = group_color) +
    ggplot2::labs(x = xlab, y = ylab, title = title) +
    ggplot2::scale_x_continuous(expand = c(.02, .02)) +
    ggplot2::scale_y_continuous(expand = c(.02, .02)) +
    ggpubr::theme_pubr() +
    ggplot2::theme(
      aspect.ratio = 1,
      legend.position = "right",
      axis.ticks.length = grid::unit(2, "mm")
    )
  
  # 4. Label group endpoints
  if (isTRUE(label_group)) {
    label_df <- plot_df |>
      dplyr::group_by(group) |>
      dplyr::slice_max(sample_n, n = 1, with_ties = FALSE) |>
      dplyr::ungroup()
    
    p <- p +
      ggplot2::geom_label(
        data = label_df, ggplot2::aes(sample_n, richness, label = group),
        inherit.aes = FALSE, size = 2
      ) +
      ggplot2::guides(color = "none")
  }
  
  p <- p + ggplot2::theme(...)
  
  return(p)
}


#### calc_specaccum_by_depth 20261130 ####

# 根据测序深度计算各样本的稀释曲线
#
# profile: 行为 feature、列为 sample 的原始整数计数表
# step   : 相邻稀释深度之间的间隔
# seed   : 随机种子，NULL 表示不设置
#
# 在指定测序深度下，对测序量足够的样本进行随机抽平。
# 使用实际检出的 feature 数量作为 richness。
# 每个样本均包含 depth = 0、richness = 0 的起点。

#' @title Calculate Sample Rarefaction Curves by Sequencing Depth
#' @description Calculate observed feature richness at increasing
#'   sequencing depths using random rarefaction without replacement.
#' @param profile A feature-by-sample matrix or data frame
#'   containing non-negative integer counts.
#' @param step Positive integer increment between rarefaction depths.
#' @param seed Optional random seed for reproducibility.
#' @return A data frame containing sample, richness, and depth.
#' @export

calc_specaccum_by_depth <- function(
  profile, step = 1000, seed = NULL
) {
  # 1. Prepare count matrix
  profile <- .check_profile(profile) |> t()
  
  if (any(!is.finite(profile)) ||
      any(profile < 0 | profile != floor(profile))) {
    stop("profile must contain non-negative integer counts.")
  }
  
  if (length(step) != 1L || !is.numeric(step) ||
      !is.finite(step) || step <= 0 || step != floor(step)) {
    stop("step must be a single positive integer.")
  }
  
  if (!is.null(seed)) set.seed(seed)
  
  # 2. Prepare rarefaction depths
  depth_vec <- rowSums(profile)
  max_depth <- max(depth_vec)
  
  depth_grid <- unique(c(seq(0, max_depth, by = step), max_depth))
  
  # 3. Calculate richness at each sequencing depth
  result <- purrr::map_dfr(depth_grid, \(d) {
    sample_use <- depth_vec >= d
    profile_d <- profile[sample_use, , drop = FALSE]
    
    # depth = 0 时直接返回零，不执行随机抽平
    richness <- if (d == 0) {
      rep(0, nrow(profile_d))
    } else {
      rarefied <- vegan::rrarefy(profile_d, sample = d)
      rowSums(rarefied > 0)
    }
    
    data.frame(
      sample = rownames(profile_d),
      richness = as.numeric(richness),
      depth = d,
      check.names = FALSE
    )
  })
  
  return(result)
}


#### plot_specaccum_by_depth 20261130 ####

# 绘制各样本基于测序深度的稀释曲线
#
# data        : calc_specaccum_by_depth() 返回的结果
# sample_col  : 样本 ID 列名
# depth_col   : 测序深度列名
# richness_col: richness 列名
# ...         : 传递给 ggplot2::theme() 的额外参数

#' @title Plot Sample Rarefaction Curves by Sequencing Depth
#' @description Visualize sample-specific rarefaction curves
#'   across increasing sequencing depths.
#' @param data A data frame returned by `calc_specaccum_by_depth()`.
#' @param sample_col Column containing sample identifiers.
#' @param depth_col Column containing sequencing depths.
#' @param richness_col Column containing observed feature richness.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

plot_specaccum_by_depth <- function(
  data, sample_col = "sample",
  depth_col = "depth", richness_col = "richness", ...
) {
  # 1. Prepare plotting data
  .check_columns(
    data, c(sample_col, depth_col, richness_col), object = "data"
  )
  
  plot_df <- data |>
    dplyr::transmute(
      sample = as.character(.data[[sample_col]]),
      depth = .data[[depth_col]],
      richness = .data[[richness_col]]
    )
  
  # 2. Draw rarefaction curves
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(depth, richness, color = sample)
  ) +
    ggplot2::geom_line(linewidth = .6) +
    ggplot2::geom_point(size = 2) +
    ggplot2::labs(
      x = "Sequences per sample", y = "Observed features",
      color = "Sample"
    ) +
    ggplot2::scale_x_continuous(
      labels = scales::label_number()
    ) +
    ggpubr::theme_pubr() +
    ggplot2::theme(
      aspect.ratio = 3 / 4,
      axis.line = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.ticks.length = grid::unit(2, "mm"),
      legend.position = "right",
      panel.border = ggplot2::element_rect(
        fill = NA, linewidth = .5, color = "black"
      )
    ) +
    ggplot2::theme(...)
  
  return(p)
}


#### calc_rankabund 20261130 ####

# 计算各样本的 rank-abundance 数据
#
# profile: 行为 feature、列为 sample 的丰度表
#
# 使用 BiodiversityR::rankabundance() 独立计算各样本的丰度排序。
# 删除丰度为零的 feature。
# 返回 sample、rank 和 log_abundance 三列数据框。

#' @title Calculate Rank-Abundance Data
#' @description Calculate feature abundance ranks and logarithmic
#'   relative abundances independently for each sample.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @return A data frame containing sample identifiers, abundance
#'   ranks, and logarithmic relative abundances.
#' @export

calc_rankabund <- function(profile) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  # 2. Calculate rank-abundance data by sample
  result <- purrr::map_dfr(colnames(profile), \(s) {
    sample_mat <- t(profile[, s, drop = FALSE])
    
    BiodiversityR::rankabundance(sample_mat) |>
      data.frame(row.names = NULL, check.names = FALSE) |>
      dplyr::filter(abundance != 0) |>
      dplyr::transmute(
        sample = s,
        rank = rank,
        log_abundance = logabun
      )
  })
  
  return(result)
}


#### plot_rankabund 20261130 ####

# 绘制各样本的 rank-abundance 曲线
#
# data             : calc_rankabund() 返回的结果
# sample_col       : 样本 ID 列名
# rank_col         : feature 丰度排序列名
# log_abundance_col: 对数相对丰度列名
# ...              : 传递给 ggplot2::theme() 的额外参数

#' @title Plot Rank-Abundance Curves
#' @description Visualize feature abundance ranks against
#'   logarithmic relative abundances for individual samples.
#' @param data A data frame returned by `calc_rankabund()`.
#' @param sample_col Column containing sample identifiers.
#' @param rank_col Column containing feature abundance ranks.
#' @param log_abundance_col Column containing logarithmic
#'   relative abundances.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

plot_rankabund <- function(
  data, sample_col = "sample", rank_col = "rank",
  log_abundance_col = "log_abundance", ...
) {
  # 1. Prepare plotting data
  .check_columns(
    data, c(sample_col, rank_col, log_abundance_col),
    object = "data"
  )
  
  plot_df <- data |>
    dplyr::transmute(
      sample = as.character(.data[[sample_col]]),
      rank = .data[[rank_col]],
      log_abundance = .data[[log_abundance_col]]
    )
  
  color_n <- dplyr::n_distinct(plot_df$sample)
  
  # 2. Draw rank-abundance curves
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(rank, log_abundance, color = sample)
  ) +
    ggplot2::geom_line(linewidth = .5) +
    ggplot2::labs(
      x = "Feature rank",
      y = "log10 relative abundance (%)",
      color = NULL
    ) +
    ggplot2::theme(
      aspect.ratio = 3 / 4,
      axis.line = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 11, color = "black"),
      axis.ticks.length = grid::unit(2, "mm"),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(
        fill = NA, linewidth = .5, color = "black"
      ),
      panel.background = ggplot2::element_rect(
        fill = "transparent", color = "black"
      ),
      legend.key = ggplot2::element_rect(fill = NA, color = NA)
    ) +
    ggplot2::theme(...)
  
  return(p)
}