#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20211029, 20261129 ####

# 20230101: update function 'calc_alpha()'.
# 20231204: update function 'check_file_name()' was deprecated.
# 20260819: add functions about beta-diversity from the plot_PCoA.R script.
# 20260916: standardize documentation and rename internal data-frame variables
#           to the `*_df` style without changing returned component names.
# 20261128: standardize function headers, internal utilities, and code formatting.
# 20261129: standardize function names, refine diversity statistics,
#           reuse internal utilities, and support theme customization.

#### calc_alpha 20261128 ####

# 计算样本的 alpha diversity
#
# profile  : 行为 feature、列为 sample 的丰度表
# method   : alpha diversity 计算方法
#            richness / observed / chao1 / ace / shannon /
#            simpson / pielou / gc / pd
# tree     : 系统发育树，method = "pd" 时需要
# base     : Shannon 和 Pielou 指数的对数底数，默认自然对数
# value_col: 输出 alpha diversity 指标的列名
#
# richness 和 observed 均表示实际检出的 feature 数量。
# Chao1、ACE 和 Good's coverage 要求输入原始非负整数计数。
# Faith's PD 根据系统发育树计算，不包含到树根的距离。
# 返回包含 sample 和 alpha diversity 指标的两列数据框。

#' @title Calculate Alpha Diversity
#' @description Calculate taxonomic or phylogenetic alpha-diversity
#'   indices for individual samples from a feature abundance profile.
#' @param profile A feature-by-sample numeric matrix or data frame.
#'   Raw integer counts are required for Chao1, ACE, and Good's coverage.
#' @param method Alpha-diversity index: "richness", "observed",
#'   "chao1", "ace", "shannon", "simpson", "pielou", "gc", or "pd".
#' @param tree A phylogenetic tree of class `phylo`, required when
#'   method = "pd".
#' @param base Logarithm base used for Shannon diversity and
#'   Pielou's evenness.
#' @param value_col Name of the output column containing diversity values.
#' @return A data frame containing sample identifiers and the requested
#'   alpha-diversity values.
#' @export

calc_alpha <- function(
  profile, tree = NULL, base = exp(1), value_col = "value",
    method = c(
      "richness", "observed", "chao1", "ace", 
      "shannon", "simpson", "pielou", "gc", "pd"
    )
) {
  # 1. Prepare profile
  method <- match.arg(method)
  
  # vegan / picante 使用 sample × feature 的矩阵结构
  profile <- .check_profile(profile) |> t()
  
  if (any(profile < 0, na.rm = TRUE)) {
    stop("Alpha diversity requires non-negative abundances.")
  }
  
  # Chao1、ACE 和 Good's coverage 要求原始整数计数
  if (method %in% c("chao1", "ace", "gc")) {
    if (any(profile != floor(profile), na.rm = TRUE)) {
      stop("Chao1, ACE, and Good's coverage require integer counts.")
    }
  }
  
  # 2. Calculate alpha diversity
  result <- switch(
    method,
    richness = rowSums(profile > 0, na.rm = TRUE),
    observed = rowSums(profile > 0, na.rm = TRUE),
    chao1 = vegan::estimateR(profile)["S.chao1", ],
    ace = vegan::estimateR(profile)["S.ACE", ],
    shannon = vegan::diversity(profile, index = "shannon", base = base),
    simpson = vegan::diversity(profile, index = "simpson"),
    pielou = {
      observed <- rowSums(profile > 0, na.rm = TRUE)
      shannon <- vegan::diversity(profile, index = "shannon", base = base)
      shannon / log(observed, base = base)
    },
    gc = {
      # Good's coverage = 1 - singleton 数量 / 总丰度
      1 - rowSums(profile == 1, na.rm = TRUE) /
        rowSums(profile, na.rm = TRUE)
    },
    pd = {
      if (is.null(tree)) stop("tree must be provided when method = 'pd'.")
      picante::pd(profile, tree, include.root = FALSE)$PD
    }
  )
  
  # 3. Format output
  # 无法计算的指标统一设为 NA
  result[!is.finite(result)] <- NA_real_
  
  data <- data.frame(
    sample = rownames(profile),
    value = as.numeric(result),
    row.names = NULL,
    check.names = FALSE
  )
  
  colnames(data)[2] <- value_col
  
  return(data)
}


#### calc_distance 20261129 ####

# 计算样本间距离
#
# profile     : 行为 feature、列为 sample 的丰度表
# dist_method : 距离计算方法
# tree        : 系统发育树，dist_method = "unifrac" 时需要
# weighted    : 是否计算加权 UniFrac 距离
# transform   : 计算普通距离前的丰度转换方法
#               NULL 表示不进行转换
# remove_empty: 是否删除全零 feature 和 sample
# ...         : 传递给 vegdist() 或 UniFrac() 的额外参数
#
# 普通距离使用 vegan::vegdist() 计算。
# UniFrac 距离使用 phyloseq::UniFrac() 计算，不进行丰度转换。
# 返回包含样本间距离的 dist 对象。

#' @title Calculate Pairwise Sample Distances
#' @description Calculate ecological or phylogenetic distances
#'   between samples from a feature abundance profile, with optional
#'   abundance transformation and empty-feature filtering.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param dist_method Distance calculation method.
#' @param tree A phylogenetic tree required for UniFrac distances.
#' @param weighted Whether to calculate weighted UniFrac distances.
#' @param transform Abundance transformation method passed to
#'   `vegan::decostand()`. NULL disables transformation.
#'   Ignored for UniFrac distances.
#' @param remove_empty Whether to remove all-zero features and samples
#'   before transformation and empty samples for Bray-Curtis or
#'   Jaccard distances after transformation.
#' @param ... Additional arguments passed to `vegan::vegdist()`
#'   or `phyloseq::UniFrac()`.
#' @return A dist object containing pairwise sample distances.
#' @export

calc_distance <- function(
    profile,
    dist_method = c(
      "bray", "jaccard", "euclidean", "manhattan", "canberra",
      "kulczynski", "gower", "altGower", "morisita", "horn",
      "mountford", "raup", "binomial", "chao", "cao",
      "mahalanobis", "unifrac"
    ),
    tree = NULL, weighted = TRUE,
    transform = c(
      "hellinger", "total", "max", "frequency", "normalize",
      "range", "rank", "rrank", "standardize", "pa",
      "chi.square", "log", "clr", "rclr", "alr"
    ),
    remove_empty = TRUE, ...
) {
  # 1. Prepare profile
  dist_method <- match.arg(dist_method)
  profile <- .check_profile(profile)
  
  # 保留原有缺失丰度处理规则
  profile[!is.finite(profile)] <- 0
  
  # 删除全零 feature 和 sample，避免正负数相互抵消
  if (isTRUE(remove_empty)) {
    profile <- profile[
      rowSums(profile != 0) > 0,
      colSums(profile != 0) > 0,
      drop = FALSE
    ]
  }
  
  if (nrow(profile) == 0L) {
    stop("No valid features remained for distance calculation.")
  }
  
  if (ncol(profile) < 2L) {
    stop("Distance calculation requires at least two valid samples.")
  }
  
  # 2. Calculate UniFrac distances
  if (dist_method == "unifrac") {
    if (is.null(tree)) {
      stop("tree is required for UniFrac distance.")
    }
    
    if (any(profile < 0)) {
      stop("UniFrac distance requires non-negative abundances.")
    }
    
    ps <- phyloseq::phyloseq(
      phyloseq::otu_table(profile, taxa_are_rows = TRUE),
      phyloseq::phy_tree(tree)
    )
    
    distance <- phyloseq::UniFrac(ps, weighted = weighted, ...)
  
  } else {
    # 3. Transform abundance profile
    # vegan 使用 sample × feature 的矩阵结构
    sample_mat <- t(profile)
    
    if (!is.null(transform)) {
      transform <- match.arg(transform)
      sample_mat <- vegan::decostand(sample_mat, method = transform)
    }
    
    # 转换失败产生的非有限值不再直接替换为 0
    if (any(!is.finite(sample_mat))) {
      stop("Non-finite values were generated during profile transformation.")
    }
    
    # 4. Calculate ecological distances
    if (dist_method %in% c("bray", "jaccard")) {
      if (any(sample_mat < 0)) {
        stop("Bray-Curtis and Jaccard distances require non-negative abundances.")
      }
      # 仅对需要处理空样本的距离再次进行全零过滤
      if (isTRUE(remove_empty)) {
        sample_mat <- sample_mat[rowSums(sample_mat != 0) > 0, , drop = FALSE]
      }
    }

    if (nrow(sample_mat) < 2L) {
      stop("Distance calculation requires at least two valid samples.")
    }

    distance <- vegan::vegdist(
      sample_mat, method = dist_method, na.rm = TRUE, ...
    )
  }

  # 5. Format output
  distance <- stats::as.dist(distance)

  if (any(!is.finite(distance))) {
    stop("Non-finite distances were generated.")
  }

  return(distance)
}


#### calc_beta 20261129 ####

# 提取各分组内部样本之间的两两距离
#
# distance   : 已计算的距离矩阵或 dist 对象
# sample_meta: 样本分组信息表
# sample_col : 样本 ID 列名
# group_col  : 样本分组列名
#
# NA 和空字符串均作为独立分组处理。
# 每个分组内部的样本组合仅计算一次，不包含自身比较。

#' @title Calculate Within-Group Beta Diversity
#' @description Extract pairwise distances between samples
#'   belonging to the same group. Missing group labels are
#'   retained as a separate group.
#' @param distance A precomputed distance matrix or dist object.
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @return A data frame containing sample pairs, their distances,
#'   and group assignments.
#' @export

calc_beta <- function(
  distance, sample_meta, sample_col = "sample", group_col = "group"
) {
  # 1. Prepare distance and metadata
  .check_columns(
    sample_meta, c(sample_col, group_col), object = "sample_meta"
  )
  
  dist_mat <- as.matrix(distance)
  
  meta <- sample_meta |>
    dplyr::transmute(
      sample = as.character(.data[[sample_col]]),
      group = as.character(.data[[group_col]])
    ) |>
    dplyr::filter(sample %in% rownames(dist_mat))
  
  # 2. Extract within-group pairwise distances
  beta_df <- purrr::map_dfr(unique(meta$group), \(g) {
    sample_g <- meta$sample[meta$group %in% g]
    
    if (length(sample_g) < 2L) return(NULL)
    
    pair <- utils::combn(sample_g, 2)
    
    data.frame(
      sample_x = pair[1, ],
      sample_y = pair[2, ],
      value = dist_mat[cbind(
        match(pair[1, ], rownames(dist_mat)),
        match(pair[2, ], colnames(dist_mat))
      )],
      group = g,
      check.names = FALSE
    )
  })
  
  return(beta_df)
}

#### calc_adjusted_r2 20261129 ####


# 根据 PERMANOVA 结果计算 adjusted R2
#
# adonis_object: vegan::adonis2() 返回的整体模型检验结果

#' @title Calculate Adjusted R-Squared for PERMANOVA
#' @description Calculate the adjusted R-squared of an overall
#'   PERMANOVA model using its sample size, model degrees of
#'   freedom, and R-squared.
#' @param adonis_object An overall model test result returned
#'   by `vegan::adonis2()`.
#' @return A numeric adjusted R-squared value.
#' @export

calc_adjusted_r2 <- function(adonis_object) {
  n_observations <- adonis_object$Df[nrow(adonis_object)] + 1
  d_freedom <- adonis_object$Df[1]
  r2 <- adonis_object$R2[1]
  
  adjusted_r2 <- vegan::RsquareAdj(
    r2, n_observations, d_freedom
  )
  
  return(adjusted_r2)
}


#### calc_pairwise_adonis 20261129 ####

# 执行两两 PERMANOVA
#
# profile     : 行为 feature、列为 sample 的丰度表
# sample_meta : 样本分组信息表
# distance    : 已计算的距离矩阵或 dist 对象，优先于 profile
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# group_level : 参与两两比较的分组及其顺序
# dist_method : 距离计算方法
# transform   : 丰度转换方法，NULL 表示不转换
# permutations: PERMANOVA 置换次数
# add_plab    : 是否添加 P 值显著性标签
# dist_args   : 传递给 calc_distance() 的额外参数
# ...         : 传递给 vegan::adonis2() 的额外参数
#
# 使用 calc_distance() 统一计算样本间距离。
# 从距离矩阵中提取各分组对应的子矩阵进行两两 PERMANOVA。
# 返回 comparison、r2、r2adj、pval 及可选的 plab 列。

#' @title Calculate Pairwise PERMANOVA
#' @description Perform pairwise permutational multivariate
#'   analysis of variance between selected sample groups using
#'   an abundance profile or a precomputed distance matrix.
#' @inheritParams calc_distance
#' @inheritParams calc_pcoa
#' @param group_level Optional group levels retained for comparison.
#' @param add_plab Whether to add significance labels.
#' @param dist_args Additional arguments passed to `calc_distance()`.
#' @param ... Additional arguments passed to `vegan::adonis2()`.
#' @return A data frame containing group comparisons, R-squared,
#'   adjusted R-squared, unadjusted P values, and optional
#'   significance labels.
#' @export

calc_pairwise_adonis <- function(
  profile = NULL, sample_meta, distance = NULL,
  sample_col = "sample", group_col = "group",
  group_level = NULL, dist_method = "bray",
  transform = "total", permutations = 999,
  add_plab = TRUE, dist_args = list(), ...
) {
  # 1. Prepare distance and metadata
  if (is.null(distance)) {
    if (is.null(profile)) {
      stop("Either profile or distance must be provided.")
    }
    
    aligned <- .align_profile_meta(
      profile, sample_meta, sample_col
    )
    
    profile <- aligned$profile
    sample_meta <- aligned$sample_meta
    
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
  } else {
    distance <- stats::as.dist(distance)
  }
  
  # 2. Align sample metadata
  .check_columns(
    sample_meta, c(sample_col, group_col), object = "sample_meta"
  )
  
  sample_order <- labels(distance)
  
  meta <- sample_meta |>
    dplyr::transmute(
      sample = as.character(.data[[sample_col]]),
      group = as.character(.data[[group_col]])
    ) |>
    dplyr::filter(sample %in% sample_order, !is.na(group)) |>
    dplyr::arrange(match(sample, sample_order))
  
  if (anyDuplicated(meta$sample)) {
    stop("Duplicated sample identifiers were found in sample_meta.")
  }
  
  # 设置参与两两比较的分组
  if (is.null(group_level)) {
    group_level <- unique(meta$group)
  }
  
  group_level <- group_level[group_level %in% meta$group]
  
  if (length(group_level) < 2L) {
    stop("At least two groups are required.")
  }
  
  dist_mat <- as.matrix(distance)
  
  # 3. Perform pairwise PERMANOVA
  data <- purrr::map_dfr(
    utils::combn(group_level, 2, simplify = FALSE), \(x) {
      meta_x <- meta |>
        dplyr::filter(group %in% x) |>
        dplyr::mutate(group = factor(group, levels = x))
      
      if (nrow(meta_x) < 3L) {
        return(data.frame(
          comparison = paste0(x, collapse = "_vs_"),
          r2 = NA_real_,
          r2adj = NA_real_,
          pval = NA_real_
        ))
      }
      
      # 提取当前两个分组对应的距离矩阵
      distance_x <- stats::as.dist(
        dist_mat[meta_x$sample, meta_x$sample, drop = FALSE]
      )
      
      adonis <- vegan::adonis2(
        distance_x ~ group, data = meta_x,
        permutations = permutations,
        ...
      )
      
      data.frame(
        comparison = paste0(x, collapse = "_vs_"),
        r2 = adonis$R2[1],
        r2adj = calc_adjusted_r2(adonis),
        pval = adonis$`Pr(>F)`[1],
        check.names = FALSE
      )
    }
  )
  
  # 4. Add significance labels
  if (isTRUE(add_plab)) {
    data <- data |>
      dplyr::mutate(
        plab = cut(
          pval,
          breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
          labels = c("***", "**", "*", "ns")
        )
      )
  }
  
  return(data)
}


#### plot_pairwise_adonis 20261129 ####

# 绘制两两 PERMANOVA 结果
#
# data       : calc_pairwise_adonis() 返回的结果
# group_level: 分组展示顺序
# ...        : 传递给 ggplot2::theme() 的额外参数
#
# 圆点大小表示 PERMANOVA R2。
# 圆点填充颜色表示 P 值显著性水平。

#' @title Plot Pairwise PERMANOVA Results
#' @description Visualize pairwise PERMANOVA results using
#'   point sizes for R-squared and fill colors for significance.
#' @param data A data frame containing comparison, r2, and pval.
#' @param group_level Optional order of group levels.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

plot_pairwise_adonis <- function(data, group_level = NULL, ...) {
  # 1. Prepare plotting data
  .check_columns(data, c("comparison", "r2", "pval"), object = "data")

  plot_df <- data.frame(
    x = stringr::str_split_i(data$comparison, "_vs_", 1),
    y = stringr::str_split_i(data$comparison, "_vs_", 2),
    r2 = data$r2,
    pval = data$pval
  )
  
  if (is.null(group_level)) {
    group_level <- unique(c(plot_df$x, plot_df$y))
  }
  
  # 设置分组顺序及显著性标签
  plot_df <- plot_df |>
    dplyr::mutate(
      x = factor(x, levels = group_level),
      y = factor(y, levels = rev(group_level)),
      plab = dplyr::case_when(
        is.na(pval) ~ NA_character_,
        pval <= 0.001 ~ "p\u22640.001",
        pval < 0.01 ~ "p<0.01",
        pval < 0.05 ~ "p<0.05",
        TRUE ~ "p\u22650.05"
      ),
      plab = factor(
        plab,
        levels = c(
          "p\u22640.001", "p<0.01",
          "p<0.05", "p\u22650.05"
        )
      )
    )
  
  # 2. Draw pairwise PERMANOVA plot
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(x, y)
  ) +
    ggplot2::geom_tile(
      fill = "transparent", color = "black",
      width = 1, height = 1, linewidth = .4
    ) +
    ggplot2::geom_point(
      ggplot2::aes(size = r2, fill = plab),
      shape = 21, color = "black", stroke = .4,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = c(
        "p\u22640.001" = "#f46d43",
        "p<0.01" = "#fee08b",
        "p<0.05" = "#abdda4",
        "p\u22650.05" = "#3288bd"
      ),
      breaks = c(
        "p\u22640.001", "p<0.01",
        "p<0.05", "p\u22650.05"
      ),
      na.translate = FALSE
    ) +
    ggplot2::scale_size_continuous(range = c(6, 12)) +
    ggplot2::labs(x = "", y = "") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 10, color = "black"),
      axis.title = ggplot2::element_text(size = 10, color = "black"),
      panel.border = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      aspect.ratio = 1
    ) +
    ggplot2::guides(
      size = ggplot2::guide_legend(
        title = expression("Adonis" ~ R^2), order = 1
      ),
      fill = ggplot2::guide_legend(
        title = "Significance", order = 2,
        override.aes = list(size = 4)
      )
    ) +
    ggplot2::theme(...)
  
  return(p)
}


#### calc_pairwise_anosim 20261129 ####

# 执行两两 ANOSIM
#
# profile     : 行为 feature、列为 sample 的丰度表
# sample_meta : 样本分组信息表
# distance    : 已计算的距离矩阵或 dist 对象，优先于 profile
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# group_level : 参与两两比较的分组及其顺序
# dist_method : 距离计算方法
# transform   : 丰度转换方法，NULL 表示不转换
# permutations: ANOSIM 置换次数
# add_plab    : 是否添加 P 值显著性标签
# dist_args   : 传递给 calc_distance() 的额外参数
# ...         : 传递给 vegan::anosim() 的额外参数
#
# 使用 calc_distance() 统一计算样本间距离。
# 从距离矩阵中提取各分组对应的子矩阵进行两两 ANOSIM。
# 返回 comparison、r、pval 及可选的 plab 列。

#' @title Calculate Pairwise ANOSIM
#' @description Perform pairwise analysis of similarities
#'   between selected sample groups using an abundance profile
#'   or a precomputed distance matrix.
#' @inheritParams calc_pairwise_adonis
#' @param permutations Number of permutations used for ANOSIM.
#' @param ... Additional arguments passed to `vegan::anosim()`.
#' @return A data frame containing group comparisons, ANOSIM R
#'   statistics, unadjusted P values, and optional significance labels.
#' @export

calc_pairwise_anosim <- function(
    profile = NULL, sample_meta, distance = NULL,
    sample_col = "sample", group_col = "group",
    group_level = NULL, dist_method = "bray",
    transform = "total", permutations = 999,
    add_plab = TRUE, dist_args = list(), ...
) {
  # 1. Prepare distance and metadata
  if (is.null(distance)) {
    if (is.null(profile)) {
      stop("Either profile or distance must be provided.")
    }
    
    aligned <- .align_profile_meta(
      profile, sample_meta, sample_col
    )
    
    profile <- aligned$profile
    sample_meta <- aligned$sample_meta
    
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
  } else {
    distance <- stats::as.dist(distance)
  }
  
  # 2. Align sample metadata
  .check_columns(
    sample_meta, c(sample_col, group_col), object = "sample_meta"
  )
  
  sample_order <- labels(distance)
  
  meta <- sample_meta |>
    dplyr::transmute(
      sample = as.character(.data[[sample_col]]),
      group = as.character(.data[[group_col]])
    ) |>
    dplyr::filter(sample %in% sample_order, !is.na(group)) |>
    dplyr::arrange(match(sample, sample_order))
  
  if (anyDuplicated(meta$sample)) {
    stop("Duplicated sample identifiers were found in sample_meta.")
  }
  
  # 设置参与两两比较的分组
  if (is.null(group_level)) {
    group_level <- unique(meta$group)
  }
  
  group_level <- group_level[group_level %in% meta$group]
  
  if (length(group_level) < 2L) {
    stop("At least two groups are required.")
  }
  
  dist_mat <- as.matrix(distance)
  
  # 3. Perform pairwise ANOSIM
  data <- purrr::map_dfr(
    utils::combn(group_level, 2, simplify = FALSE), \(x) {
      meta_x <- meta |>
        dplyr::filter(group %in% x) |>
        dplyr::mutate(group = factor(group, levels = x))
      
      if (nrow(meta_x) < 3L) {
        return(data.frame(
          comparison = paste0(x, collapse = "_vs_"),
          r = NA_real_,
          pval = NA_real_
        ))
      }
      
      # 提取当前两个分组对应的距离矩阵
      distance_x <- stats::as.dist(
        dist_mat[meta_x$sample, meta_x$sample, drop = FALSE]
      )
      
      anosim <- vegan::anosim(
        distance_x, grouping = meta_x$group,
        permutations = permutations,
        ...
      )
      
      data.frame(
        comparison = paste0(x, collapse = "_vs_"),
        r = round(anosim$statistic, 4),
        pval = anosim$signif,
        check.names = FALSE
      )
    }
  )
  
  # 4. Add significance labels
  if (isTRUE(add_plab)) {
    data <- data |>
      dplyr::mutate(
        plab = cut(
          pval,
          breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
          labels = c("***", "**", "*", "ns")
        )
      )
  }
  
  return(data)
}


#### plot_pairwise_anosim 20261129 ####

# 绘制两两 ANOSIM 结果
#
# data       : calc_pairwise_anosim() 返回的结果
# group_level: 分组展示顺序
# ...        : 传递给 ggplot2::theme() 的额外参数
#
# 圆点大小表示 ANOSIM R 的绝对值。
# 圆点填充颜色表示 P 值显著性水平。

#' @title Plot Pairwise ANOSIM Results
#' @description Visualize pairwise ANOSIM results using point
#'   sizes for absolute R statistics and fill colors for significance.
#' @param data A data frame containing comparison, r, and pval.
#' @param group_level Optional order of group levels.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

plot_pairwise_anosim <- function(data, group_level = NULL, ...) {
  # 1. Prepare plotting data
  .check_columns(
    data, c("comparison", "r", "pval"), object = "data"
  )
  
  plot_df <- data.frame(
    x = stringr::str_split_i(data$comparison, "_vs_", 1),
    y = stringr::str_split_i(data$comparison, "_vs_", 2),
    r = data$r,
    pval = data$pval,
    check.names = FALSE
  )
  
  if (is.null(group_level)) {
    group_level <- unique(c(plot_df$x, plot_df$y))
  }
  
  # 设置分组顺序及显著性标签
  plot_df <- plot_df |>
    dplyr::mutate(
      x = factor(x, levels = group_level),
      y = factor(y, levels = rev(group_level)),
      r_size = abs(r),
      plab = dplyr::case_when(
        is.na(pval) ~ NA_character_,
        pval <= 0.001 ~ "p\u22640.001",
        pval < 0.01 ~ "p<0.01",
        pval < 0.05 ~ "p<0.05",
        TRUE ~ "p\u22650.05"
      ),
      plab = factor(
        plab,
        levels = c(
          "p\u22640.001", "p<0.01",
          "p<0.05", "p\u22650.05"
        )
      )
    )
  
  # 2. Draw pairwise ANOSIM plot
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(x, y)
  ) +
    ggplot2::geom_tile(
      fill = "transparent", color = "black",
      width = 1, height = 1, linewidth = .4
    ) +
    ggplot2::geom_point(
      ggplot2::aes(size = r_size, fill = plab),
      shape = 21, color = "black", stroke = .4,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = c(
        "p\u22640.001" = "#f46d43",
        "p<0.01" = "#fee08b",
        "p<0.05" = "#abdda4",
        "p\u22650.05" = "#3288bd"
      ),
      breaks = c(
        "p\u22640.001", "p<0.01",
        "p<0.05", "p\u22650.05"
      ),
      na.translate = FALSE
    ) +
    ggplot2::scale_size_continuous(range = c(6, 12)) +
    ggplot2::labs(x = "", y = "") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 10, color = "black"),
      axis.title = ggplot2::element_text(size = 10, color = "black"),
      plot.title = ggplot2::element_text(size = 10, color = "black"),
      panel.border = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      aspect.ratio = 1
    ) +
    ggplot2::guides(
      size = ggplot2::guide_legend(
        title = "ANOSIM |R|", order = 1
      ),
      fill = ggplot2::guide_legend(
        title = "Significance", order = 2,
        override.aes = list(size = 4)
      )
    ) +
    ggplot2::theme(...)
  
  return(p)
}


#### calc_betadisper 20261129 ####

# 计算组内 beta dispersion，并检验不同组之间的离散程度
#
# profile     : 行为 feature、列为 sample 的丰度表
# sample_meta : 样本分组信息表
# distance    : 已计算的距离矩阵或 dist 对象，优先于 profile
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# group_level : 分组顺序
# dist_method : 距离计算方法
# permutations: 置换检验的置换次数
# type        : 组中心类型，median 或 centroid
# bias_adjust : 是否执行小样本偏倚校正
# seed        : 设置随机种子
# ...         : 传递给 calc_distance() 的额外参数
#
# 使用 vegan::betadisper() 计算各样本到对应组中心的距离。
# 返回 beta dispersion 对象、置换检验、ANOVA、Tukey HSD
# 及样本到对应组中心的距离。

#' @title Calculate Multivariate Beta Dispersion
#' @description Calculate distances to group centers and assess
#'   differences in multivariate dispersion using permutation
#'   tests, ANOVA, and Tukey's HSD test.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param distance A precomputed distance matrix or dist object.
#'   Takes precedence over profile.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param group_level Optional order of group levels.
#' @param dist_method Distance calculation method.
#' @param permutations Number of permutations used for testing.
#' @param type Group center type: "median" or "centroid".
#' @param bias_adjust Whether to apply the small-sample bias correction.
#' @param seed set seed permutations.
#' @param ... Additional arguments passed to `calc_distance()`.
#' @return A list containing the fitted betadisper object,
#'   aligned metadata, permutation test, ANOVA, Tukey test,
#'   sample distances to group centers, and analysis settings.
#' @export

calc_betadisper <- function(
  profile = NULL, sample_meta, distance = NULL,
  sample_col = "sample", group_col = "group",
  group_level = NULL, dist_method = "bray",
  permutations = 999, type = c("median", "centroid"),
  seed = 2026, bias_adjust = FALSE, ...
) {
  # 1. Prepare distance
  type <- match.arg(type)
  
  .check_columns(sample_meta, c(sample_col, group_col), object = "sample_meta")
  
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
  
  # 2. Align sample metadata
  sample_order <- labels(distance)
  
  meta <- sample_meta |>
    dplyr::transmute(
      sample = as.character(.data[[sample_col]]),
      group = as.character(.data[[group_col]])
    ) |>
    dplyr::filter(sample %in% sample_order) |>
    dplyr::arrange(match(sample, sample_order))
  
  if (!identical(meta$sample, sample_order)) {
    stop("Sample metadata does not match the distance matrix.")
  }
  
  if (anyNA(meta$group)) {
    stop("Missing group labels were found in sample_meta.")
  }
  
  # 设置分组顺序
  if (is.null(group_level)) {
    group_level <- unique(meta$group)
  }
  
  group_level <- group_level[group_level %in% meta$group]
  
  if (!all(meta$group %in% group_level)) {
    stop("group_level must include all retained groups.")
  }
  
  meta$group <- factor(meta$group, levels = group_level)
  
  if (length(group_level) < 2L) {
    stop("At least two groups are required for betadisper.")
  }
  
  # 3. Calculate beta dispersion
  betadisper <- vegan::betadisper(
    distance, meta$group,
    type = type, bias.adjust = bias_adjust
  )
  
  # 4. Perform statistical tests
  set.seed(seed)
  permutest <- vegan::permutest(
    betadisper, permutations = permutations, pairwise = TRUE
  )
  
  anova_test <- stats::anova(betadisper)
  tukey_test <- stats::TukeyHSD(betadisper)
  
  # 5. Prepare sample distances
  dist_df <- data.frame(
    sample = names(betadisper$distances),
    value = as.numeric(betadisper$distances),
    check.names = FALSE
  ) |>
    dplyr::left_join(meta, by = "sample")
  
  # 6. Format output
  result <- list(
    object = betadisper,
    sample_meta = meta,
    permutest = permutest,
    anova = anova_test,
    tukey = tukey_test,
    dist_data = dist_df,
    type = type,
    bias_adjust = bias_adjust
  )
  
  attr(result$dist_data, "label") <- glue::glue(
    "The distance between each sample and the multivariate center of the group
    to which it belongs, calculated using the '{type}' method."
  )
  
  return(result)
}


#### plot_betadisper 20261129 ####

# 绘制组内 beta dispersion 箱线图
#
# result     : calc_betadisper() 返回的结果
# group_color: 分组颜色向量
# title      : 图标题
# subtitle   : 图副标题，NULL 时显示置换检验和 ANOVA 的 P 值
# show_grid  : 是否显示主网格线
# ...        : 传递给 ggplot2::theme() 的额外参数
#
# 展示各样本到对应分组中心的距离。

#' @title Plot Multivariate Beta Dispersion
#' @description Visualize sample distances to group centers
#'   with optional permutation test and ANOVA annotations.
#' @param result A result list returned by `calc_betadisper()`.
#' @param group_color Optional named or unnamed vector of group colors.
#' @param title Plot title.
#' @param subtitle Plot subtitle. NULL displays permutation
#'   test and ANOVA P values.
#' @param show_grid Whether to display major panel grid lines.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

plot_betadisper <- function(
  result, group_color = NULL, title = NULL, subtitle = NULL,
  show_grid = FALSE, ...
) {
  # 1. Prepare plotting data
  dist_df <- result$dist_data
  group_level <- levels(dist_df$group)
  group_color <- .resolve_group_colors(group_level, group_color)
  
  # 2. Prepare statistical annotation
  if (is.null(subtitle)) {
    p_perm <- result$permutest$tab[1, "Pr(>F)"]
    p_anova <- result$anova[1, "Pr(>F)"]
    
    p_perm <- if (is.na(p_perm)) {
      quote(italic(p) == "NA")
    } else if (p_perm < 0.001) {
      quote(italic(p) < 0.001)
    } else {
      bquote(italic(p) == .(sprintf("%.3f", p_perm)))
    }
    
    p_anova <- if (is.na(p_anova)) {
      quote(italic(p) == "NA")
    } else if (p_anova < 0.001) {
      quote(italic(p) < 0.001)
    } else {
      bquote(italic(p) == .(sprintf("%.3f", p_anova)))
    }
    
    subtitle <- bquote(
      "Permutation test:" ~ .(p_perm) ~ "," ~
        "ANOVA:" ~ .(p_anova)
    )
  }
  
  # 3. Prepare axis label
  ylab <- if (identical(result$type, "centroid")) {
    "Distance to centroid"
  } else {
    "Distance to spatial median"
  }
  
  # 4. Draw beta dispersion plot
  p <- ggpubr::ggboxplot(
    dist_df,
    x = "group", y = "value", fill = "group", legend = "none", 
    palette = group_color, xlab = "", ylab = ylab, outlier.shape = NA
  ) +
    ggplot2::geom_jitter(
      size = 3, width = .25, fill = "white", shape = 21, 
      color = "black", show.legend = FALSE
    ) +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme(
      axis.ticks.length = grid::unit(2, "mm"),
      plot.title = ggplot2::element_text(hjust = .5, face = "bold"),
      plot.subtitle = ggplot2::element_text(hjust = .5)
    )
  
  # 设置网格线
  if (isTRUE(show_grid)) {
    p <- p +
      ggplot2::theme(
        panel.grid.major = ggplot2::element_line(linewidth = .5, color = "grey90"),
        panel.grid.minor = ggplot2::element_blank()
      )
  }
  
  p <- p + ggplot2::theme(...)
  
  return(p)
}


#### calc_adonis_r2 20261129 ####

# 根据距离矩阵和样本分组直接计算 PERMANOVA R2
#
# distance    : 已计算的距离矩阵或 dist 对象
# group_labels: 与距离矩阵样本顺序一致的分组向量
#
# R2 = SS_between / SS_total
# SS_between = SS_total - SS_within
#
# SS_total : 总平方和
# SS_within: 各分组内部平方和之和
#
# 仅计算单因素 PERMANOVA R2，不执行置换检验。

#' @title Calculate PERMANOVA R-Squared
#' @description Calculate the R-squared of a one-factor
#'   PERMANOVA model directly from pairwise sample distances
#'   and group assignments without permutation testing.
#' @param distance A precomputed distance matrix or dist object.
#' @param group_labels Group labels aligned with the sample
#'   order of the distance matrix.
#' @return A numeric PERMANOVA R-squared value.
#' @export

calc_adonis_r2 <- function(distance, group_labels) {
  # 1. Prepare distance and group labels
  dist_mat <- as.matrix(distance)

  if (nrow(dist_mat) != length(group_labels)) {
    stop("The length of group_labels must match the number of samples.")
  }
  
  group_labels <- as.character(group_labels)
  
  if (anyNA(group_labels)) {
    stop("Missing values are not allowed in group_labels.")
  }
  
  # 2. Calculate total sum of squares
  ss_total <- sum(dist_mat^2, na.rm = TRUE) /
    (2 * nrow(dist_mat))
  
  # 3. Calculate within-group sum of squares
  ss_within <- purrr::map_dbl(
    unique(group_labels), \(x) {
      idx <- which(group_labels == x)
      sub_dist <- dist_mat[idx, idx, drop = FALSE]
      
      sum(sub_dist^2, na.rm = TRUE) / (2 * length(idx))
    }
  ) |>
    sum()
  
  # 4. Calculate PERMANOVA R2
  r2 <- (ss_total - ss_within) / ss_total
  
  return(r2)
}
