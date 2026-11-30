#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20260815, 20261105 ####

# 20260815: create new file for single-cell RNA-seq analysis functions.
# 20260902: add function 'scrna_reduction_plot()' and 'scrna_seurat_subsample()'
# 20260916: standardize scRNA function names; validate and document reduction plotting and Seurat subsampling; fix `grid::unit()` usage.
# 20260923: remove Chinese text from Roxygen documentation and correct export tags.
# 20261029: document module utilities, fix marker input and namespace calls, and align named cell identities.
# 20261105: updated most of the functions in this files, but not core methods.

#### scrna_feature_plots 20261104 ####

# 根据 marker 分组，批量绘制 Seurat FeaturePlot
# seurat : Seurat 对象
# markers: 命名 list，每个元素包含一组 marker genes
# ...    : 传递给 Seurat::FeaturePlot() 的其他参数
#
# 每个 marker 组占一行，第一列为组名，其余列为基因表达图。
# 自动去除 Seurat 对象中不存在的基因，并使用空白图补齐各行。
# 输出为 cowplot 组合图，可使用 ggplot2::ggsave() 保存。

#' @title Plot Grouped Marker Expression on a Seurat Embedding
#' @description Create one row of Seurat feature plots for each marker
#'   group. Missing genes are removed, and rows are padded to equal widths.
#' @param seurat A Seurat object.
#' @param markers A named list of character vectors containing marker genes.
#' @param ... Additional arguments passed to `Seurat::FeaturePlot()`.
#' @return A combined ggplot/cowplot object.
#' @export

scrna_feature_plots <- function(seurat, markers, ...) {
  # 1. Prepare marker genes
  if (!is.list(markers) || is.null(names(markers))) {
    stop("markers should be a named list of character vectors.")
  }

  marker_list <- lapply(
    markers, \(x) intersect(as.character(x), rownames(seurat))
  )

  marker_list <- marker_list[lengths(marker_list) > 0]

  if (length(marker_list) == 0L) {
    stop("None of the marker genes were found in the Seurat object.")
  }

  max_n <- max(lengths(marker_list))
  
  # 2. Plot each marker group
  # 每一组 marker 构建一行：组名、基因图和补齐用空白图
  plot_list <- purrr::imap(marker_list, \(gene_vec, group_name) {
    # 2.1 Group title
    title_plot <- ggpubr::ggtext(
      data.frame(x = 1, y = 1), "x", "y", size = 14, face = "bold",
      label = stringr::str_to_title(gsub("_", " ", group_name))
    ) +
      ggplot2::theme_void()

    # 2.2 Feature plots
    feature_plots <- lapply(gene_vec, \(gene) {
      Seurat::FeaturePlot(seurat, features = gene, ...) +
        ggplot2::theme(aspect.ratio = 1)
    })

    # 2.3 Fill empty positions
    blank_plot <- ggplot2::ggplot() +
      ggplot2::theme_void()

    cowplot::plot_grid(
      plotlist = c(
        list(title_plot), feature_plots, 
        rep(list(blank_plot), max_n - length(gene_vec))
      ), nrow = 1
    )
  }, .progress = TRUE)

  # 3. Suggested figure size
  message(
    paste0(
      '  ggsave("featureplot.pdf", width = ', 5.5 * (max_n + 1),
      ", height = ", 5 * length(marker_list), ")"
    )
  )
  
  # 4. Combine all marker groups
  cowplot::plot_grid(plotlist = plot_list, align = "v", ncol = 1)
}


#### scrna_violin_plot 20261107 ####

# 绘制 Seurat marker genes 在不同细胞群中的表达分布
#
# seurat      : Seurat 对象
# markers     : marker 基因向量或命名 list
# group_col   : metadata 分组列名；NULL 使用 Seurat 当前 Idents
# group_level : 指定细胞群顺序；NULL 使用当前分组顺序
# group_colors: 自定义细胞群颜色；NULL 使用默认颜色
#
# 自动去除不存在的 marker，按照基因分别绘制纵向分面小提琴图。
# 如果 markers 为命名 list，则在分面标签中添加 marker 组名。
# 同一基因出现在多个 marker 组时，仅保留首次出现的组名。
# 返回 ggplot 对象，并提示推荐保存尺寸。

#' @title Plot Marker Gene Expression by Cell Groups
#' @description Plot marker gene expression across cell groups using
#'   vertically faceted violin plots. Markers can be supplied as a
#'   character vector or a named list of marker sets.
#' @param seurat A Seurat object containing gene expression data.
#' @param markers A character vector or a named list of character
#'   vectors containing marker genes.
#' @param group_col Metadata column used for grouping. NULL uses
#'   the active Seurat identities.
#' @param group_level Optional order of cell groups.
#' @param group_colors Optional named vector of cell-group colors.
#' @return A ggplot object. A suggested save command is printed,
#'   but no file is written.
#' @export

scrna_violin_plot <- function(
  seurat, markers, group_col = NULL, group_level = NULL,
  group_colors = NULL
) {
  
  # 1. Prepare marker genes
  is_grouped <- is.list(markers) && !is.null(names(markers))
  
  marker_list <- if (is.list(markers)) markers else list(markers)
  
  marker_list <- lapply(
    marker_list, \(x) intersect(as.character(x), rownames(seurat))
  )
  marker_list <- marker_list[lengths(marker_list) > 0]
  
  if (length(marker_list) == 0L) {
    stop("None of the marker genes were found in the Seurat object.")
  }
  
  gene_vec <- unique(unlist(marker_list, use.names = FALSE))
  
  # 2. Extract expression and cell groups
  expression_df <- Seurat::FetchData(seurat, vars = gene_vec)
  cell_id <- rownames(expression_df)
  
  if (is.null(group_col)) {
    cell_group <- SeuratObject::Idents(seurat)[cell_id]
  } else {
    cell_meta <- seurat[[]]
    .check_columns(cell_meta, group_col, object = "Seurat metadata")
    cell_group <- cell_meta[cell_id, group_col, drop = TRUE]
  }
  
  if (is.null(group_level)) {
    group_level <- if (is.factor(cell_group)) {
      levels(droplevels(cell_group))
    } else {
      unique(as.character(cell_group))
    }
  }
  
  if (!all(unique(as.character(stats::na.omit(cell_group))) %in% group_level)) {
    stop("group_level must contain all observed cell groups.")
  }
  
  # 3. Prepare plotting data
  plot_df <- expression_df |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::mutate(
      group = factor(as.character(cell_group), levels = group_level)
    ) |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(gene_vec), names_to = "gene", values_to = "value"
    )
  
  # 4. Prepare gene labels
  gene_label <- gene_vec
  
  if (is_grouped) {
    gene_group <- rep(names(marker_list), lengths(marker_list))
    names(gene_group) <- unlist(marker_list, use.names = FALSE)
    
    gene_group <- gene_group[!duplicated(names(gene_group))]
    gene_label <- paste0("(", gene_group[gene_vec], ") ", gene_vec)
  }
  
  label_map <- stats::setNames(gene_label, gene_vec)
  plot_df$gene_label <- factor(label_map[plot_df$gene], levels = gene_label)

  # 5. Plot marker expression
  group_colors <- .resolve_group_colors(group_level, group_colors)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(.data$group, .data$value)) +
    ggplot2::geom_violin(ggplot2::aes(fill = .data$group), scale = "width") +
    ggplot2::scale_fill_manual(values = group_colors) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::facet_grid(.data$gene_label ~ ., scales = "free_y") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        angle = 45, hjust = 1, color = "black", size = 14
      ),
      axis.text.y = ggplot2::element_blank(),
      legend.position = "none",
      panel.spacing.y = grid::unit(0, "cm"),
      strip.text.y = ggplot2::element_text(
        angle = 0, size = 14, hjust = 0, face = "italic"
      ),
      strip.background.y = ggplot2::element_blank()
    )
  
  # 6. Suggested figure size
  message(
    paste0(
      'ggsave("violinplot.pdf", width = ',
      round(length(group_level) * 0.5 + 2),
      ', height = ',
      round(length(gene_vec) * 0.4 + 2), ")"
    )
  )
  
  p
}

#### scrna_module_score 20261104 ####

# 根据 marker gene sets 计算 Seurat module scores
#
# seurat : Seurat 对象，需包含标准化表达数据
# markers: 命名 list，每个元素为一个 marker gene set
#
# 每个 module 使用 Seurat::AddModuleScore() 独立计算评分。
# 仅使用 Seurat 对象中存在的基因，少于 2 个基因的 module 跳过。
# 评分结果添加至 metadata，命名为 <module>_score。
# 使用 Seurat 默认参数，包括随机种子。

#' @title Calculate Marker Module Scores for Seurat
#' @description Calculate module scores for each named marker set
#'   using `Seurat::AddModuleScore()`. Only genes present in the
#'   Seurat object are used.
#' @param seurat A Seurat object containing normalized expression data.
#' @param markers A uniquely named list of character vectors containing
#'   marker genes.
#' @return A Seurat object with module scores added to metadata as
#'   `<module>_score`. Existing columns with the same names are replaced.
#' @export

scrna_module_score <- function(seurat, markers) {
  # 1. Check marker list
  is_invalid <- (
    !is.list(markers) || length(markers) == 0 || 
      is.null(names(markers)) || anyNA(names(markers)) || 
      any(names(markers) == "") || anyDuplicated(names(markers)) || 
      !all(vapply(markers, is.character, logical(1)))
  )
  
  if (is_invalid) {
    stop("markers must be a non-empty, uniquely named list of character vectors.")
  }
  
  # 2. Calculate module scores
  for (nm in names(markers)) {
    genes <- intersect(markers[[nm]], rownames(seurat))

    if (length(genes) < 2L) {
      warning(
        "Skipping module '", nm, "': fewer than two matching genes.", 
        call. = FALSE
      )
      next
    }
    
    seurat <- Seurat::AddModuleScore(
      seurat, features = list(genes), name = paste0(nm, "_score"),
      search = FALSE
    )
    
    colnames(seurat@meta.data)[ncol(seurat@meta.data)] <- paste0(nm, "_score")
    
    message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | add ", nm, " score.")
  }
  
  seurat
}


#### scrna_module_violin_plot 20261107 ####

# 绘制不同细胞群的 module score 小提琴图
#
# seurat      : Seurat 对象，metadata 中包含以 "_score" 结尾的评分列
# group_col   : metadata 分组列名；NULL 使用 Seurat 当前 Idents
# group_level : 指定细胞群顺序；NULL 使用当前分组顺序
# group_colors: 自定义细胞群颜色；NULL 使用默认颜色
#
# 自动提取所有 module score，转换为长表后按 module 纵向分面。
# 每个 facet 对应一个 module，X 轴为细胞群，Y 轴为 module score。
# 保留原始细胞群顺序，返回 ggplot 对象，并提示推荐保存尺寸。

#' @title Plot Module Scores by Cell Groups
#' @description Plot numeric Seurat metadata columns ending in `_score`
#'   as vertically faceted violin plots. The suffix is removed from
#'   facet labels.
#' @param seurat A Seurat object containing module-score metadata.
#' @param group_col Metadata column used for grouping. NULL uses
#'   the active Seurat identities.
#' @param group_level Optional order of cell groups.
#' @param group_colors Optional named vector of cell-group colors.
#' @return A ggplot object. A suggested save command is printed,
#'   but no file is written.
#' @export

scrna_module_violin_plot <- function(
  seurat, group_col = NULL, group_level = NULL, group_colors = NULL
) {
  
  # 1. Prepare cell groups
  cell_meta <- seurat[[]]
  cell_id <- rownames(cell_meta)
  
  if (is.null(group_col)) {
    cell_group <- SeuratObject::Idents(seurat)[cell_id]
  } else {
    .check_columns(cell_meta, group_col, object = "Seurat metadata")
    cell_group <- cell_meta[cell_id, group_col, drop = TRUE]
  }
  
  if (is.null(group_level)) {
    group_level <- if (is.factor(cell_group)) {
      levels(droplevels(cell_group))
    } else {
      unique(as.character(cell_group))
    }
  }
  
  if (!all(unique(as.character(stats::na.omit(cell_group))) %in% group_level)) {
    stop("group_level must contain all observed cell groups.")
  }
  
  # 2. Extract module scores
  score_df <- dplyr::select(cell_meta, dplyr::ends_with("_score"))
  
  if (ncol(score_df) == 0L || !all(vapply(score_df, is.numeric, logical(1)))) {
    stop("Seurat metadata must contain numeric columns ending in '_score'.")
  }
  
  # 3. Prepare plotting data
  plot_df <- tibble::tibble(
    group = factor(as.character(cell_group), levels = group_level)
  ) |>
    dplyr::bind_cols(score_df) |>
    tidyr::pivot_longer(
      cols = dplyr::ends_with("_score"),
      names_to = "feature",
      values_to = "value"
    ) |>
    dplyr::mutate(feature = stringr::str_remove(.data$feature, "_score$"))
  
  # 4. Plot module scores
  group_colors <- .resolve_group_colors(group_level, group_colors)
  
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(.data$group, .data$value)) +
    ggplot2::geom_violin(ggplot2::aes(fill = .data$group), scale = "width") +
    ggplot2::scale_fill_manual(values = group_colors) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::facet_grid(.data$feature ~ ., scales = "free_y") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        angle = 45, hjust = 1, color = "black", size = 14
      ),
      axis.text.y = ggplot2::element_blank(),
      legend.position = "none",
      panel.spacing.y = grid::unit(0, "cm"),
      strip.text.y = ggplot2::element_text(
        angle = 0, size = 14, hjust = 0, face = "italic"
      ),
      strip.background.y = ggplot2::element_blank()
    )
  
  # 5. Suggested figure size
  n_module <- dplyr::n_distinct(plot_df$feature)
  
  message(
    paste0(
      'ggsave("violinplot.pdf", width = ',
      round(length(group_level) * 0.5 + 2),
      ', height = ',
      round(n_module * 0.4 + 2), ")"
    )
  )
  
  p
}


#### scrna_match_markers 20261104 ####

# 匹配 Seurat cluster 差异表达基因与已知细胞类型 marker
# 
# allmarkers: Seurat::FindAllMarkers() 输出结果
#   至少包含 gene、cluster、p_val_adj
# markers   : 命名 list，每个元素为一个细胞类型的 marker genes
#
# 首先筛选 p_val_adj < 0.05 的差异基因，再与已知 marker 匹配。
# 统计每个 cluster 与不同细胞类型匹配的 marker 数量和基因列表。
# 同一基因可属于多个细胞类型，但在同一 cell-cluster 组合中只计数一次。
#
# 输出：
#   cell    : 已知 marker 对应的细胞类型
#   cluster : Seurat cluster
#   match_n : 匹配的 marker 数量
#   genes   : 匹配的 marker genes，以逗号连接
#
# 注意：此函数仅统计 marker 重叠数量，不考虑表达效应大小、
#       marker 特异性或不同细胞类型 marker 集合大小。

#' @title Match Cluster Markers to Known Cell-Type Markers
#' @description Match significant cluster markers from Seurat differential
#'   expression results to predefined cell-type marker sets.
#' @param allmarkers A data frame returned by `Seurat::FindAllMarkers()`,
#'   containing `gene`, `cluster`, and `p_val_adj` columns.
#' @param markers A named list of character vectors containing
#'   cell-type marker genes.
#' @return A data frame containing `cell`, `cluster`, `match_n`, and
#'   `genes`, sorted by cluster and decreasing marker overlap.
#' @export

scrna_match_markers <- function(allmarkers, markers){
  
  # 1. Prepare marker genes
  if (!is.list(markers) || is.null(names(markers))) {
    stop("markers must be a named list of character vectors.")
  }
  
  .check_columns(
    allmarkers, c("gene", "cluster", "p_val_adj"), object = "allmarkers"
  )
  
  marker_long <- tibble::enframe(markers, name = "cell", value = "gene") |>
    tidyr::unnest_longer(gene)
  
  # 2. Match cluster markers
  allmarkers |>
    dplyr::filter(.data$p_val_adj < 0.05) |>
    dplyr::inner_join(marker_long, by = "gene", relationship = "many-to-many") |>
    dplyr::distinct(cell, cluster, gene) |>
    dplyr::group_by(cell, cluster) |>
    dplyr::summarise(
      match_n = dplyr::n(), genes = paste(gene, collapse = ","),
      .groups = "drop"
    ) |>
    dplyr::arrange(cluster, dplyr::desc(match_n), cell)
}

#### scrna_summarise_key_genes 20261104 ####

# 各细胞群中有多少细胞表达某个基因？
# 统计指定基因在不同细胞分组中的表达情况
#
# seurat    : Seurat 对象，RNA assay 包含 counts 和 data
# genes     : 需要统计的基因名称
# group_vars: 分组变量，可指定多个 metadata 列名
#
# positive  : counts > 0 定义为阳性细胞
# count     : 原始 UMI counts
# expr      : 标准化表达量，通常为 log-normalized expression
#
# 输出：
#   n_cells            : 总细胞数
#   positive_cells     : 阳性细胞数
#   percent            : 阳性细胞比例 (%)
#   mean_count         : 所有细胞平均 UMI counts
#   mean_count_positive: 阳性细胞平均 UMI counts
#   mean_expr          : 所有细胞平均标准化表达量
#   mean_expr_positive : 阳性细胞平均标准化表达量
#
# 没有阳性细胞时，阳性细胞均值返回 NA。

#' @title Summarise Marker Gene Expression in Seurat
#' @description Calculate positive-cell counts, detection fractions,
#'   and mean expression for selected genes across cell groups.
#' @param seurat A Seurat object with RNA counts and normalized data.
#' @param genes A character vector of gene names.
#' @param group_vars Metadata columns used for grouping.
#' @return A tibble containing gene-level expression summaries
#'   for each cell group.
#' @export

scrna_summarise_key_genes <- function(seurat, genes, group_vars) {
  # 1. Prepare genes and metadata
  .check_columns(seurat[[]], group_vars, object = "Seurat metadata")
  
  genes <- intersect(genes, rownames(seurat[["RNA"]]))
  
  counts <- Seurat::GetAssayData(
    seurat, assay = "RNA", layer = "counts" 
  )[genes, , drop = FALSE]
  
  exprs <- Seurat::GetAssayData(
    seurat, assay = "RNA", layer = "data"
  )[genes, , drop = FALSE]
  
  cell_meta <- seurat[[]][colnames(counts), group_vars, drop = FALSE]
  
  # 2. Summarise each gene
  purrr::map_dfr(seq_along(genes), \(x) {
    gene <- genes[x]
    count <- as.numeric(counts[x, ])
    expr <- as.numeric(exprs[x, ])

    df <- tibble::tibble(
      cell = colnames(counts),
      gene = gene,
      count = count,           # the raw UMI count of the given gene in a cell
      expr = expr,             # the logNormalized expression of the given gene in a cell
      positive = count > 0     # count > 0 designate as positive cell
    ) |>
      dplyr::bind_cols(cell_meta)
    
    df |> 
      dplyr::group_by(dplyr::across(dplyr::all_of(group_vars)), gene) |>
      dplyr::summarise(
        n_cells = dplyr::n(),
        positive_cells = sum(positive),
        percent = mean(positive) * 100,
        mean_count = mean(count),
        mean_count_positive = ifelse(
          sum(positive) > 0, mean(count[positive]), NA_real_
        ),
        mean_expr = mean(expr),
        mean_expr_positive = ifelse(
          sum(positive) > 0, mean(expr[positive]), NA_real_
        ),
        .groups = "drop"
      )
  })
}


#### scrna_compare_key_genes 20261110 ####

# 一个基因在不同细胞群之间是否存在整体差异？
# 比较不同细胞分组中指定基因的表达量和阳性细胞比例
#
# seurat       : Seurat 对象，RNA assay 包含 counts 和 data
# genes        : 需要比较的基因名称
# compare_var  : 需要比较的 metadata 分组变量
# group_vars   : 分层变量，可指定多个；NULL 表示不分层
# positive_only: TRUE 仅使用阳性细胞比较表达量
#
# 统计方法：
#   Kruskal-Wallis : 比较标准化表达量
#   Kruskal effect: epsilon-squared，使用 rstatix::kruskal_effsize()
#   Fisher's exact: 比较阳性细胞比例
#   Cramér's V    : 阳性状态与分组的关联强度，使用校正估计
#
# 当比较组超过两个时，Fisher 检验使用 Monte Carlo 模拟 P 值。
# 在每个分层内，分别对所有基因的两类 P 值进行 BH 校正。
#
# 注意：以细胞为观测单位，未处理样本或动物层面的伪重复问题。

#' @title Compare Marker Gene Expression Across Cell Groups
#' @description Compare normalized expression and detection rates
#'   using Kruskal-Wallis and Fisher's exact tests.
#' @param seurat A Seurat object containing RNA counts and normalized data.
#' @param genes A character vector of gene names.
#' @param compare_var Metadata column defining comparison groups.
#' @param group_vars Optional metadata columns used for stratification.
#' @param positive_only Whether to compare expression using only
#'   cells with positive UMI counts.
#' @return A tibble containing Kruskal-Wallis statistics,
#'   effect sizes, Fisher P-values, and BH-adjusted P-values.
#' @export

scrna_compare_key_genes <- function(
    seurat, genes, compare_var, group_vars = NULL, positive_only = FALSE
) {
  # 1. Prepare data
  if (compare_var %in% group_vars) {
    stop("compare_var cannot be included in group_vars.")
  }
  
  .check_columns(
    seurat[[]], c(compare_var, group_vars), object = "Seurat metadata"
  )
  
  # 提取表达矩阵
  genes <- intersect(genes, rownames(seurat[["RNA"]]))
  
  if (length(genes) == 0) {
    stop("No genes found in RNA assay.")
  }
  
  counts <- SeuratObject::GetAssayData(
    seurat, assay = "RNA", layer = "counts"
  )[genes, , drop = FALSE]
  
  expr <- SeuratObject::GetAssayData(
    seurat, assay = "RNA", layer = "data"
  )[genes, , drop = FALSE]
  
  # 提取分组信息
  cell_meta <- seurat[[]][
    colnames(counts), c(group_vars, compare_var), drop = FALSE
  ]
  
  # 2. Compare each gene
  result <- purrr::map_dfr(genes, \(x) {
    df <- tibble::tibble(
      cell = colnames(counts),
      gene = x,
      count = as.numeric(Matrix::colSums(counts[x, , drop = FALSE])),
      expr = as.numeric(Matrix::colSums(expr[x, , drop = FALSE]))
    ) |>
      dplyr::mutate(positive = .data$count > 0) |>
      dplyr::bind_cols(cell_meta) |>
      tidyr::drop_na(dplyr::all_of(c(group_vars, compare_var))) |>
      dplyr::mutate(comparison = as.character(.data[[compare_var]]))
    
    df |>
      dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) |>
      dplyr::group_modify(~ {
        data <- .x
        n_cells <- nrow(data)
        n_groups <- dplyr::n_distinct(data$comparison)
          
        # 2.1 Kruskal-Wallis: expression differences
        stat_df <- if (positive_only) {
          dplyr::filter(data, positive)
        } else {
          data
        }
          
        kw_stat <- NA_real_
        kw_df <- NA_real_
        kw_effect <- NA_real_
        kw_pval <- NA_real_
        
        n <- nrow(stat_df)
        k <- dplyr::n_distinct(stat_df$comparison)
        
        if (k >= 2L && n > k && dplyr::n_distinct(stat_df$expr) > 1L) {
          test <- stats::kruskal.test(expr ~ comparison, data = stat_df)
          effect <- rstatix::kruskal_effsize(stat_df, expr ~ comparison)
          kw_stat <- unname(test$statistic)
          kw_df <- unname(test$parameter)
          kw_effect <- effect$effsize
          kw_pval <- test$p.value
        }
          
        # 2.2 Fisher: positive-cell fractions
        tab <- table(
          positive = factor(data$positive, levels = c(FALSE, TRUE)),
          group = data$comparison
        )
        
        ft_pval <- NA_real_
        cramer_v <- NA_real_
        
        if (ncol(tab) >= 2L && all(rowSums(tab) > 0L)) {
          ft <- stats::fisher.test(
            tab, simulate.p.value = ncol(tab) > 2L, B = 100000
          )
          
          ft_pval <- ft$p.value
          
          cramer_v <- effectsize::cramers_v(
            tab, adjust = TRUE, ci = NULL
          )$Cramers_v
        }
        
        tibble::tibble(
          n_cells = n_cells,
          n_groups = n_groups,
          kruskal_statistic = kw_stat,
          kruskal_df = kw_df,
          kruskal_effect_size = kw_effect,
          kruskal_pval = kw_pval,
          cramer_v_adj = cramer_v,
          fisher_pval = ft_pval
        )
      }) |>
      dplyr::ungroup() |> 
      dplyr::mutate(gene = x, .before = 1)
  })
  
  # 3. BH correction within each stratum
  result |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) |>
    dplyr::mutate(
      kruskal_padj = stats::p.adjust(kruskal_pval, method = "BH"), 
      .after = "kruskal_pval"
    ) |>
    dplyr::mutate(
      fisher_padj = stats::p.adjust(fisher_pval, method = "BH"), 
      .after = "fisher_pval"
    ) |>
    dplyr::ungroup()
}


#### scrna_gene_enrichment 20261112 ####

# 分析指定基因在不同细胞类型中的 one-vs-rest 富集
#
# seurat          : Seurat 对象
# genes           : 需要分析的基因名称
# celltype_col    : 细胞类型所在的 metadata 列名
# group_vars      : 分层变量；NULL 不分层，可指定多个 metadata 列
# assay           : 表达数据所在 assay，默认 RNA
# expr_mode       : "positive" 只比较阳性细胞，"all" 比较全部细胞
# expr_pseudocount: 计算表达量比值时使用的伪计数
# detailed        : 是否返回完整统计信息；FALSE 仅保留核心指标，TRUE 包含细胞数量及阳性/阴性计数
#
# 在每个分层内，逐一比较目标细胞类型与其他所有细胞类型：
#   1. Fisher 检验基因检出概率
#   2. 计算 odds ratio、log2 OR 和近似 95% CI
#   3. 计算平均线性表达量及 log2 FC
#   4. Wilcoxon 检验表达量差异
#
# counts > 0 定义为阳性细胞。
# 假定 data layer 为 Seurat LogNormalize 的 log1p 表达量，
# 使用 expm1() 还原到线性尺度计算平均表达量及 FC。
# OR 存在零单元格时使用 Haldane-Anscombe 0.5 校正。
# Fisher 检验使用原始细胞计数。
# 每个分层内对所有 gene × celltype 组合进行 BH 校正。
#
# 注意：以细胞为观测单位，未考虑生物学重复。

#' @title Analyze Gene Enrichment Across Cell Types
#' @description Evaluate gene detection and expression enrichment
#'   for each cell type against all other cell types using one-vs-rest
#'   comparisons within optional metadata strata.
#' @param seurat A Seurat object containing counts and normalized data.
#' @param genes Character vector of gene names.
#' @param celltype_col Metadata column containing cell-type annotations.
#' @param group_vars Optional metadata columns used for stratification.
#'   NULL performs comparisons without stratification.
#' @param assay Assay containing counts and log-normalized expression data.
#' @param expr_mode Whether to compare expression among positive cells
#'   ("positive") or all cells ("all").
#' @param expr_pseudocount Positive pseudocount added when calculating
#'   expression fold changes.
#' @param detailed Whether to return detailed statistics, including cell counts 
#'   and positive/negative detection counts.
#' @return A tibble containing cell-type-specific detection frequencies,
#'   odds ratios, approximate confidence intervals, expression fold changes,
#'   Fisher and Wilcoxon P-values, and BH-adjusted P-values.
#' @export

scrna_gene_enrichment <- function(
    seurat, genes, celltype_col = "celltype", group_vars = NULL, assay = "RNA", 
    expr_mode = c("positive", "all"), expr_pseudocount = 1e-6, detailed = FALSE
) {
  # 1. Prepare expression data and metadata
  expr_mode <- match.arg(expr_mode)
  
  if (celltype_col %in% group_vars) {
    stop("celltype_col cannot be included in group_vars.")
  }
  
  .check_columns(
    seurat[[]], c(celltype_col, group_vars),
    object = "Seurat metadata"
  )
  
  # 仅保留指定 assay 中存在的基因
  genes <- intersect(genes, rownames(seurat[[assay]]))
  
  if (length(genes) == 0L) {
    stop("No matching genes found in the selected assay.")
  }
  
  # 同时要求原始 counts 和标准化 data layer
  if (!all(c("counts", "data") %in% SeuratObject::Layers(seurat[[assay]]))) {
    stop("The selected assay must contain counts and data layers.")
  }
  
  counts <- SeuratObject::GetAssayData(
    seurat, assay = assay, layer = "counts"
  )[genes, , drop = FALSE]
  
  expr <- SeuratObject::GetAssayData(
    seurat, assay = assay, layer = "data"
  )[genes, colnames(counts), drop = FALSE]
  
  # metadata 按表达矩阵的细胞顺序对齐
  # 内部统一使用 celltype 列名，便于后续统计
  cell_meta <- seurat[[]][
    colnames(counts), c(group_vars, celltype_col), drop = FALSE
  ] |>
    dplyr::mutate(celltype = as.character(.data[[celltype_col]])) |>
    dplyr::select(dplyr::all_of(group_vars), celltype)
  
  # 2. Analyze each gene
  result <- purrr::map_dfr(genes, \(x) {
    # 提取当前基因在所有细胞中的 counts 和标准化表达量
    df <- tibble::tibble(
      gene = x,
      count = as.numeric(Matrix::colSums(counts[x, , drop = FALSE])),
      expr = as.numeric(Matrix::colSums(expr[x, , drop = FALSE]))
    ) |>
      dplyr::mutate(
        positive = .data$count > 0,
        # Seurat LogNormalize: log1p(expression) -> linear expression
        expr = expm1(.data$expr)
      ) |>
      dplyr::bind_cols(cell_meta) |>
      tidyr::drop_na(dplyr::all_of(c(group_vars, "celltype")))
    
    # 在每个分层内独立进行 one-vs-rest 比较
    # gene 作为分组键，确保 group_vars = NULL 时也能正常执行
    df |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(group_vars, "gene")))) |>
      dplyr::group_modify(~ {
        data <- .x
        celltypes <- unique(data$celltype)
        
        # 当前分层内至少存在两种细胞类型，才能构建参照组
        if (length(celltypes) < 2L) return(tibble::tibble())
        
        purrr::map_dfr(celltypes, \(celltype) {
          # target: 当前细胞类型；other: 同一分层内其他所有细胞类型
          is_target <- data$celltype == celltype
          # 2.1 Detection enrichment: Fisher's exact test
          # 根据 counts > 0 判断当前基因是否检出
          #              Positive  Negative
          # Target          a         b
          # Other           c         d
          a <- sum(data$positive[is_target])
          b <- sum(!data$positive[is_target])
          c <- sum(data$positive[!is_target])
          d <- sum(!data$positive[!is_target])
          
          tab <- matrix(
            c(a, b, c, d), nrow = 2, byrow = TRUE,
            dimnames = list(
              group = c("target", "other"), status = c("pos", "neg")
            )
          )
          
          # Fisher 检验使用未经校正的原始细胞计数
          fisher_pval <- stats::fisher.test(tab)$p.value
          
          # OR = (a / b) / (c / d) = (a * d) / (b * c)
          # 存在零单元格时，使用 Haldane–Anscombe 校正，
          # 四个单元格均加 0.5，避免 OR 为 0 或 Inf
          tab_OR <- tab
          if (any(tab_OR == 0)) tab_OR <- tab_OR + 0.5
          
          odds_ratio <- 
            (tab_OR["target", "pos"] * tab_OR["other", "neg"]) / 
            (tab_OR["target", "neg"] * tab_OR["other", "pos"])
          
          # log2_OR > 0 表示目标细胞类型的基因检出 odds 更高
          log2_OR <- log2(odds_ratio)
          
          # 基于 log(OR) 的正态近似计算 95% CI
          # SE(log OR) = sqrt(1/a + 1/b + 1/c + 1/d)
          se_log_OR <- sqrt(sum(1 / tab_OR))
          log2_OR_low  <- (log(odds_ratio) - 1.96 * se_log_OR) / log(2)
          log2_OR_high <- (log(odds_ratio) + 1.96 * se_log_OR) / log(2)
          
          # 2.2 Expression enrichment
          # positive: 仅比较 counts > 0 的细胞表达强度
          # all: 比较所有细胞，综合反映检出率和表达强度
          if (expr_mode == "positive") {
            # 只比较检测阳性的细胞
            target_expr <- data$expr[is_target & data$positive]
            other_expr <- data$expr[!is_target & data$positive]
          } else {
            # 比较所有细胞，包括零表达
            target_expr <- data$expr[is_target]
            other_expr <- data$expr[!is_target]
          }
          
          # 在选定的细胞范围内分别计算 target 和 other 的平均表达
          # 某组没有符合条件的细胞时，平均表达定义为 NA
          mean_expr_target <- if (length(target_expr) > 0L) {
            mean(target_expr)
          } else {
            NA_real_
          }
          
          mean_expr_other <- if (length(other_expr) > 0L) {
            mean(other_expr)
          } else {
            NA_real_
          }
          
          # log2_expr = log2((mean_target + pseudo) / (mean_other + pseudo))
          # 正值表示目标细胞类型平均表达量更高
          log2_expr <- if (
            is.finite(mean_expr_target) && is.finite(mean_expr_other)
          ) {
            log2(
              (mean_expr_target + expr_pseudocount) /
                (mean_expr_other + expr_pseudocount)
            )
          } else {
            NA_real_
          }
          
          # 2.3 Wilcoxon test
          # 比较 target 与 other 的表达分布
          # 检验的是表达分布差异，而不是直接检验平均表达量 FC
          wilcox_pval <- if (
            length(target_expr) > 0L && length(other_expr) > 0L &&
            dplyr::n_distinct(c(target_expr, other_expr)) > 1L
          ) {
            stats::wilcox.test(target_expr, other_expr, exact = FALSE)$p.value
          } else {
            NA_real_
          }
          
          # 2.4 Return statistics
          # percent_Target / percent_Other 为 0-1 比例，而非百分数
          if (detailed) {
            tibble::tibble(
              celltype         = celltype,
              n_target         = sum(is_target),
              n_other          = sum(!is_target),
              pos_target       = a,
              neg_target       = b,
              pos_other        = c,
              neg_other        = d,
              percent_target   = a / (a + b),
              percent_other    = c / (c + d),
              odds_ratio       = as.numeric(odds_ratio),
              log2_OR          = as.numeric(log2_OR),
              log2_OR_low      = as.numeric(log2_OR_low),
              log2_OR_high     = as.numeric(log2_OR_high),
              fisher_pval      = fisher_pval,
              mean_expr_target = mean_expr_target,
              mean_expr_other  = mean_expr_other,
              log2_expr        = log2_expr,
              wilcox_pval      = wilcox_pval,
              expr_mode        = expr_mode
            )
          } else {
            tibble::tibble(
              celltype         = celltype,
              percent_target   = a / (a + b),
              percent_other    = c / (c + d),
              odds_ratio       = as.numeric(odds_ratio),
              log2_OR          = as.numeric(log2_OR),
              log2_OR_low      = as.numeric(log2_OR_low),
              log2_OR_high     = as.numeric(log2_OR_high),
              fisher_pval      = fisher_pval,
              mean_expr_target = mean_expr_target,
              mean_expr_other  = mean_expr_other,
              log2_expr        = log2_expr,
              wilcox_pval      = wilcox_pval
            )
          }
        })
      }) |>
      dplyr::ungroup()
  })
  
  # 3. BH correction within each stratum
  if (nrow(result) == 0L) return(result)
  
  result |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) |>
    dplyr::mutate(
      fisher_padj = stats::p.adjust(.data$fisher_pval, method = "BH"),  
      .after = "fisher_pval"
    ) |>
    dplyr::mutate(
      wilcox_padj = stats::p.adjust(.data$wilcox_pval, method = "BH"),
      .after = "wilcox_pval"
    ) |>
    dplyr::ungroup() |>
    dplyr::rename(!!celltype_col := celltype) |>
    dplyr::relocate(
      gene, dplyr::all_of(group_vars),
      dplyr::all_of(celltype_col)
    )
}


#### scrna_summarise_key_cells 20261104 ####

# 不同样本或组织中，各细胞类型占多少？
# 统计不同分组中各细胞类型的数量和比例
#
# seurat      : Seurat 对象
# group_vars  : 分组变量，可指定多个 metadata 列名
# cells       : 指定统计的细胞类型；NULL 表示全部
# celltype_col: 细胞类型所在的 metadata 列名
#               NULL 使用 Seurat 当前 Idents
#
# 输出：
#   celltype: 细胞类型
#   n_total : 当前分组的全部细胞数
#   n_cells : 当前分组中该细胞类型的数量
#   percent : 该细胞类型在当前分组中的比例 (%)
#
# n_total 基于所有有效细胞计算，不随 cells 筛选而改变。
# 不存在的 celltype-group 组合补零。

#' @title Summarise Cell-Type Composition in Seurat
#' @description Calculate cell counts and percentages for each cell type
#'   across groups defined by Seurat metadata.
#' @param seurat A Seurat object.
#' @param group_vars Metadata columns used for grouping.
#' @param cells Optional character vector of cell types to summarise.
#'   NULL includes all observed cell types.
#' @param celltype_col Optional metadata column containing cell types.
#'   NULL uses the active Seurat identities.
#' @return A tibble containing grouping variables, celltype,
#'   n_total, n_cells, and percent.
#' @export

scrna_summarise_key_cells <- function(
    seurat, group_vars, cells = NULL, celltype_col = NULL
) {
  # 1. Prepare cell metadata
  cell_meta <- seurat[[]]
  
  .check_columns(
    cell_meta, c(group_vars, celltype_col),
    object = "Seurat metadata"
  )
  
  celltype <- if (is.null(celltype_col)) {
    as.character(SeuratObject::Idents(seurat)[rownames(cell_meta)])
  } else {
    as.character(cell_meta[[celltype_col]])
  }
  
  cell_meta <- cell_meta |>
    dplyr::select(dplyr::all_of(group_vars)) |>
    dplyr::mutate(celltype = celltype) |>
    tidyr::drop_na(dplyr::all_of(c(group_vars, "celltype")))
  
  # 2. Count total cells per group
  group_total <- cell_meta |>
    dplyr::count(
      dplyr::across(dplyr::all_of(group_vars)), name = "n_total"
    )
  
  if (is.null(cells)) {
    cells <- unique(cell_meta$celltype)
  } else {
    cells <- unique(as.character(cells))
  }
  
  # 3. Count cells of each cell type
  cell_count <- cell_meta |>
    dplyr::count(
      dplyr::across(dplyr::all_of(c(group_vars, "celltype"))),
      name = "n_cells"
    )
  
  # 4. Fill missing cell types and calculate proportions
  result <- tidyr::crossing(group_total, celltype = cells) |>
    dplyr::left_join(cell_count, by = c(group_vars, "celltype")) |>
    dplyr::mutate(
      n_cells = tidyr::replace_na(.data$n_cells, 0L),
      percent = .data$n_cells / .data$n_total * 100
    )
  
  result
}


#### scrna_compare_key_cells 20261104 ####

# 两个分组的细胞类型组成是否不同？
# 比较不同分组间的细胞类型组成差异
#
# summary_df : scrna_summarise_key_cells() 的输出结果
# compare_var: 需要比较的分组变量
# group_vars : 分层变量，可指定多个；NULL 表示不分层
#
# 使用 two-sided Fisher's exact test 比较细胞比例。
# 自动对各分层内的组别进行两两比较。
#
# 输出：
#   group1/group2 : 比较的两个组
#   n_total1/2    : 两组的总细胞数
#   n_cells1/2    : 两组中目标细胞类型的数量
#   percent1/2    : 两组中目标细胞类型的比例 (%)
#   foldchange    : percent2 / percent1
#   log2foldchange: log2(foldchange)
#   diff_percent  : percent2 - percent1，单位为百分点
#   pval          : Fisher 检验 P 值
#   padj          : BH 校正后的 P 值
#
# 每个分层、每个组间比较内，跨 celltype 进行 BH 校正。
# 以细胞数量为基础，未考虑生物学重复，主要用于探索性分析。

#' @title Compare Cell-Type Composition Between Groups
#' @description Compare cell-type proportions using pairwise Fisher's
#'   exact tests, with fold changes and BH-adjusted P-values.
#' @param summary_df A data frame returned by
#'   `scrna_summarise_key_cells()`.
#' @param compare_var Column defining comparison groups.
#' @param group_vars Optional columns used for stratification.
#' @return A tibble containing cell-type proportions, fold changes,
#'   percentage differences, Fisher P-values, and adjusted P-values.
#' @export

scrna_compare_key_cells <- function(
  summary_df, compare_var, group_vars = NULL
) {
  # 1. Prepare data
  required_cols <- c(
    compare_var, group_vars, "celltype", "n_cells", "n_total", "percent"
  )
  
  .check_columns(summary_df, required_cols, object = "summary_df")
  
  if (compare_var %in% group_vars) {
    stop("compare_var cannot be included in group_vars.")
  }
  
  # 2. Pairwise comparisons within each cell type and stratum
  result <- summary_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(group_vars, "celltype")))) |>
    dplyr::group_modify(~ {
      df <- .x
      groups <- unique(as.character(df[[compare_var]]))
      
      if (length(groups) < 2L) {
        return(tibble::tibble())
      }
      
      purrr::map_dfr(utils::combn(groups, 2, simplify = FALSE), \(pair) {
        a <- df[as.character(df[[compare_var]]) == pair[1], ]
        b <- df[as.character(df[[compare_var]]) == pair[2], ]
        
        if (nrow(a) != 1L || nrow(b) != 1L) {
          stop("Duplicate groups detected. Check group_vars.")
        }

        # 2.1 Fisher's exact test
        tab <- matrix(
          c(
            a$n_cells, a$n_total - a$n_cells,
            b$n_cells, b$n_total - b$n_cells
          ),
          nrow = 2,
          dimnames = list(
            cell = c("target", "other"),
            group = pair
          )
        )
        
        pval <- stats::fisher.test(tab)$p.value
          
        ## Fold Change: 两个组别之间比例的比值，也称 Risk Ratio，
        ##   计算公式为 (c/n_total2)/(a/n_total1)
        ##   Fold Change: group2 / group1
        ##   diff_percent: group2 - group1，单位为百分点
        ## Odds Ratio: 两个组别之间的比值比，
        ##   计算公式为 (a/b)/(c/d) = (a*d)/(b*c)
        foldchange <- if (a$percent > 0) b$percent / a$percent else NA_real_
        
        tibble::tibble(
          group1 = pair[1], group2 = pair[2],
          n_total1 = a$n_total, n_total2 = b$n_total,
          n_cells1 = a$n_cells, n_cells2 = b$n_cells,
          percent1 = a$percent, percent2 = b$percent,
          foldchange = foldchange, log2foldchange = log2(foldchange),
          diff_percent = b$percent - a$percent,
          pval = pval
        )
      })
    }) |>
    dplyr::ungroup()
  
  if (nrow(result) == 0L) {
    return(result)
  }
  
  # 3. BH correction within each comparison and stratum
  result |>
    dplyr::group_by(
      dplyr::across(dplyr::all_of(c(group_vars, "group1", "group2")))
    ) |>
    dplyr::mutate(
      padj = p.adjust(pval, method = "BH"),
      method = "two-sided Fisher's exact test"
    ) |>
    dplyr::ungroup()
}


#### scrna_marker_db_build (deprecate) ####

#' Build a local CellMarker reference database
#'
#' Build a named-list reference database from a CellMarker-style table and save
#' it as an RDS file. The input is filtered to the requested organism and tissue
#' after names are normalized to lower snake case.
#'
#'
#' @param data A data frame containing `species`, `tissue_class`, `cell_name`,
#'   `marker`, `Symbol`, and `GeneID` columns.
#' @param tissue Tissue name used to filter the input and name the RDS file.
#' @param org Organism name used to filter the input and name the RDS file.
#' @param database Directory in which the database file is saved.
#'
#' @return Invisibly returns the path of the saved RDS file.
#' @export
scrna_marker_db_build <- function(
  data, tissue = "intestine", org = "mouse",
  database = .mengr_db_file("CellMarker-2.0", "cell_marker_rds")
) {
  required_cols <- c(
    "species", "tissue_class", "cell_name", "marker", "Symbol", "GeneID"
  )
  data_df <- .as_df(data)
  .check_columns(data_df, required_cols, "data")

  normalize_name <- function(x) {
    x |>
      as.character() |>
      stringr::str_to_lower() |>
      stringr::str_replace_all("[^[:alnum:]]+", "_") |>
      stringr::str_replace_all("^_|_$", "")
  }

  tissue <- normalize_name(tissue)
  org <- normalize_name(org)

  # 1. 统一分类名称，并只保留目标物种和组织
  data_df <- data_df |>
    dplyr::transmute(
      species = normalize_name(.data$species),
      tissue_class = normalize_name(.data$tissue_class),
      cell_name = normalize_name(.data$cell_name),
      marker = as.character(.data$marker),
      symbol = as.character(.data$Symbol),
      gene_id = as.character(.data$GeneID)
    ) |>
    dplyr::filter(.data$species == org, .data$tissue_class == tissue) |>
    dplyr::distinct()

  if (nrow(data_df) == 0) {
    stop('No records match org = "', org, '" and tissue = "', tissue, '".')
  }

  # 2. 以 species|tissue|cell 为名称，分别保存三种基因标识
  key_vec <- paste(
    data_df$species, data_df$tissue_class, data_df$cell_name,
    sep = "|"
  )
  split_df <- split(data_df, key_vec)
  clean_values <- function(x) unique(x[!is.na(x) & nzchar(x)])

  database_list <- list(
    marker = lapply(split_df, \(x) clean_values(x$marker)),
    symbol = lapply(split_df, \(x) clean_values(x$symbol)),
    gene_id = lapply(split_df, \(x) clean_values(x$gene_id))
  )
  database_list <- lapply(database_list, \(x) x[lengths(x) > 0])

  # 3. 创建目录并写出数据库
  if (!dir.exists(database)) {
    dir.create(database, recursive = TRUE, showWarnings = FALSE)
  }
  database_file <- file.path(database, paste0(org, ".", tissue, ".rds"))
  saveRDS(database_list, database_file)
  invisible(database_file)
}

#### scrna_marker_match (deprecate) ####

#' Match marker genes against a local CellMarker database
#'
#' Compare an input marker vector with every cell-type gene set in a database
#' created by `scrna_marker_db_build()`. Results include overlap counts, inpu
#' coverage, reference coverage, and matched genes.
#'
#'
#' @param markers Character vector of input marker genes.
#' @param tissue Tissue name used in the database file name.
#' @param org Organism name used in the database file name.
#' @param gene_type Gene identifier type: `"symbol"`, `"marker"`, or
#'   `"gene_id"`.
#' @param database Directory containing CellMarker RDS files.
#'
#' @return A data frame sorted by decreasing input-marker coverage.
#' @export
scrna_marker_match <- function(
  markers, tissue = "intestine", org = "mouse",
  gene_type = c("symbol", "marker", "gene_id"),
  database = .mengr_db_file("CellMarker-2.0", "cell_marker_rds")
) {
  gene_type <- match.arg(gene_type)
  markers <- unique(as.character(markers))
  markers <- markers[!is.na(markers) & nzchar(markers)]
  if (length(markers) == 0) stop("markers should contain at least one gene.")

  database_file <- file.path(database, paste0(org, ".", tissue, ".rds"))
  if (!file.exists(database_file)) {
    stop("CellMarker database file not found: ", database_file)
  }

  database_list <- readRDS(database_file)
  if (!gene_type %in% names(database_list)) {
    stop("gene_type is not available in the database: ", gene_type)
  }
  reference_list <- database_list[[gene_type]]

  # 逐个参考基因集计算交集及双向覆盖率
  result_df <- purrr::imap_dfr(reference_list, \(reference_vec, item) {
    matched_vec <- intersect(markers, reference_vec)
    item_vec <- strsplit(item, "\\|")[[1]]
    data.frame(
      item = item,
      species = item_vec[1],
      tissue = item_vec[2],
      cell = paste(item_vec[-c(1, 2)], collapse = "|"),
      input_n = length(markers),
      reference_n = length(reference_vec),
      matched_n = length(matched_vec),
      input_coverage = length(matched_vec) / length(markers) * 100,
      reference_coverage = length(matched_vec) / length(reference_vec) * 100,
      matched_genes = paste(matched_vec, collapse = ","),
      check.names = FALSE
    )
  })

  result_df |>
    dplyr::arrange(
      dplyr::desc(.data$input_coverage),
      dplyr::desc(.data$matched_n)
    )
}

#### scrna_reduction_plot 20261104 ####

# 绘制 Seurat 对象的降维散点图
#
# seurat         : Seurat 对象
# reduction      : 降维方法，默认 "umap"
# percent        : 绘图细胞抽样比例，范围 (0, 1]
# seed           : 随机抽样和标签布局的随机种子
# stratified     : 是否按细胞分组进行分层抽样
# group_col      : metadata 分组列；NULL 或 "ident" 使用当前 Idents
# min_cells      : 分层抽样时每组至少保留的细胞数
# pt_size        : 散点大小
# alpha          : 散点透明度
# label          : 是否显示细胞群标签
# repel          : 是否使用 ggrepel 避免标签重叠
# raster         : 是否使用栅格化散点
# raster_dpi     : 栅格化分辨率
# title          : 绘图标题
# aspect_ratio   : 绘图面板的高宽比
# legend_position: 图例位置
#
# 支持全局抽样和分层抽样，减少大规模单细胞数据的绘图开销。
# 分层抽样时，小于 min_cells 的组全部保留，其余组至少保留 min_cells。
# 细胞群标签坐标始终由全部细胞计算，不受抽样比例影响。
#
# 返回 ggplot 对象，并在属性中保存完整和抽样后的绘图数据。
# 注意：分层抽样会提高稀有细胞群在图中的相对占比。

#' @title Plot Seurat Dimensional Reduction
#' @description Visualize the first two dimensions of a Seurat reduction,
#'   with optional global or stratified cell subsampling, group labels,
#'   and rasterized points.
#' @param seurat A Seurat object containing dimensional reductions.
#' @param reduction Name of the dimensional reduction.
#' @param percent Fraction of cells to plot, in the interval (0, 1].
#' @param seed Integer random seed used for sampling and label placement.
#' @param stratified Whether to sample cells independently within groups.
#' @param group_col Metadata column used for grouping. NULL or "ident"
#'   uses the active Seurat identities.
#' @param min_cells Minimum number of cells retained per group during
#'   stratified sampling. Smaller groups are retained in full.
#' @param pt_size Point size.
#' @param alpha Point opacity.
#' @param label Whether to display cell-group labels.
#' @param repel Whether to use `ggrepel::geom_text_repel()`.
#' @param raster Whether to rasterize points using `ggrastr`.
#' @param raster_dpi Resolution of the rasterized point layer.
#' @param title Optional plot title.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object with `plot_df` and `sample_df` attributes
#'   containing the complete and sampled plotting data.
#' @export

scrna_reduction_plot <- function(
  seurat, reduction = "umap", percent = 0.05, seed = 2026,
  stratified = FALSE, group_col = NULL, min_cells = 100,
  pt_size = 0.005, alpha = 0.7, label = TRUE, repel = TRUE,
  raster = FALSE, raster_dpi = 300, title = NULL
) {
  # 1. Check inputs
  if (!inherits(seurat, "Seurat")) {
    stop("seurat must be a Seurat object.")
  }
  
  if (length(reduction) != 1L || is.na(reduction) || !nzchar(reduction)) {
    stop("reduction must be one non-empty name.")
  }
  
  if (!reduction %in% names(seurat@reductions)) {
    stop("reduction '", reduction, "' not found in Seurat object.")
  }

  if (!is.null(group_col) && group_col != "ident" &&
      !group_col %in% colnames(seurat[[]])) {
    stop("group_col '", group_col, "' not found in Seurat metadata.")
  }
  
  if (length(percent) != 1L || !is.finite(percent) ||
      percent <= 0 || percent > 1) {
    stop("percent must be in range (0, 1].")
  }
  
  if (length(min_cells) != 1L || !is.finite(min_cells) ||
      min_cells < 1 || min_cells %% 1 != 0) {
    stop("min_cells must be a positive integer.")
  }
  
  if (length(alpha) != 1L || !is.finite(alpha) ||
      alpha < 0 || alpha > 1) {
    stop("alpha must be between 0 and 1.")
  }
  
  if (length(pt_size) != 1L || !is.finite(pt_size) || pt_size <= 0) {
    stop("pt_size must be a positive number.")
  }
  
  if (raster && !requireNamespace("ggrastr", quietly = TRUE)) {
    stop("raster = TRUE requires the ggrastr package.")
  }
  
  # 2. Extract reduction embeddings and cell groups
  embedding_mat <- SeuratObject::Embeddings(seurat[[reduction]])
  
  if (ncol(embedding_mat) < 2L) {
    stop("The selected reduction must contain at least two dimensions.")
  }
  
  cell_vec <- rownames(embedding_mat)
  
  if (is.null(group_col) || group_col == "ident") {
    group_vec <- SeuratObject::Idents(seurat)[cell_vec]
    group_title <- "ident"
  } else {
    group_vec <- seurat[[]][cell_vec, group_col, drop = TRUE]
    group_title <- group_col
  }
  
  plot_df <- data.frame(
    x = embedding_mat[, 1],
    y = embedding_mat[, 2],
    group = group_vec,
    cell = cell_vec,
    check.names = FALSE
  )

  # 默认使用前两个维度
  plot_df <- data.frame(
    x = embedding_mat[, 1],
    y = embedding_mat[, 2],
    group = group_vec,
    cell = cell_vec,
    check.names = FALSE
  )

  # 3. Subsample cells
  if (percent < 1) {
    set.seed(seed)
    
    if (stratified) {
      ## 分层抽样：小于 min_cells 的组全部保留；其他组至少抽取 min_cells 个细胞
      sample_df <- plot_df |>
        dplyr::group_by(group, .drop = TRUE) |>
        dplyr::group_modify(~ {
          n_total <- nrow(.x)
          n_sample <- min(n_total, max(min_cells, round(n_total * percent)))
          sample_index <- sample.int(n_total, n_sample, replace = FALSE)
          .x[sample_index, , drop = FALSE]
        }) |>
        dplyr::ungroup()
    } else {
      # 全局随机抽样
      n_total <- nrow(plot_df)
      n_sample <- max(1L, round(n_total * percent))
      sample_index <- sample.int(n_total, n_sample, replace = FALSE)
      sample_df <- plot_df[sample_index, , drop = FALSE]
    }
  } else {
    sample_df <- plot_df
  }

  # 4. Plot dimensional reduction
  p <- ggplot2::ggplot(
    sample_df, ggplot2::aes(x = .data$x, y = .data$y, color = .data$group)
  )
  
  if (raster) {
    p <- p + ggrastr::geom_point_rast(
      size = pt_size, alpha = alpha, raster.dpi = raster_dpi
    )
  } else {
    p <- p + ggplot2::geom_point(
      size = pt_size, alpha = alpha
    )
  }
  
  p <- p +
    ggplot2::labs(
      x = colnames(embedding_mat)[1], y = colnames(embedding_mat)[2],
      color = group_title, title = title
    ) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      axis.ticks = ggplot2::element_line(linewidth = 0.5, color = "black"),
      axis.ticks.length = grid::unit(2, "mm"), 
      axis.line = ggplot2::element_line(linewidth = 0.5, color = "black"),
      axis.text = ggplot2::element_text(color = "black"),
      ...
    ) +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        nrow = 12, byrow = FALSE, override.aes = list(size = 2, alpha = 1)
      )
    )

  # 5. Add cell-group labels
  if (label) {
    # 使用全部细胞计算各组的中位数坐标
    label_df <- plot_df |>
      dplyr::filter(!is.na(.data$group)) |>
      dplyr::group_by(.data$group) |>
      dplyr::summarise(
        x = stats::median(.data$x), y = stats::median(.data$y),
        .groups = "drop"
      )

    if (repel) {
      p <- p + ggrepel::geom_text_repel(
        data = label_df,
        ggplot2::aes(x = .data$x, y = .data$y, label = .data$group),
        inherit.aes = FALSE, size = 3.5, color = "black", max.overlaps = Inf,
        seed = seed
      )
    } else {
      p <- p + ggplot2::geom_text(
        data = label_df, 
        ggplot2::aes(x = .data$x, y = .data$y, label = .data$group),
        inherit.aes = FALSE, size = 3.5, color = "black"
      )
    }
  }

  # 6. Return plot and plotting data
  attr(p, "plot_df") <- plot_df
  attr(p, "sample_df") <- sample_df
  
  p
}

#### scrna_seurat_subsample 20261104 ####
 
# 对 Seurat 对象进行随机细胞抽样
#
# seurat    : Seurat 对象
# percent   : 保留细胞比例，范围 (0, 1]
# seed      : 随机抽样种子
# stratified: 是否按照细胞分组进行分层抽样
# group_col : metadata 分组列；NULL 或 "ident" 使用当前 Idents
# min_cells : 分层抽样时每组至少保留的细胞数
# verbose   : 是否输出抽样前后的细胞数量
#
# 支持全局随机抽样和分层随机抽样。
# 分层抽样时，小于 min_cells 的组全部保留，
# 其余组至少保留 min_cells 个细胞。
# 抽样后的细胞按照原始 Seurat 对象中的顺序排列。
#
# 注意：分层抽样可能改变不同细胞类型的相对比例。

#' @title Subsample Cells from a Seurat Object
#' @description Randomly subsample cells globally or independently within
#'   cell groups. Selected cells are restored to their original order.
#' @param seurat A Seurat object.
#' @param percent Fraction of cells to retain, in the interval (0, 1].
#' @param seed Integer random seed used for sampling.
#' @param stratified Whether to sample independently within groups.
#' @param group_col Metadata column used for stratification. NULL or
#'   "ident" uses the active Seurat identities.
#' @param min_cells Minimum number of cells retained per group during
#'   stratified sampling. Smaller groups are retained in full.
#' @param verbose Whether to report original and retained cell counts.
#' @return A Seurat object containing the selected cells. When
#'   percent = 1, the original object is returned unchanged.
#' @export

scrna_seurat_subsample <- function(
    seurat, percent = 0.05, seed = 2026, stratified = FALSE,
    group_col = NULL, min_cells = 100, verbose = TRUE
) {
  # 1. Check inputs
  if (!inherits(seurat, "Seurat")) {
    stop("seurat must be a Seurat object.")
  }
  
  if (length(percent) != 1L || !is.finite(percent) || 
      percent <= 0 || percent > 1) {
    stop("percent must be in range (0, 1].")
  }
  
  if (length(min_cells) != 1L || !is.finite(min_cells) ||
      min_cells < 1 || min_cells %% 1 != 0) {
    stop("min_cells must be a positive integer.")
  }
  
  if (stratified && !is.null(group_col) && group_col != "ident" &&
      !group_col %in% colnames(seurat[[]])) {
    stop("group_col '", group_col, "' not found in Seurat metadata.")
  }

  # 2. Prepare cells
  if (percent == 1) return(seurat)
  
  cell_vec <- colnames(seurat)
  n_cell <- length(cell_vec)
  
  if (n_cell == 0L) {
    stop("seurat contains no cells.")
  }
  
  # 3. Random subsampling
  set.seed(seed)
  
  if (stratified) {
    
    # 默认使用当前 Idents，也可以指定 metadata 分组列
    if (is.null(group_col) || group_col == "ident") {
      group_vec <- as.character(SeuratObject::Idents(seurat)[cell_vec])
    } else {
      group_vec <- seurat[[]][cell_vec, group_col, drop = TRUE]
    }
  
    # 分层抽样：每组至少保留 min_cells 个细胞
    sample_df <- data.frame(
      cell = cell_vec, 
      group = group_vec,
      check.names = FALSE
    ) |>
      dplyr::group_by(group, .drop = TRUE) |>
      dplyr::group_modify(~ {
        n_total <- nrow(.x)
        n_sample <- min(n_total, max(min_cells, round(n_total * percent)))
        sample_index <- sample.int(n_total, n_sample, replace = FALSE)
        .x[sample_index, , drop = FALSE]
      }) |>
      dplyr::ungroup()
    
    sampled_cell_vec <- sample_df$cell

  } else {
    # 全局随机抽样
    n_sample <- max(1L, round(n_cell * percent))
    sample_index <- sample.int(n_cell, n_sample, replace = FALSE)
    sampled_cell_vec <- cell_vec[sample_index]
  }
  
  # 4. Restore original cell order
  sampled_cell_vec <- cell_vec[cell_vec %in% sampled_cell_vec]

  # 5. Subset Seurat object
  result_obj <- base::subset(seurat, cells = sampled_cell_vec)

  # 6. Report sampling results
  if (verbose) {
    message(
      "Original cells: ", format(n_cell, big.mark = ","),
      " | Retained cells: ", format(ncol(result_obj), big.mark = ","),
      " | Retained: ",
      scales::percent(ncol(result_obj) / n_cell, accuracy = 0.01)
    )
  }

  result_obj
}


#### scrna_summary_barplot 20261110 ####

# 绘制汇总统计数据的水平柱状图
#
# summary_df: 汇总统计数据
# x         : 一个或多个数值型统计指标列
# y         : 用于 Y 轴分类的字符型列
# fill      : 用于填充颜色的分类列；默认与 y 相同
# y_color   : 自定义填充颜色；NULL 使用 pal_rain()
# facet     : 是否按照统计指标分面；默认多个 x 时分面
# ...       : 传递给 ggplot2::theme() 的其他参数
#
# 根据第一个统计指标对 y 进行降序排列。
# 多个统计指标转换为长格式，并可按照 statistic 横向分面。
# 各分面使用独立的 X 轴范围。
#
# 返回 ggplot 对象。

#' @title Plot Summary Statistics as Horizontal Barplots
#' @description Plot one or more numeric summary statistics as horizontal
#'   barplots, with optional faceting by statistic.
#' @param summary_df A data frame containing summary statistics.
#' @param x Character vector of numeric columns to plot.
#' @param y Character column used for the y-axis categories.
#' @param fill Column used for fill colors. Defaults to `y`.
#' @param y_color Optional named color vector for fill categories.
#'   NULL uses `pal_rain()`.
#' @param facet Whether to facet by statistic. Any non-NULL value
#'   enables faceting. By default, faceting is enabled when multiple
#'   statistics are supplied.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object.
#' @export

scrna_summary_barplot <- function(
  summary_df, x, y, fill = y, y_color = NULL,
  facet = if (length(x) > 1) x else NULL, ...
) {
  
  # 1. Check inputs
  .check_columns(
    summary_df, unique(c(x, y, fill)), object = "summary_df"
  )
  
  if (!is.character(summary_df[[y]])) {
    stop("y must be a character column.")
  }
  
  if (length(x) == 0L || !all(vapply(summary_df[x], is.numeric, logical(1)))) {
    stop("x must contain numeric columns.")
  }
  
  # 2. Prepare plotting data
  y_levels <- summary_df |>
    dplyr::arrange(dplyr::desc(.data[[x[1]]])) |>
    dplyr::pull(dplyr::all_of(y)) |>
    unique()
  
  plot_df <- summary_df |>
    dplyr::select(dplyr::all_of(unique(c(y, fill, x)))) |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(x),
      names_to = "statistic",
      values_to = "value"
    ) |>
    dplyr::mutate(
      !!y := factor(.data[[y]], levels = rev(y_levels)),
      statistic = factor(.data$statistic, levels = x)
    )
  
  # 3. Prepare fill colors
  fill_levels <- unique(as.character(summary_df[[fill]]))
  y_color <- .resolve_group_colors(fill_levels, y_color)
  
  # 4. Plot summary statistics
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(x = .data$value, y = .data[[y]], fill = .data[[fill]])
  ) +
    ggplot2::geom_col(width = 0.7, color = "black", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = y_color) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0))) +
    ggpubr::theme_pubr() +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme(
      legend.position = "none",
      axis.ticks.length = grid::unit(0.2, "cm"),
      strip.background = ggplot2::element_rect(fill = "white", color = NA),
      strip.text = ggplot2::element_text(size = 12, color = "black"),
      ...
    )
  
  # 5. Facet by statistic
  if (!is.null(facet)) {
    p <- p +
      ggplot2::facet_grid(
        cols = ggplot2::vars(statistic),
        scales = "free_x"
      )
  }
  
  return(p)
}


#### scrna_cell_composition_plot 20261104 ####

# 绘制 Seurat 对象中不同分组的细胞类型组成
#
# seurat    : Seurat 对象
# x         : metadata 中用于 X 轴分组的列名
# fill      : metadata 中用于区分细胞类型的列名
#             NULL 使用当前 Seurat Idents
# fill_level: 指定细胞类型的显示顺序
# fill_color: 自定义细胞类型颜色；NULL 使用默认颜色
# ...       : 传递给 ggplot2::theme() 的其他参数
#
# 统计各分组中不同细胞类型的数量和百分比。
# 使用堆叠柱状图展示细胞组成，每个分组的比例总和为 100%。
# 默认保留细胞类型已有的 factor levels。
#
# 返回 ggplot 对象。

#' @title Plot Cell-Type Composition in Seurat
#' @description Calculate and visualize cell-type proportions across
#'   groups using stacked barplots.
#' @param seurat A Seurat object.
#' @param x Metadata column used for grouping on the x-axis.
#' @param fill Optional metadata column defining cell types.
#'   NULL uses the active Seurat identities.
#' @param fill_level Optional order of cell types.
#'   NULL uses the existing factor levels or observed order.
#' @param fill_color Optional named color vector for cell types.
#'   NULL uses a default hue palette.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object displaying cell-type composition.
#' @export

scrna_cell_composition_plot <- function(
    seurat, x, fill = NULL, fill_level = NULL,
    fill_color = NULL, ...
) {
  
  # 1. Prepare cell metadata
  cell_meta <- seurat[[]]
  
  .check_columns(cell_meta, c(x, fill), object = "Seurat metadata")
  
  celltype <- if (is.null(fill)) {
    SeuratObject::Idents(seurat)[rownames(cell_meta)]
  } else {
    cell_meta[[fill]]
  }
  
  # 2. Calculate cell-type proportions
  plot_df <- cell_meta |>
    dplyr::mutate(
      group = .data[[x]],
      celltype = as.character(celltype)
    ) |>
    dplyr::count(.data$group, .data$celltype, name = "value") |>
    dplyr::group_by(.data$group) |>
    dplyr::mutate(
      percent = .data$value / sum(.data$value) * 100
    ) |>
    dplyr::ungroup()
  
  # 3. Prepare cell-type order
  if (is.null(fill_level)) {
    fill_level <- if (is.factor(celltype)) {
      levels(droplevels(celltype))
    } else {
      unique(plot_df$celltype)
    }
  }
  
  plot_df$celltype <- factor(
    plot_df$celltype, levels = fill_level
  )
  
  # 4. Prepare cell-type colors
  fill_color <- .resolve_group_colors(fill_level, fill_color)
  
  # 5. Plot cell-type composition
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data$group, y = .data$percent, fill = .data$celltype)
  ) +
    ggplot2::geom_col(width = 0.8, color = "black", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = fill_color) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.03)) +
    ggplot2::coord_cartesian(ylim = c(0, 100)) +
    ggpubr::theme_pubr() +
    ggplot2::labs(x = NULL, y = "Cell percentage (%)", fill = "Cell type") +
    ggplot2::theme(
      legend.position = "right",
      axis.ticks.length = grid::unit(0.2, "cm"),
      legend.key.spacing.y = grid::unit(0.1, "cm"),
      ...
    )
  
  p
}


#### scrna_nebulosa_plot 20261120 ####

# 基于 Nebulosa 绘制基因表达加权核密度降维图
#
# seurat   : Seurat 对象
# genes    : 需要绘制的基因名称
# reduction: 降维方法，默认 "umap"
# method   : 核密度估计方法，"wkde" 或 "ks"
# adjust   : 核密度带宽调整系数，仅适用于 "wkde"
# layer    : 用于计算加权核密度的表达数据层
# size     : 散点大小
# alpha    : 散点透明度
# ncol     : 分面图的列数；NULL 自动排列
# ...      : 传递给 ggplot2::theme() 的其他参数
#
# 根据指定基因的表达量计算二维加权核密度。
# 每个基因分别计算密度，并将高密度细胞绘制在上层。
# 不存在的基因自动跳过，全部未检出时密度设为 0。
# 返回按基因分面的 ggplot 对象。

#' @title Plot Gene-Weighted Density Using Nebulosa
#' @description Visualize gene-weighted kernel density estimates across
#'   the first two dimensions of a Seurat reduction using Nebulosa.
#' @param seurat A Seurat object containing expression data and reductions.
#' @param genes Character vector of genes to visualize.
#' @param reduction Name of the dimensional reduction.
#' @param method Kernel density estimation method: "wkde" or "ks".
#' @param adjust Bandwidth adjustment factor for the "wkde" method.
#' @param layer Expression data layer used for density estimation.
#' @param size Point size.
#' @param alpha Point opacity.
#' @param ncol Number of facet columns. NULL uses automatic arrangement.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object containing faceted gene-weighted density plots.
#' @export

scrna_nebulosa_plot <- function(
    seurat, genes, reduction = "umap", method = c("wkde", "ks"), 
    adjust = 1, layer = "data", size = 0.2, alpha = 0.9, 
    ncol = NULL, ...
) {
  # 1. Prepare reduction coordinates and gene expression
  method <- match.arg(method)
  
  genes <- intersect(genes, rownames(seurat))
  if (length(genes) == 0L) {
    stop("No matching genes found in the Seurat object.")
  }
  
  coords <- SeuratObject::Embeddings(seurat[[reduction]])[, 1:2, drop = FALSE]
  
  expr <- SeuratObject::FetchData(
    seurat, vars = genes, cells = rownames(coords), layer = layer
  )
  
  coords <- coords[rownames(expr), , drop = FALSE]
  
  # 2. Calculate gene-weighted kernel density
  df <- dplyr::bind_rows(lapply(genes, \(gene) {
    # 当前基因在各细胞中的表达量作为核密度权重
    w <- expr[[gene]]
    
    # Nebulosa 计算加权核密度，并映射回每个细胞
    # 全部表达为零时，不执行核密度估计
    density <- if (sum(w, na.rm = TRUE) > 0) {
      Nebulosa:::calculate_density(
        w = w, x = coords, method = method,
        adjust = adjust, map = TRUE
      )
    } else {
      rep(0, length(w))
    }
    
    data.frame(
      x = coords[, 1],
      y = coords[, 2],
      gene = gene,
      expr = w,
      density = density
    )
  }))
  
  # 保留输入基因顺序，并使高密度细胞最后绘制
  df$gene <- factor(df$gene, levels = genes)
  df <- df[order(df$gene, df$density), ]
  
  # 3. Plot gene-weighted density
  ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point(
      ggplot2::aes(color = .data$density), size = size, alpha = alpha
    ) +
    ggplot2::facet_wrap(~gene, ncol = ncol) +
    ggplot2::scale_color_viridis_c(
      option = "turbo", begin = 0.02, name = "Density"
    ) +
    ggplot2::labs(
      x = colnames(coords)[1],
      y = colnames(coords)[2]
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      aspect.ratio = 1,
      axis.text = ggplot2::element_text(size = 12, color = "black"),
      axis.title = ggplot2::element_text(size = 12, color = "black"),
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(linewidth = 0.4, color = "black"),
      axis.ticks.length = grid::unit(1.8, "mm"),
      panel.border = ggplot2::element_rect(
        fill = NA, color = "black", linewidth = 0.4
      ),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        size = 13, hjust = 0.5, face = "bold.italic"
      ),
      legend.position = "right", 
      legend.key.height = grid::unit(0.45, "cm"),
      legend.key.width = grid::unit(0.45, "cm"),
      plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
      ...
    )
}


#### cellchat_run 20261104 ####

# 基于 Seurat 对象进行 CellChat 细胞间通讯分析
#
# seurat         : Seurat 对象
# sample_name    : 数据集或样本名称
# celltype_col   : 细胞类型所在的 metadata 列名
# species        : "mouse" 或 "human"
# min_cells      : 参与通讯分析的细胞群最小细胞数
# population_size: 是否根据细胞群大小调整通讯概率
#
# 使用 RNA assay 的 log-normalized 表达矩阵。
# Seurat v5 多 layer 数据先合并；若缺少 data layer，则进行 LogNormalize。
# 通讯概率使用 truncatedMean，trim = 0.1。
#
# 主要流程：
#   1. 准备表达矩阵和细胞 metadata
#   2. 创建 CellChat 对象并选择物种数据库
#   3. 识别高表达基因及配体-受体相互作用
#   4. 计算通讯概率并过滤细胞数量不足的通讯
#   5. 汇总信号通路网络并计算 sender/receiver centrality
#
# 返回完成分析的 CellChat 对象。

#' @title Run CellChat Analysis from a Seurat Object
#' @description Perform cell-cell communication analysis using CellChat,
#'   including ligand-receptor inference, pathway aggregation, and
#'   sender/receiver centrality calculation.
#' @param seurat A Seurat object containing RNA expression data.
#' @param sample_name A sample or dataset label stored in CellChat metadata.
#' @param celltype_col Metadata column containing cell-type labels.
#' @param species Species database: "mouse" or "human".
#' @param min_cells Minimum number of cells required for communication
#'   filtering.
#' @param population_size Whether to account for cell population sizes
#'   when calculating communication probabilities.
#' @return A processed CellChat object.
#' @export

cellchat_run <- function(
  seurat, sample_name, celltype_col = "celltype", species = c("mouse", "human"),
  min_cells = 10, population_size = FALSE
) {
  species <- match.arg(species)
  
  # 1. Prepare RNA assay
  SeuratObject::DefaultAssay(seurat) <- "RNA"
  seurat <- SeuratObject::JoinLayers(seurat, assay = "RNA")
  
  # 如果缺少标准化 data layer，则进行 LogNormalize
  if (!"data" %in% SeuratObject::Layers(seurat[["RNA"]])) {
    seurat <- Seurat::NormalizeData(
      seurat, assay = "RNA", normalization.method = "LogNormalize",
      scale.factor = 10000, verbose = FALSE
    )
  }
  
  # 2. Extract log-normalized expression matrix
  expr <- SeuratObject::GetAssayData(
    seurat, assay = "RNA", layer = "data"
  )
  
  # 3. Prepare cell metadata
  cell_meta <- seurat[[]][colnames(expr), , drop = FALSE]
  
  .check_columns(cell_meta, celltype_col, object = "Seurat metadata")
  
  cell_meta$labels <- factor(cell_meta[[celltype_col]])
  cell_meta$samples <- factor(sample_name)
  
  # 删除没有细胞类型注释的细胞
  keep <- !is.na(cell_meta$labels) & nzchar(as.character(cell_meta$labels))
  
  if (!any(keep)) {
    stop("No cells have valid cell-type labels.")
  }
  
  expr <- expr[, keep, drop = FALSE]
  cell_meta <- cell_meta[keep, , drop = FALSE]
  cell_meta$labels <- droplevels(cell_meta$labels)
  
  # 4. Create CellChat object
  cellchat <- CellChat::createCellChat(
    object = expr, meta = cell_meta, group.by = "labels"
  )
  
  # 5. Select ligand-receptor database
  cellchat@DB <- if (species == "mouse") {
    CellChat::CellChatDB.mouse
  } else {
    CellChat::CellChatDB.human
  }
  
  # 6. Identify overexpressed genes and interactions
  cellchat <- CellChat::subsetData(cellchat)
  cellchat <- CellChat::identifyOverExpressedGenes(cellchat)
  cellchat <- CellChat::identifyOverExpressedInteractions(cellchat)
  
  # 7. Compute communication probabilities
  cellchat <- CellChat::computeCommunProb(
    cellchat, type = "truncatedMean", trim = 0.1,
    population.size = population_size
  )
  
  # 8. Filter communications
  cellchat <- CellChat::filterCommunication(
    cellchat, min.cells = min_cells
  )
  
  # 9. Aggregate signaling pathways and networks
  cellchat <- CellChat::computeCommunProbPathway(cellchat)
  cellchat <- CellChat::aggregateNet(cellchat)
  
  # 10. Calculate sender/receiver centrality
  cellchat <- CellChat::netAnalysis_computeCentrality(
    cellchat, slot.name = "netP"
  )
  
  cellchat
}


#### cellchat_interaction_radar_plot 20261104 ####

# 绘制指定细胞类型的 CellChat interaction 雷达图
#
# cellchat       : 完成分析的 CellChat 对象
# cell           : 指定细胞类型
# type           : "count" 通讯数量，"weight" 通讯强度
# direction      : "outgoing" 发送通讯，"incoming" 接收通讯
# title          : 图形标题；NULL 自动生成
# color          : 雷达图颜色
# grid_min/max   : 雷达图刻度范围
# axis_label_size: 细胞类型标签大小
# grid_label_size: 网格刻度标签大小
# sort_value     : 是否按照通讯值降序排列
#
# CellChat 网络矩阵：行表示 sender，列表示 receiver。
# outgoing 提取指定细胞对应的行，incoming 提取对应的列。

#' @title Plot CellChat Interactions as a Radar Chart
#' @description Visualize outgoing or incoming interaction counts
#'   or strengths of a selected cell group.
#' @param cellchat A processed CellChat object.
#' @param cell Name of the selected cell group.
#' @param type Network value type: "count" or "weight".
#' @param direction Communication direction: "outgoing" or "incoming".
#' @param title Optional plot title.
#' @param color Line and point color.
#' @param grid_min Minimum radar-grid value.
#' @param grid_max Maximum radar-grid value. NULL uses the data maximum.
#' @param axis_label_size Size of cell-group labels.
#' @param grid_label_size Size of radar-grid labels.
#' @param sort_value Whether to sort interactions in decreasing order.
#' @param ... Additional arguments passed to `ggradar::ggradar()`.
#' @return A ggplot object returned by `ggradar::ggradar()`.
#' @export

cellchat_interaction_radar_plot <- function(
  cellchat, cell, type = c("count", "weight"), 
  direction = c("outgoing", "incoming"), 
  title = NULL, color = "#4DBBD5", grid_min = 0, grid_max = NULL,
  axis_label_size = 3, grid_label_size = 3, sort_value = TRUE, ...
) {
  type <- match.arg(type)
  direction <- match.arg(direction)
  
  # 1. Extract interaction network
  network_mat <- cellchat@net[[type]]
  
  if (is.null(network_mat)) {
    stop("CellChat network does not contain: ", type)
  }
  
  # 行为 sender，列为 receiver
  if (direction == "outgoing") {
    if (!cell %in% rownames(network_mat)) {
      stop("Unknown sender cell group: ", cell)
    }
    value <- network_mat[cell, ]
    cell_names <- colnames(network_mat)
  } else {
    if (!cell %in% colnames(network_mat)) {
      stop("Unknown receiver cell group: ", cell)
    }
    value <- network_mat[, cell]
    cell_names <- rownames(network_mat)
  }
  
  # 2. Prepare interaction data
  radar_data <- tibble::tibble(
    name = cell_names,
    value = as.numeric(value)
  )
  
  if (sort_value) {
    radar_data <- radar_data |>
      dplyr::arrange(dplyr::desc(.data$value))
  }
  
  radar_data <- radar_data |>
    tidyr::pivot_wider(
      names_from = name,
      values_from = value
    ) |>
    dplyr::mutate(group = type) |>
    dplyr::select(group, dplyr::everything()) |>
    data.frame(check.names = FALSE)
  
  # 3. Prepare title and grid limits
  if (is.null(title)) {
    metric <- if (type == "count") "interaction number" else "interaction strength"
    title <- paste0(cell, ": ", direction, " ", metric)
  }
  
  value_mat <- as.matrix(radar_data[, -1, drop = FALSE])
  
  if (is.null(grid_max)) {
    grid_max <- signif(max(value_mat, na.rm = TRUE) * 1.05, 2)
    
    if (!is.finite(grid_max) || grid_max <= grid_min) {
      grid_max <- grid_min + 1
    }
  }
  
  if (grid_max <= grid_min) {
    stop("grid_max should be larger than grid_min.")
  }
  
  grid_mid <- (grid_min + grid_max) / 2
  
  # 4. Plot radar chart
  ggradar::ggradar(
    radar_data,
    grid.min = grid_min, 
    grid.mid = grid_mid,
    grid.max = grid_max,
    values.radar = signif(c(grid_min, grid_mid, grid_max), 2),
    group.colours = color,
    group.line.width = 0.7,
    group.point.size = 2.2,
    background.circle.colour = "white",
    gridline.min.colour = "grey88",
    gridline.mid.colour = "grey82",
    gridline.max.colour = "grey70",
    grid.line.width = 0.4,
    axis.label.offset = 1.1,
    axis.line.colour = "grey82",
    axis.label.size = axis_label_size,
    grid.label.size = grid_label_size,
    legend.position = "none",
    ...
  ) +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold", size = 13, hjust = 0.5
      )
    )
}

