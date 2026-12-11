#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20251229, 20261205 ####

# 20251229: create script and add plot_gsea_barcode().
# 20260527: add plot_go_bar() and plot_go_circular_bar().
# 20260822: add run_limma_diff(), run_voom_diff(), and
#           run_deseq2_diff() for differential expression analysis.
# 20260916: standardize documentation and naming style.
# 20260923: clarify metadata argument names and remove Chinese
#           text from Roxygen documentation.
# 20261205: refine statistical threshold names, correct model fitting
#           and pairwise filtering, and unify enrichment plotting.


#### .check_diff_input 20261205 ####

# 整理差异分析的输入数据
#
# profile    : 行为 feature、列为 sample 的数值矩阵
# sample_meta: 样本信息表
# comparison : 两两比较列表
# sample_col : 样本 ID 列名
# group_col  : 样本分组列名
#
# comparison 中第一个组为 numerator，第二个组为 denominator。

.check_diff_input <- function(
  profile, sample_meta, comparison, sample_col, group_col
) {
  # 1. Align profile and metadata
  aligned <- .align_profile_meta(profile, sample_meta, sample_col)
  profile <- .check_profile(aligned$profile)
  meta <- aligned$sample_meta
  
  .check_columns(meta, group_col, object = "sample_meta")
  
  if (anyNA(meta[[group_col]])) {
    stop("Missing group values found in sample_meta.")
  }
  
  # 2. Prepare group factor
  group <- as.character(meta[[group_col]])
  group <- factor(group, levels = unique(group))
  
  # 3. Check comparisons
  if (!is.list(comparison) || length(comparison) == 0L || 
      !all(vapply(comparison, \(x) {
        length(x) == 2L &&
          all(x %in% levels(group)) &&
          length(unique(x)) == 2L
      }, logical(1)))) {
    stop("comparison must contain pairs of distinct existing groups.")
  }
  
  comparison <- lapply(comparison, as.character)
  
  # 4. Format output
  result <- list(
    profile = profile,
    meta = meta,
    group = group,
    comparison = comparison
  )
  
  return(result)
}


#### .tidy_diff_result 20261205 ####

# 统一差异分析结果的列名及差异方向
#
# data      : limma 或 DESeq2 的原始差异分析结果
# comparison: 当前两个比较组
# method    : limma / deseq2
# fc_cut    : |log2FC| 阈值
# q_cut     : 校正 P 值阈值
#
# enriched 为富集组名称，未达到差异阈值时记为 none。

.tidy_diff_result <- function(
  data, comparison, method, fc_cut, q_cut
) {
  # 1. Prepare result table
  data <- data.frame(data, check.names = FALSE) |>
    tibble::rownames_to_column("name")
  
  # 2. Standardize result columns
  if (method == "limma") {
    data <- data |>
      dplyr::rename(
        log2FC = logFC,
        pval = P.Value,
        padj = adj.P.Val
      )
  } else {
    data <- data |>
      dplyr::rename(
        log2FC = log2FoldChange,
        pval = pvalue
      )
  }
  
  # 3. Determine enrichment direction
  data <- data |>
    dplyr::mutate(
      enriched = dplyr::case_when(
        log2FC >  fc_cut & padj < q_cut ~ comparison[1],
        log2FC < -fc_cut & padj < q_cut ~ comparison[2],
        TRUE ~ "none"
      )
    )
  
  return(data)
}


#### .summarise_diff_result 20261205 ####

# 汇总每个 comparison 的差异 feature 数量
#
# difference: 各 comparison 的差异分析结果列表
# comparison: 两两比较列表
#
# up  : comparison 中第一个组富集的 feature 数量
# down: comparison 中第二个组富集的 feature 数量
# none: 未达到差异判定条件的 feature 数量

.summarise_diff_result <- function(difference, comparison) {
  summary <- purrr::map2_dfr(difference, comparison, \(x, y) {
    data.frame(
      comparison = paste(y, collapse = "_vs_"),
      up   = sum(x$enriched == y[1]),
      down = sum(x$enriched == y[2]),
      none = sum(x$enriched == "none")
    )
  })
  
  return(summary)
}


#### .check_enrich_data 20261205 ####

# 整理 GO 富集分析绘图数据
#
# data           : GO enrichment 结果表
# term_col       : GO term 名称列
# group_col      : GO ontology 分类列
# value_col      : 绘图数值列
# sort_col       : top_n 筛选前的排序列
# top_n          : 每个 group 保留的 term 数量
# sort_decreasing: 是否按照 sort_col 降序排序
# group_level    : 分组筛选及展示顺序
# group_name     : 分组名称转换关系
# group_color    : 分组颜色向量
#
# sort_col 用于筛选 top_n，value_col 用于最终绘图排序。

.check_enrich_data <- function(
  data, term_col, group_col, value_col, sort_col, top_n, 
  sort_decreasing, group_level, group_name, group_color
) {
  # 1. Prepare enrichment data
  data <- data.frame(data, check.names = FALSE)
  
  .check_columns(
    data, c(term_col, group_col, value_col, sort_col), object = "data"
  )
  
  sort_value <- if (is.null(sort_col)) {
    seq_len(nrow(data))
  } else {
    as.numeric(as.character(data[[sort_col]]))
  }
  
  plot_df <- data.frame(
    term = as.character(data[[term_col]]),
    group = as.character(data[[group_col]]),
    value = as.numeric(as.character(data[[value_col]])),
    .sort = sort_value,
    check.names = FALSE
  ) |>
    dplyr::filter(!is.na(term), !is.na(group), is.finite(value))
  
  if (nrow(plot_df) == 0L) {
    stop("No valid enrichment terms remained for plotting.")
  }
  
  # 2. Rename GO ontology groups
  if (!is.null(group_name)) {
    plot_df$group <- dplyr::coalesce(
      unname(group_name[plot_df$group]), plot_df$group
    )
    
    if (!is.null(group_level)) {
      group_level <- as.character(group_level)
      group_level <- dplyr::coalesce(
        unname(group_name[group_level]), group_level
      )
    }
    
    if (!is.null(names(group_color))) {
      names(group_color) <- dplyr::coalesce(
        unname(group_name[names(group_color)]),
        names(group_color)
      )
    }
  }
  
  # 3. Prepare group levels
  if (is.null(group_level)) {
    group_level <- unique(plot_df$group)
  }
  
  group_level <- intersect(group_level, plot_df$group)
  
  if (length(group_level) == 0L) {
    stop("No valid group remained for plotting.")
  }
  
  plot_df <- plot_df |>
    dplyr::filter(group %in% group_level) |>
    dplyr::mutate(group = factor(group, levels = group_level))
  
  # 4. Retain top enrichment terms
  if (!is.null(top_n)) {
    if (isTRUE(sort_decreasing)) {
      plot_df <- dplyr::arrange(plot_df, group, dplyr::desc(.sort))
    } else {
      plot_df <- dplyr::arrange(plot_df, group, .sort)
    }
    
    plot_df <- plot_df |>
      dplyr::group_by(group) |>
      dplyr::slice_head(n = top_n) |>
      dplyr::ungroup()
  }
  
  if (nrow(plot_df) == 0L) {
    stop("No enrichment terms remained after selection.")
  }
  
  # 5. Arrange plotting data
  plot_df <- dplyr::arrange(plot_df, group, value)
  
  # 6. Resolve group colors
  group_color <- .resolve_group_colors(group_level, group_color)
  
  # 7. Format output
  result <- list(
    plot_df = plot_df,
    group_level = group_level,
    group_color = group_color
  )
  
  return(result)
}

#### run_limma_diff 20261205 ####

# 使用 limma 对连续型 profile 进行差异分析
#
# profile    : 行为 feature、列为 sample 的数值矩阵
# sample_meta: 样本信息表
# comparison : 两两比较列表
# sample_col : 样本 ID 列名
# group_col  : 样本分组列名
# fc_cut     : |log2FC| 阈值
# q_cut      : 校正 P 值阈值
#
# 适用于 log2(TPM + 1)、log2(FPKM + 1)、log2(CPM + 1)
# 以及其他适合线性模型分析的连续型数据。
#
# 不建议直接输入 RNA-seq raw count。
# comparison 中第一个组为 numerator，第二个组为 denominator。
# log2FC 表示输入 log2 尺度上的组间均值差。
# group 名称应符合 R 的合法变量命名规则。

#' @title Run Limma Differential Analysis
#' @description Perform differential analysis of continuous
#'   expression or abundance profiles using linear models
#'   and empirical Bayes moderation.
#' @param profile A feature-by-sample numeric matrix or data frame
#'   on an appropriate scale for linear modeling.
#' @param sample_meta A sample metadata table.
#' @param comparison A list of two-element vectors specifying
#'   numerator and denominator groups.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param fc_cut Absolute log2 fold-change threshold.
#' @param q_cut Adjusted P-value threshold.
#' @return A list containing difference and summary.
#' @export

run_limma_diff <- function(
  profile, sample_meta, comparison, sample_col = "sample",
  group_col = "group", fc_cut = 1, q_cut = .05
) {
  # 1. Prepare analysis input
  data <- .check_diff_input(
    profile, sample_meta, comparison, sample_col, group_col
  )
  
  profile <- data$profile
  group <- data$group
  comparison <- data$comparison
  
  # 2. Construct design and contrast matrices
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  
  comparison_name <- vapply(
    comparison, paste, character(1), collapse = "_vs_"
  )
  
  contrasts <- limma::makeContrasts(
    contrasts = vapply(
      comparison, paste, character(1), collapse = "-"
    ),
    levels = design
  )
  
  colnames(contrasts) <- comparison_name
  
  # 3. Fit linear models
  fit <- limma::lmFit(profile, design) |>
    limma::contrasts.fit(contrasts) |>
    limma::eBayes()
  
  # 4. Extract differential analysis results
  difference <- purrr::map2(comparison, comparison_name, \(x, coef) {
    limma::topTable(
      fit, coef = coef, adjust.method = "BH", number = Inf
    ) |>
      .tidy_diff_result(
        comparison = x, method = "limma",
        fc_cut = fc_cut, q_cut = q_cut
      )
  }) |>
    purrr::set_names(comparison_name)
  
  # 5. Summarise differential features
  summary <- .summarise_diff_result(difference, comparison)
  
  # 6. Format output
  result <- list(
    difference = difference,
    summary = summary
  )
  
  return(result)
}


#### run_voom_diff 20261205 ####

# 使用 voom 和 limma 对 sequencing count 数据进行差异分析
#
# profile    : 行为 feature、列为 sample 的 count 矩阵
# sample_meta: 样本信息表
# comparison : 两两比较列表
# sample_col : 样本 ID 列名
# group_col  : 样本分组列名
# method     : voomLmFit / voom
# fc_cut     : |log2FC| 阈值
# q_cut      : 校正 P 值阈值
# plot       : 是否绘制 mean-variance trend
#
# 使用 filterByExpr() 过滤低表达 feature。
# 使用 TMM normalization 计算 normalization factor。
# 使用 voom 建模 mean-variance relationship。
# logCPM 仅包含通过低表达过滤的 feature。
#
# comparison 中第一个组为 numerator，第二个组为 denominator。
# group 名称应符合 R 的合法变量命名规则。

#' @title Run Voom Differential Analysis
#' @description Perform differential analysis of sequencing count
#'   data using voom-based precision weights and limma linear models.
#' @inheritParams run_limma_diff
#' @param profile A feature-by-sample non-negative count matrix
#'   or data frame.
#' @param method Voom method: "voomLmFit" or "voom".
#' @param plot Whether to display the mean-variance trend.
#' @return A list containing difference, logCPM, and summary.
#' @export

run_voom_diff <- function(
  profile, sample_meta, comparison, sample_col = "sample",
  group_col = "group", method = c("voomLmFit", "voom"),
  fc_cut = 1, q_cut = .05, plot = FALSE
) {
  # 1. Prepare analysis input
  method <- match.arg(method)
  
  data <- .check_diff_input(
    profile, sample_meta, comparison, sample_col, group_col
  )
  
  profile <- data$profile
  group <- data$group
  comparison <- data$comparison
  
  if (any(!is.finite(profile)) || any(profile < 0)) {
    stop("profile must contain finite non-negative counts.")
  }
  
  # 2. Construct design and contrast matrices
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  
  comparison_name <- vapply(
    comparison, paste, character(1), collapse = "_vs_"
  )
  
  contrasts <- limma::makeContrasts(
    contrasts = vapply(
      comparison, paste, character(1), collapse = "-"
    ),
    levels = design
  )
  
  colnames(contrasts) <- comparison_name
  
  # 3. Filter and normalize counts
  DGE <- edgeR::DGEList(counts = profile, group = group)
  keep <- edgeR::filterByExpr(DGE, group = group)
  DGE <- DGE[keep, , keep.lib.sizes = FALSE]
  DGE <- edgeR::calcNormFactors(DGE, method = "TMM")
  
  # 4. Perform voom and fit linear models
  if (method == "voomLmFit") {
    fit <- edgeR::voomLmFit(
      DGE, design = design, plot = plot, keep.EList = TRUE
    )
    logCPM <- fit$EList$E
  } else {
    voom <- limma::voom(DGE, design = design, plot = plot)
    fit <- limma::lmFit(voom, design)
    logCPM <- voom$E
  }
  
  # 5. Apply contrasts and empirical Bayes moderation
  fit <- fit |>
    limma::contrasts.fit(contrasts) |>
    limma::eBayes()
  
  # 6. Extract differential analysis results
  difference <- purrr::map2(comparison, comparison_name, \(x, coef) {
    limma::topTable(
      fit, coef = coef, adjust.method = "BH", number = Inf
    ) |>
      .tidy_diff_result(
        comparison = x, method = "limma",
        fc_cut = fc_cut, q_cut = q_cut
      )
  }) |>
    purrr::set_names(comparison_name)
  
  # 7. Summarise differential features
  summary <- .summarise_diff_result(difference, comparison)
  
  # 8. Format output
  result <- list(
    difference = difference,
    logCPM = logCPM,
    summary = summary
  )
  
  return(result)
}


#### run_deseq2_diff 20261204 ####

# 使用 DESeq2 对 raw count 数据进行差异分析
#
# profile    : 行为 feature、列为 sample 的非负整数 count 矩阵
# sample_meta: 样本信息表
# comparison : 两两比较列表
# sample_col : 样本 ID 列名
# group_col  : 样本分组列名
# pairwise   : 是否对每个 comparison 独立拟合模型
# fc_cut     : |log2FC| 阈值
# q_cut      : 校正 P 值阈值，同时用于 independent filtering
#
# pairwise = FALSE:
#   所有样本共同建立模型，再提取不同 contrasts。
#
# pairwise = TRUE:
#   每个 comparison 独立进行低表达过滤、normalization、
#   dispersion estimation 和模型拟合。
#
# 使用 edgeR::filterByExpr() 进行低表达预过滤，
# 但不进行 TMM normalization。
#
# norm_count 和 vst 始终来自全部匹配样本建立的整体模型。
# norm_count 和 vst 用于下游分析，不用于 DESeq2 差异检验。
# comparison 中第一个组为 numerator，第二个组为 denominator。
#
# 适用于 featureCounts、HTSeq 等生成的 raw integer count。
# 不适用于 TPM、FPKM、CPM 或 log2 transformed expression。

#' @title Run DESeq2 Differential Analysis
#' @description Perform differential analysis of raw sequencing
#'   counts using negative binomial generalized linear models.
#' @inheritParams run_limma_diff
#' @param profile A feature-by-sample non-negative integer count
#'   matrix or data frame.
#' @param pairwise Whether to fit an independent DESeq2 model
#'   for each comparison.
#' @param q_cut Adjusted P-value threshold, also supplied as
#'   alpha for independent filtering.
#' @return A list containing difference, norm_count, vst, and summary.
#' @export

run_deseq2_diff <- function(
  profile, sample_meta, comparison, sample_col = "sample",
  group_col = "group", pairwise = FALSE, fc_cut = 1, q_cut = .05
) {
  # 1. Prepare analysis input
  data <- .check_diff_input(
    profile, sample_meta, comparison, sample_col, group_col
  )
  
  profile <- data$profile
  group <- data$group
  comparison <- data$comparison
  
  if (any(!is.finite(profile)) || any(profile < 0) ||
      any(profile != floor(profile))) {
    stop("profile must contain finite non-negative integer counts.")
  }
  
  # 2. Filter low-expression features
  keep <- edgeR::filterByExpr(profile, group = group)
  profile_all <- profile[keep, , drop = FALSE]
  
  meta <- data.frame(
    row.names = colnames(profile_all), group = group
  )
  
  # 3. Fit the overall DESeq2 model
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = profile_all, colData = meta, design = ~ group
  )
  
  dds <- DESeq2::DESeq(dds)
  
  # 4. Extract differential analysis results
  comparison_name <- vapply(
    comparison, paste, character(1), collapse = "_vs_"
  )
  
  difference <- purrr::map(comparison, \(x) {
    if (isTRUE(pairwise)) {
      # 从原始 count 矩阵中提取当前 comparison 的样本
      sample_use <- group %in% x
      profile_x <- profile[, sample_use, drop = FALSE]
      group_x <- factor(group[sample_use], levels = c(x[2], x[1]))
      
      # 独立进行低表达过滤
      keep_x <- edgeR::filterByExpr(profile_x, group = group_x)
      profile_x <- profile_x[keep_x, , drop = FALSE]
      meta_x <- data.frame(
        row.names = colnames(profile_x), group = group_x
      )
      
      # 独立拟合当前 comparison 的模型
      dds_x <- DESeq2::DESeqDataSetFromMatrix(
        countData = profile_x, colData = meta_x, design = ~ group
      )
      dds_x <- DESeq2::DESeq(dds_x)
    } else {
      dds_x <- dds
    }
    
    DESeq2::results(
      dds_x, contrast = c("group", x[1], x[2]), alpha = q_cut
    ) |>
      .tidy_diff_result(
        comparison = x, method = "deseq2",
        fc_cut = fc_cut, q_cut = q_cut
      )
  }) |>
    purrr::set_names(comparison_name)
  
  # 5. Extract normalized expression matrices
  norm_count <- DESeq2::counts(dds, normalized = TRUE)
  
  vst <- DESeq2::varianceStabilizingTransformation(
    dds, blind = FALSE
  ) |>
    SummarizedExperiment::assay()
  
  # 6. Summarise differential features
  summary <- .summarise_diff_result(difference, comparison)
  
  # 7. Format output
  result <- list(
    difference = difference,
    norm_count = norm_count,
    vst = vst,
    summary = summary
  )
  
  return(result)
}


#### plot_gsea_barcode 20261205 ####

# 绘制 GSEA 基因排序分布图
#
# gsea_result    : GSEA 分析结果对象
# set_id         : 指定绘制的 gene set ID
# bar_color      : 正向及负向富集的颜色
# bar_width      : barcode 柱子宽度
# core_enrichment: 是否仅绘制 core enrichment genes
# add_table      : 是否添加富集结果统计表
# ...            : 传递给 ggplot2::theme() 的额外参数
#
# 使用 geneList 中的基因排序位置绘制 barcode。
# 使用 NES 的正负方向区分富集颜色。
# 分面及统计表按照 set_id 的顺序排列。

#' @title Draw GSEA Barcode Plots
#' @description Visualize gene-set members along a ranked gene
#'   list, with optional restriction to leading-edge genes
#'   and an enrichment statistics table.
#' @param gsea_result A gseaResult object.
#' @param set_id Gene-set identifiers selected for plotting.
#' @param bar_color Colors for positive and negative enrichment.
#' @param bar_width Width of barcode bars.
#' @param core_enrichment Whether to plot only leading-edge genes.
#' @param add_table Whether to append an enrichment statistics table.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot-compatible object with barcode data
#'   retained in the plot_df attribute.
#' @export

plot_gsea_barcode <- function(
  gsea_result, set_id, bar_color = c(up = "#de77ae", down = "#35978f"),
  bar_width = .8, core_enrichment = FALSE, add_table = TRUE, ...
) {
  # 1. Prepare GSEA results
  if (!inherits(gsea_result, "gseaResult")) {
    stop("gsea_result must be a gseaResult object.")
  }
  
  set_id <- unique(as.character(set_id))
  
  if (!all(set_id %in% gsea_result@result$ID)) {
    stop("Some set_id values were not found in gsea_result.")
  }
  
  result_df <- gsea_result@result |>
    dplyr::filter(ID %in% set_id) |>
    dplyr::arrange(match(ID, set_id))
  
  # 2. Prepare gene-set mapping
  if (isTRUE(core_enrichment)) {
    gene_df <- result_df |>
      dplyr::select(term = ID, gene = core_enrichment) |>
      tidyr::separate_longer_delim(gene, delim = "/")
  } else {
    gene_df <- purrr::map_dfr(set_id, \(x) {
      data.frame(
        term = x,
        gene = gsea_result@geneSets[[x]]
      )
    })
  }
  
  gene_df <- dplyr::distinct(gene_df)
  
  # 3. Prepare enrichment direction
  enriched_df <- result_df |>
    dplyr::transmute(
      term = ID,
      enriched = ifelse(NES > 0, "up", "down")
    )
  
  # 4. Prepare ranked gene positions
  plot_df <- gene_df |>
    dplyr::mutate(
      rank = match(gene, names(gsea_result@geneList))
    ) |>
    dplyr::filter(!is.na(rank)) |>
    dplyr::left_join(enriched_df, by = "term") |>
    dplyr::mutate(
      value = 1,
      term = factor(term, levels = set_id)
    ) |>
    dplyr::arrange(term, rank)
  
  if (nrow(plot_df) == 0L) {
    stop("No matched genes remained for plotting.")
  }
  
  bar_color <- .resolve_group_colors(c("up", "down"), bar_color)
  
  # 5. Draw barcode plot
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(x = rank, y = value, fill = enriched)
  ) +
    ggplot2::geom_col(
      color = NA, width = bar_width, position = "identity"
    ) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(term), drop = FALSE
    ) +
    ggplot2::scale_fill_manual(values = bar_color) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::coord_cartesian(
      xlim = c(.5, length(gsea_result@geneList) + .5)
    ) +
    ggplot2::labs(
      x = "Rank in Ordered Dataset", y = "", fill = "Enriched in"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.ticks.length = grid::unit(1.8, "mm"),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(color = "black", size = 10),
      axis.text.y = ggplot2::element_blank(),
      legend.position = "none",
      panel.spacing.y = grid::unit(0, "cm"),
      strip.text.y = ggplot2::element_text(
        angle = 0, size = 12, hjust = 0, face = "italic"
      ),
      strip.background.y = ggplot2::element_blank(),
      aspect.ratio = 1/10
    ) +
    ggplot2::theme(...)
  
  # 6. Add enrichment statistics table
  if (isTRUE(add_table)) {
    label_df <- result_df |>
      dplyr::select(ID, Description, NES, FDR = p.adjust) |>
      dplyr::mutate(
        NES = signif(NES, 4),
        FDR = signif(FDR, 4)
      ) |>
      data.frame(row.names = NULL)
    
    p_add <- ggpubr::ggtexttable(
      label_df, theme = ggpubr::ttheme("blank"), rows = NULL
    ) |>
      ggpubr::tab_add_hline(
        at.row = c(1, 2), row.side = "top",
        linewidth = 3, linetype = 1
      ) |>
      ggpubr::tab_add_hline(
        at.row = nrow(label_df) + 1, row.side = "bottom",
        linewidth = 3, linetype = 1
      )
    
    p <- cowplot::plot_grid(p, p_add, ncol = 1, align = "v")
  }
  
  # 7. Attach plotting data
  attr(p, "plot_df") <- plot_df
  
  return(p)
}


#### plot_enrich_bar 20261205 ####

# 绘制 GO 富集分析横向柱状图
#
# data           : GO enrichment 结果表
# term_col       : GO term 名称列
# group_col      : GO ontology 分类列
# value_col      : 绘图数值列
# sort_col       : top_n 筛选前的排序列
# top_n          : 每个 group 保留的 term 数量
# sort_decreasing: 是否按照 sort_col 降序排序
# group_level    : 分组筛选及展示顺序
# group_name     : 分组名称转换关系
# group_color    : 分组颜色向量
# title          : 图标题
# xlab           : x 轴标题，默认使用 value_col
# ylab           : y 轴标题
# bar_width      : 柱子宽度
# bar_alpha      : 柱子透明度
# show_legend    : 是否显示图例
# facet          : 是否按照 group 分面
# ...            : 传递给 ggplot2::theme() 的额外参数

#' @title Draw GO Enrichment Bar Plots
#' @description Visualize GO enrichment results as horizontal
#'   bar plots, with optional ontology-specific term selection
#'   and faceting.
#' @param data A GO enrichment result data frame.
#' @param term_col Column containing GO term names.
#' @param group_col Column containing ontology groups.
#' @param value_col Column containing numeric plotting values.
#' @param sort_col Optional column used to rank terms before selection.
#' @param top_n Maximum number of terms retained per group.
#' @param sort_decreasing Whether to rank terms in decreasing order.
#' @param group_level Optional group selection and display order.
#' @param group_name Named vector mapping group codes to display names.
#' @param group_color Named or unnamed vector of group colors.
#' @param title Plot title.
#' @param xlab X-axis label. NULL uses value_col.
#' @param ylab Y-axis label.
#' @param bar_width Bar width.
#' @param bar_alpha Bar opacity.
#' @param show_legend Whether to display the legend.
#' @param facet Whether to facet the plot by group.
#' @param ... Additional arguments passed to `ggplot2::theme()`.
#' @return A ggplot object with processed enrichment data
#'   retained in the plot_df attribute.
#' @export

plot_enrich_bar <- function(
  data, term_col = "Description", group_col = "ONTOLOGY",
  value_col = "FoldEnrichment", sort_col = NULL,
  top_n = 10, sort_decreasing = FALSE, group_level = NULL,
  group_name = c(
    BP = "Biological Process",
    CC = "Cellular Component",
    MF = "Molecular Function"
  ),
  group_color = c("#66c2a5", "#fc8d62", "#8da0cb"),
  title = "GO Enrichment Analysis", xlab = NULL, ylab = "",
  bar_width = .75, bar_alpha = .85,
  show_legend = FALSE, facet = TRUE, ...
) {
  # 1. Prepare enrichment data
  data <- .check_enrich_data(
    data, term_col, group_col, value_col,
    sort_col, top_n, sort_decreasing,
    group_level, group_name, group_color
  )
  
  plot_df <- data$plot_df
  group_color <- data$group_color
  
  # 2. Prepare unique term identifiers
  # 避免不同 group 中相同 term 名称发生冲突
  plot_df <- plot_df |>
    dplyr::mutate(
      .term_id = paste0(dplyr::row_number(), "__", term),
      .term_id = factor(.term_id, levels = .term_id)
    )
  
  term_label <- stats::setNames(plot_df$term, plot_df$.term_id)
  
  if (is.null(xlab)) xlab <- value_col
  
  # 3. Draw enrichment bar plot
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(x = value, y = .term_id, fill = group)
  ) +
    ggplot2::geom_col(
      width = bar_width, alpha = bar_alpha, color = NA
    ) +
    ggplot2::scale_fill_manual(values = group_color, drop = FALSE) +
    ggplot2::scale_y_discrete(labels = term_label) +
    ggplot2::scale_x_continuous(expand = expansion(.02, 0)) +
    ggplot2::labs(x = xlab, y = ylab, title = title, fill = "") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 10, color = "black"),
      axis.title = ggplot2::element_text(size = 12, color = "black"),
      axis.ticks = ggplot2::element_line(linewidth = .5, color = "black"),
      axis.ticks.length = grid::unit(2, "mm"),
      axis.line = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(
        linewidth = .5, color = "black", fill = NA
      ),
      panel.grid.major = ggplot2::element_line(color = "grey88", linewidth = .5),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = .5, size = 13, face = "bold"),
      strip.text = ggplot2::element_text(face = "bold", size = 11),
      strip.background = ggplot2::element_blank(),
      legend.position = if (show_legend) "right" else "none"
    )
  
  # 4. Add ontology facets
  if (isTRUE(facet)) {
    p <- p +
      ggplot2::facet_grid(
        rows = ggplot2::vars(group), scales = "free_y", space = "free_y"
      ) +
      ggplot2::theme(panel.spacing.y = grid::unit(1, "mm"))
  }
  
  p <- p + ggplot2::theme(...)
  
  # 5. Attach plotting data
  attr(p, "plot_df") <- plot_df
  
  return(p)
}


#### plot_enrich_circular_bar 20261205 ####

# 绘制 GO 富集分析环形柱状图
#
# data            : GO enrichment 结果表
# term_col        : GO term 名称列
# group_col       : GO ontology 分类列
# value_col       : 绘图数值列
# sort_col        : top_n 筛选前的排序列
# top_n           : 每个 group 保留的 term 数量
# sort_decreasing : 是否按照 sort_col 降序排序
# group_level     : 分组筛选及展示顺序
# group_name      : 分组名称转换关系
# group_color     : 分组颜色向量
# empty_bar       : 每个 group 后面预留的空白柱子数量
# grid_breaks     : 环形辅助线刻度
# grid_n          : 自动生成辅助线时的参考数量
# show_grid       : 是否显示环形辅助线
# inner_size      : 中心空白区域的相对大小
# label_pad       : 标签与柱子顶端之间的距离
# label_wrap      : 标签换行宽度
# bar_width       : 柱子宽度
# bar_alpha       : 柱子透明度
# label_size      : GO term 标签大小
# group_label_size: 分组标签大小
# title           : 图标题
# show_legend     : 是否显示图例
# ...             : 传递给 ggplot2::theme() 的额外参数
#
# 每个 ontology 内按照 value 排序。
# 使用 empty_bar 在不同 ontology 之间保留空白区域。
# 环形辅助线仅绘制于组间空白区域。
# inner_size 控制中心空白区域相对于最大柱高的大小。

#' @title Draw Circular GO Enrichment Bar Plots
#' @description Visualize GO enrichment results as circular
#'   bar plots with ontology-specific gaps, radial labels,
#'   and optional reference grid lines.
#' @inheritParams plot_go_bar
#' @param empty_bar Number of empty bar positions after each group.
#' @param grid_breaks Optional numeric reference grid values.
#' @param grid_n Approximate number of automatically generated
#'   grid intervals.
#' @param show_grid Whether to display reference grid lines.
#' @param inner_size Inner-space size relative to the maximum
#'   plotted value.
#' @param label_pad Radial distance between bars and term labels.
#' @param label_wrap Optional character width for wrapping labels.
#' @param label_size GO term label text size.
#' @param group_label_size Group label text size.
#' @return A ggplot object with circular plotting data
#'   retained in the plot_df attribute.
#' @export

plot_enrich_circular_bar <- function(
  data, term_col = "Description", group_col = "ONTOLOGY",
  value_col = "FoldEnrichment", sort_col = NULL,
  top_n = 10, sort_decreasing = FALSE, group_level = NULL,
  group_name = c(
    BP = "Biological Process",
    CC = "Cellular Component",
    MF = "Molecular Function"
  ),
  group_color = c("#66c2a5", "#fc8d62", "#8da0cb"),
  empty_bar = 2, grid_breaks = NULL, grid_n = 4, show_grid = TRUE,
  inner_size = 1, label_pad = NULL, label_wrap = NULL,
  bar_width = .75, bar_alpha = .65,
  label_size = 3, group_label_size = 3,
  title = "GO Enrichment Analysis", show_legend = FALSE, ...
) {
  # 1. Prepare enrichment data
  data <- .check_enrich_data(
    data, term_col, group_col, value_col,
    sort_col, top_n, sort_decreasing,
    group_level, group_name, group_color
  )
  
  plot_df <- data$plot_df
  group_level <- data$group_level
  group_color <- data$group_color
  
  # 2. Prepare circular bar positions
  plot_df$.empty <- FALSE
  
  # 在每个 group 后面添加空白柱子
  if (empty_bar > 0) {
    empty_df <- data.frame(
      term = NA_character_,
      group = factor(
        rep(group_level, each = empty_bar), levels = group_level
      ),
      value = NA_real_,
      .sort = NA_real_,
      .empty = TRUE,
      check.names = FALSE
    )
    
    plot_df <- dplyr::bind_rows(plot_df, empty_df)
  }
  
  plot_df <- plot_df |>
    dplyr::arrange(group, .empty) |>
    dplyr::mutate(id = dplyr::row_number())
  
  # 3. Prepare radial labels
  number_of_bar <- nrow(plot_df)
  
  label_df <- plot_df |>
    dplyr::filter(!.empty) |>
    dplyr::mutate(
      angle = 90 - 360 * (id - .5) / number_of_bar,
      hjust = ifelse(angle < -90, 1, 0),
      angle = ifelse(angle < -90, angle + 180, angle)
    )
  
  if (!is.null(label_wrap)) {
    label_df$term <- stringr::str_wrap(label_df$term, width = label_wrap)
  }
  
  # 4. Prepare group baselines
  base_df <- plot_df |>
    dplyr::filter(!.empty) |>
    dplyr::group_by(group) |>
    dplyr::summarise(
      start = min(id),
      end = max(id),
      .groups = "drop"
    ) |>
    dplyr::mutate(center = (start + end) / 2)
  
  # 5. Determine plotting ranges
  max_value <- max(plot_df$value, na.rm = TRUE)
  
  if (max_value <= 0 || any(plot_df$value < 0, na.rm = TRUE)) {
    stop("value_col must contain non-negative values with a positive maximum.")
  }
  
  if (is.null(label_pad)) {
    label_pad <- max_value * .05
  }
  
  if (is.null(grid_breaks)) {
    grid_breaks <- pretty(c(0, max_value), n = grid_n)
    grid_breaks <- grid_breaks[
      grid_breaks > 0 & grid_breaks < max_value
    ]
  }
  
  y_min <- -max_value * inner_size
  y_max <- max_value + label_pad * 4
  
  # 6. Prepare reference grid positions
  grid_df <- base_df |>
    dplyr::mutate(
      gap_start = end + 1,
      gap_end = dplyr::lead(start, default = number_of_bar + 1L) - 1
    ) |>
    dplyr::filter(gap_end >= gap_start)
  
  # 7. Draw circular bar plot
  p <- ggplot2::ggplot(
    plot_df, ggplot2::aes(x = id, y = value, fill = group)
  )
  
  # 在组间空白区域绘制辅助线
  if (isTRUE(show_grid) &&
      nrow(grid_df) > 0L &&
      length(grid_breaks) > 0L) {
    
    grid_df <- tidyr::expand_grid(grid_df, grid_value = grid_breaks)
    
    p <- p +
      ggplot2::geom_segment(
        data = grid_df,
        ggplot2::aes(
          x = gap_start, xend = gap_end,
          y = grid_value, yend = grid_value
        ),
        colour = "grey80", linewidth = .3,
        linetype = "longdash", inherit.aes = FALSE
      ) +
      ggplot2::annotate(
        "text", x = max(plot_df$id),
        y = grid_breaks, label = grid_breaks,
        color = "grey50", size = 3,
        fontface = "bold", hjust = 1
      )
  }
  
  p <- p +
    ggplot2::geom_col(
      width = bar_width, alpha = bar_alpha,
      color = NA, na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(values = group_color, drop = FALSE) +
    ggplot2::scale_x_continuous(
      limits = c(.5, number_of_bar + .5), expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(y_min, y_max), expand = c(0, 0)
    ) +
    ggplot2::coord_polar() +
    ggplot2::geom_text(
      data = label_df,
      ggplot2::aes(
        x = id, y = value + label_pad,
        label = term, hjust = hjust, angle = angle
      ),
      color = "black", size = label_size, alpha = .75,
      fontface = "plain", inherit.aes = FALSE, na.rm = TRUE
    ) +
    ggplot2::geom_segment(
      data = base_df,
      ggplot2::aes(
        x = start, xend = end,
        y = y_min * .08, yend = y_min * .08
      ),
      colour = "black", alpha = .8,
      linewidth = .6, inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = base_df,
      ggplot2::aes(x = center, y = y_min * .22, label = group),
      colour = "black", alpha = .8, size = group_label_size,
      fontface = "bold", inherit.aes = FALSE
    ) +
    ggplot2::labs(title = title, fill = "") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.position = if (show_legend) "right" else "none",
      axis.text = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = .5, size = 13, face = "bold"),
      plot.margin = grid::unit(c(5, 5, 5, 5), "mm")
    ) +
    ggplot2::theme(...)
  
  # 8. Attach plotting data
  attr(p, "plot_df") <- plot_df
  
  return(p)
}
