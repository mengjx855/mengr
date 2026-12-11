#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20220918, 20261128 ####

# 20260502: add profile_mpa() to generate metaphlan-like profile.
# 20260828: move plot-related functions to plot-taxa.R.
# 20261128: standardize function headers, internal utilities, and code formatting.

#### profile_mpa 20261128 ####

# 根据 taxonomy 注释生成 MetaPhlAn-like profile
#
# profile    : 行为 feature、列为 sample 的丰度表
# taxonomy   : feature 分类注释表，包含带分类前缀的注释信息
# feature_col: taxonomy 中用于匹配 profile 行名的列
# mode       : 分类路径输出方式
#              "all"     输出所有可用分类层级
#              "lowest"  输出每个 feature 的最低可用分类路径
#              "species" 仅输出具有 species 注释的分类路径
# normalize  : 丰度标准化方式
#              "none"     不转换
#              "relative" 相对丰度（0-1）
#              "percent"  百分比丰度（0-100）
#
# 根据分类前缀自动识别 taxonomy 层级，不依赖原始列名。
# 将 d__ 统一转换为 k__，使用 "|" 拼接分类路径。
# 相同分类路径的 feature 丰度合并求和。
# 返回行为 clade_name、列为 sample 的丰度表。

#' @title Generate MetaPhlAn-like Taxonomic Profiles
#' @description Reconstruct hierarchical taxonomic paths and aggregate
#'   feature abundances into a MetaPhlAn-like taxonomic profile.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param taxonomy A feature taxonomy table containing rank-prefixed
#'   taxonomic annotations.
#' @param feature_col Column containing feature identifiers.
#' @param mode Taxonomic path output mode: "all", "lowest", or "species".
#' @param normalize Abundance normalization method: "none", "relative",
#'   or "percent".
#' @return A data frame with taxonomic paths as row names and samples
#'   as columns.
#' @export

profile_mpa <- function(
  profile, taxonomy, feature_col = "name", 
  mode = c("all", "lowest", "species"),
  normalize = c("none", "percent", "relative")
) {
  # 1. Prepare profile and taxonomy
  mode <- match.arg(mode)
  normalize <- match.arg(normalize)
  
  profile <- .check_profile(profile) |>
    data.frame(check.names = FALSE)
  
  taxonomy <- data.frame(taxonomy, check.names = FALSE)
  
  .check_columns(taxonomy, feature_col, object = "taxonomy")
  taxonomy[[feature_col]] <- as.character(taxonomy[[feature_col]])
  
  # 在分类汇总前进行标准化，保留原始样本总丰度作为分母
  if (normalize != "none") {
    profile <- profile_trans_ra(
      profile, base = if (normalize == "relative") 1 else 100
    )
  }
  
  sample_cols <- colnames(profile)
  
  profile <- tibble::rownames_to_column(profile, ".feature")
  
  # 2. Parse taxonomic annotations
  # 未知或未明确分类的 taxonomy 匹配规则
  unknown_pattern <- paste0(
    "^([a-zA-Z]__)?(na|nan|null|none)?$|",
    "unknown|unclassified|unidentified|unassigned|uncultured|metagenome"
  )
  
  # 根据分类前缀识别层级，并将 d__ 统一转换为 k__
  taxa_long <- taxonomy |>
    tidyr::pivot_longer(
      cols = -dplyr::all_of(feature_col),
      names_to = "rank_col",
      values_to = "taxon",
      values_transform = list(taxon = as.character)
    ) |>
    dplyr::mutate(taxon = trimws(.data$taxon)) |>
    dplyr::filter(
      !is.na(.data$taxon),
      grepl("^[dkpcofgs]__.+", .data$taxon),
      !grepl(unknown_pattern, .data$taxon, ignore.case = TRUE)
    ) |>
    dplyr::mutate(
      taxon = sub("^d__", "k__", .data$taxon),
      rank = substr(.data$taxon, 1, 1)
    ) |>
    dplyr::select(.feature = dplyr::all_of(feature_col), rank, taxon) |>
    dplyr::distinct(.feature, rank, .keep_all = TRUE)
  
  taxa_wide <- taxa_long |>
    tidyr::pivot_wider(names_from = rank, values_from = taxon)
  
  ranks <- c("k", "p", "c", "o", "f", "g", "s")
  
  # 补齐缺失的分类层级
  for (r in setdiff(ranks, colnames(taxa_wide))) {
    taxa_wide[[r]] <- rep(NA_character_, nrow(taxa_wide))
  }
  
  data <- dplyr::left_join(profile, taxa_wide, by = ".feature")

  # 3. Construct taxonomic paths
  # 根据有效分类注释构建层级路径，跳过缺失分类
  make_path <- function(x) {
    x <- x[!is.na(x) & x != ""]
    if (length(x) == 0L) return(NA_character_)
    paste(x, collapse = "|")
  }
  
  # 4. Generate MetaPhlAn-like profile
  if (mode == "all") {
    # 分别构建各分类层级的路径
    # 仅使用当前层级具有有效注释的 feature，避免重复生成路径
    result <- purrr::map_dfr(seq_along(ranks), \(i) {
      rank_data <- data[!is.na(data[[ranks[i]]]), , drop = FALSE]
      
      if (nrow(rank_data) == 0L) return(tibble::tibble())
      
      clade <- apply(
        rank_data[, ranks[seq_len(i)], drop = FALSE], 1, make_path
      )
      
      data.frame(
        clade_name = clade,
        rank_data[, sample_cols, drop = FALSE],
        check.names = FALSE,
        row.names = NULL
      )
    })
    
  } else {
    # species: 仅保留具有 species 注释的 feature
    # lowest:  保留所有 feature 的最低可用分类路径
    if (mode == "species") {
      data <- data[!is.na(data$s), , drop = FALSE]
    }
    
    if (nrow(data) == 0L) {
      return(data[, sample_cols, drop = FALSE])
    }
    
    clade <- apply(data[, ranks, drop = FALSE], 1, make_path)
    
    result <- data.frame(
      clade_name = clade,
      data[, sample_cols, drop = FALSE],
      check.names = FALSE,
      row.names = NULL
    )
  }
  
  if (nrow(result) == 0L) {
    return(profile[FALSE, sample_cols, drop = FALSE])
  }
  
  # 5. Aggregate abundances by taxonomic paths
  result <- result |>
    dplyr::filter(!is.na(.data$clade_name)) |>
    dplyr::group_by(.data$clade_name) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(sample_cols), \(x) sum(x, na.rm = TRUE)
      ),
      .groups = "drop"
    ) |>
    tibble::column_to_rownames("clade_name")
  
  return(result)
}


#### taxa_split 20261128 ####

# 将 taxonomy 字符串拆分为独立的分类层级
#
# taxonomy    : feature 分类注释表
# feature_col : feature ID 所在列名，默认 name
# taxonomy_col: taxonomy 字符串所在列名，默认 taxonomy
# sep         : taxonomy 字符串分隔符，默认 ";"
# from        : 起始分类层级，默认 domain
# to          : 结束分类层级，默认 species
# na_fill     : 缺失或未知分类的填充值
# rm_suffix   : 是否删除 GTDB 风格的分类名称后缀
#
# 支持带分类前缀和不带分类前缀的 taxonomy 字符串。
# 分类层级支持完整名称或单字母缩写。
# 将 k__ 统一转换为 d__，缺失分类填充为对应层级的 Unknown。
# 不带分类前缀时，默认按照 domain -> strain 的顺序解析。
# 返回包含 name 和指定分类层级列的数据框。

#' @title Split Taxonomic Lineages into Ranks
#' @description Parse taxonomic lineage strings into separate rank columns.
#'   Supports prefixed and unprefixed lineages, optional rank selection,
#'   missing-rank filling, and GTDB suffix removal.
#' @param taxonomy A feature taxonomy annotation table.
#' @param feature_col Column containing feature identifiers.
#' @param taxonomy_col Column containing taxonomic lineage strings.
#' @param sep Delimiter separating taxonomic ranks.
#' @param from Starting taxonomic rank, specified by name or abbreviation.
#' @param to Ending taxonomic rank, specified by name or abbreviation.
#' @param na_fill Label used for missing or unknown taxonomic assignments.
#' @param rm_suffix Whether to remove GTDB-style suffixes from taxon names.
#' @return A data frame containing feature identifiers in the `name`
#'   column and individual taxonomic rank columns.
#' @export

taxa_split <- function(
  taxonomy, feature_col = "name", taxonomy_col = "taxonomy", sep = ";", 
  from = "d", to = "s", na_fill = "Unknown", rm_suffix = FALSE
) {
  # 1. Prepare taxonomy
  taxonomy <- data.frame(taxonomy, check.names = FALSE)
  
  .check_columns(taxonomy, c(feature_col, taxonomy_col), object = "taxonomy")

  # 2. Define taxonomic ranks
  taxa_info <- c(
    domain = "d", phylum = "p", class = "c", order = "o",
    family = "f", genus = "g", species = "s", strain = "t"
  )

  # 将完整分类层级名称转换为单字母缩写
  # 兼容 MetaPhlAn 风格的 k__ 前缀
  normalize_rank <- function(x) {
    x <- tolower(x)
    if (x %in% names(taxa_info)) {
      return(unname(taxa_info[x]))
    }
    if (x == "k") return("d")
    if (!x %in% taxa_info) {
      stop("Unknown taxonomic rank: ", x)
    }
    return(x)
  }
  
  from <- normalize_rank(from)
  to <- normalize_rank(to)

  from_idx <- match(from, taxa_info)
  to_idx <- match(to, taxa_info)

  if (from_idx > to_idx) {
    stop("from must be an upstream rank of or equal to to.")
  }
  
  # 提取指定范围内的分类层级及对应前缀
  rank_idx <- from_idx:to_idx
  rank_names <- names(taxa_info)[rank_idx]
  rank_letters <- unname(taxa_info[rank_idx])
  rank_prefix <- paste0(rank_letters, "__")

  unknown_pattern <- paste0(
    "^([a-zA-Z]__)?(na|nan|null|none)?$|",
    "unknown|unclassified|unidentified|unassigned|uncultured|metagenome"
  )

  # 3. Clean individual taxonomic annotations  
  clean_taxon <- function(x, prefix) {
    # 去除已有分类前缀及多余空格
    x <- trimws(as.character(x))
    x <- trimws(sub("^[a-zA-Z]__", "", x))
    
    # 可选：删除 GTDB 风格的分类名称后缀
    if (isTRUE(rm_suffix)) {
      x <- sub("_[A-Z]$", "", x)
      x <- sub("_[A-Z](?=\\s)", "", x, perl = TRUE)
    }
    
    # 将缺失或未知分类统一替换为 na_fill
    if (is.na(x) || grepl(unknown_pattern, x, ignore.case = TRUE)) {
      x <- na_fill
    }
    
    paste0(prefix, x)
  }
  
  # 4. Split individual taxonomic lineages
  split_one <- function(x) {
    # 初始化目标分类层级，缺失分类默认填充为 rank__Unknown
    out <- stats::setNames(paste0(rank_prefix, na_fill), rank_names)
    
    if (is.na(x) || trimws(x) == "") return(out)
    
    parts <- trimws(strsplit(as.character(x), split = sep, fixed = TRUE)[[1]])
    
    # 判断 taxonomy 是否包含显式分类前缀
    has_prefix <- grepl("^[a-zA-Z]__", parts)
    
    # Case A: 带分类前缀的 taxonomy
    # 例如 d__Bacteria;p__Bacteroidota;c__Bacteroidia
    # 根据前缀识别分类层级，允许中间层级缺失
    if (any(has_prefix)) {
      for (p in parts[has_prefix]) {
        r <- tolower(substr(p, 1, 1))
        if (r == "k") r <- "d"
        if (r %in% rank_letters) {
          idx <- match(r, rank_letters)
          out[idx] <- clean_taxon(p, rank_prefix[idx])
        }
      }
    } else {
      # Case B: 不带分类前缀的 taxonomy
      # 例如 Bacteria;Bacteroidota;Bacteroidia
      # 默认按照 domain -> strain 的完整顺序解析
      full_rank_names <- names(taxa_info)
      full_rank_prefix <- paste0(unname(taxa_info), "__")
      
      full_out <- stats::setNames(
        paste0(full_rank_prefix, na_fill), full_rank_names
      )
      
      n <- min(length(parts), length(full_out))
      
      for (i in seq_len(n)) {
        full_out[i] <- clean_taxon(parts[i], full_rank_prefix[i])
      }
      
      # 仅保留 from 到 to 指定的分类层级
      out <- full_out[rank_names]
    }
    
    return(out)
  }
  
  # 5. Parse all taxonomic lineages
  tax_mat <- vapply(
    as.character(taxonomy[[taxonomy_col]]),
    split_one, FUN.VALUE = character(length(rank_names))
  )
  
  # 恢复 feature × rank 矩阵结构，避免单个分类层级时自动降维
  tax_mat <- matrix(
    tax_mat, nrow = length(rank_names), ncol = nrow(taxonomy)
  ) |> t()
  
  colnames(tax_mat) <- rank_names
  
  # 6. Format output
  # feature ID 列统一命名为 name，便于后续分类丰度汇总
  result <- data.frame(
    name = taxonomy[[feature_col]],
    tax_mat, 
    check.names = FALSE,
    row.names = NULL
  )
  
  return(result)
}


#### taxa_trans 20261128 ####

# 根据 taxonomy 注释将 feature 丰度汇总到指定分类层级
#
# profile        : 行为 feature、列为 sample 的丰度表
# taxonomy       : feature 分类注释表
# sample_meta    : 样本分组信息表
# feature_col    : taxonomy 中用于匹配 profile 行名的列
# taxa_col       : 用于分类汇总的 taxonomy 列，默认 family
# sample_col     : sample_meta 中的样本 ID 列
# group_col      : sample_meta 中的分组列
# top_n          : 保留前 top_n - 1 个分类，其余合并为 Other
#                  0 表示保留全部分类
# top_list       : 指定保留的分类名称，优先于 top_n
# other_name     : 其余分类合并后的名称
# rank_method    : Top taxa 排名方法，sum、mean、median 或自定义函数
# na_fill        : 缺失分类的填充值
# trans_ra       : 是否转换为相对丰度
# base           : 相对丰度缩放基数，默认 100
# collapse_group : 是否按样本分组汇总
# collapse_method: 样本分组汇总方法，mean、median、sum 或自定义函数
# group_level    : 指定输出分组顺序；NULL 使用默认顺序
# remove_unknown : 是否删除未知或未分类的 taxa
#
# 首先将 feature 丰度汇总到指定分类层级。
# 可选保留 Top taxa 或指定分类，其余合并为 Other。
# 支持样本分组汇总及相对丰度转换。
# 最后删除全零 taxa 和 sample/group。
# 返回行为 taxa、列为 sample 或 group 的丰度表。

#' @title Aggregate Abundances by Taxonomic Rank
#' @description Aggregate feature abundances into a selected taxonomic
#'   rank, with optional top-taxon selection, residual category merging,
#'   sample-group aggregation, and relative-abundance transformation.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param taxonomy A feature taxonomy annotation table.
#' @param sample_meta Optional sample metadata table.
#' @param feature_col Column containing feature identifiers in taxonomy.
#' @param taxa_col Taxonomic rank column used for aggregation.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param top_n Maximum number of categories retained, including
#'   the residual category. Zero disables top-N selection.
#' @param top_list Optional vector of taxa to retain, overriding top_n.
#' @param other_name Name of the residual category.
#' @param rank_method Ranking method: "sum", "mean", "median",
#'   or a custom summary function.
#' @param na_fill Label assigned to missing taxonomic annotations.
#' @param trans_ra Whether to convert abundances to relative abundance.
#' @param base Scaling constant for relative abundance.
#' @param collapse_group Whether to aggregate samples by metadata groups.
#' @param collapse_method Group aggregation method: "mean", "median",
#'   "sum", or a custom summary function.
#' @param group_level Optional order of output groups.
#' @param remove_unknown Whether to exclude missing, unknown,
#'   or unclassified taxa.
#' @return A data frame containing aggregated taxonomic abundances,
#'   with taxa as row names and samples or groups as columns.
#' @export

taxa_trans <- function(
  profile, taxonomy, sample_meta = NULL, feature_col = "name", 
  taxa_col = "family", sample_col = "sample", group_col = "group",
  top_n = 0, top_list = NULL, other_name = "Other",
  rank_method = c("sum", "mean", "median"),
  na_fill = "Unknown", trans_ra = FALSE, base = 100,
  collapse_group = FALSE, collapse_method = c("mean", "median", "sum"),
  group_level = NULL, remove_unknown = FALSE
) {
  # 1. Prepare profile and taxonomy
  profile <- .check_profile(profile)
  taxonomy <- data.frame(taxonomy, check.names = FALSE)
  
  .check_columns(taxonomy, c(feature_col, taxa_col), object = "taxonomy")
  
  if (!is.function(rank_method)) {
    rank_method <- match.arg(rank_method)
  }
  
  if (top_n < 0) stop("top_n must be non-negative.")
  
  # 未知或未明确分类的 taxonomy 匹配规则
  unknown_pattern <- paste0(
    "^([a-zA-Z]__)?(na|nan|null|none)?$|",
    "unknown|unclassified|unidentified|unassigned|uncultured|metagenome"
  )

  # 2. Match taxonomic annotations
  # 根据 profile 行名匹配 taxonomy 中的分类名称
  taxa <- taxonomy[[taxa_col]][
    match(rownames(profile), taxonomy[[feature_col]])
  ]
  
  taxa <- trimws(as.character(taxa))
  
  # 在填充缺失分类前识别未知分类
  unknown <- is.na(taxa) |
    grepl(unknown_pattern, taxa, ignore.case = TRUE)
  
  # 填充缺失分类
  taxa[is.na(taxa) | taxa == ""] <- na_fill
  
  # 删除无效分类及可选的未知分类
  keep <- !is.na(taxa) & taxa != ""
  
  if (isTRUE(remove_unknown)) {
    keep <- keep & !unknown
  }
  
  profile <- profile[keep, , drop = FALSE]
  taxa <- taxa[keep]
  
  if (nrow(profile) == 0L) {
    warning("No features remained after filtering taxonomy.")
    return(data.frame())
  }
  
  # 3. Aggregate abundances by taxonomy
  # 将相同分类名称的 feature 按样本合并求和
  profile <- rowsum(profile, group = taxa, reorder = TRUE, na.rm = TRUE) |>
    data.frame(check.names = FALSE)
  
  # 4. Select top taxa or specified taxa
  if (!is.null(top_list)) {
    # 指定 top_list 时，仅保留指定分类，其余合并为 Other
    taxa <- rownames(profile)
    taxa[!taxa %in% top_list] <- other_name
    profile <- rowsum(
      as.matrix(profile), group = taxa, reorder = TRUE, na.rm = TRUE
    ) |>
      data.frame(check.names = FALSE)
    
  } else if (top_n == 1L) {
    # top_n = 1 时，所有分类合并为 Other
    profile <- rowsum(
      as.matrix(profile), group = rep(other_name, nrow(profile)), na.rm = TRUE
    ) |>
      data.frame(check.names = FALSE)
    
  } else if (top_n > 1L) {
    # 保留前 top_n - 1 个分类，预留一个 Other 类别
    profile <- profile_top_n(
      profile, n = top_n - 1L, collapse_other = TRUE,
      other_name = other_name, rank_method = rank_method
    )
  }
  
  # 5. Aggregate samples by group
  if (isTRUE(collapse_group)) {
    profile <- profile_collapse(
      profile = profile, sample_meta = sample_meta,
      sample_col = sample_col, group_col = group_col,
      method = collapse_method, group_level = group_level
    )
  }
  
  # 6. Transform to relative abundance
  if (isTRUE(trans_ra)) {
    profile <- profile_trans_ra(profile, base = base)
  }
  
  # 7. Remove zero-abundance taxa and samples
  profile <- profile[
    rowSums(profile, na.rm = TRUE) != 0,
    colSums(profile, na.rm = TRUE) != 0,
    drop = FALSE
  ]
  
  return(profile)
}
