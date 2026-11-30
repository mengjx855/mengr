#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20240308, 20261128 ####

# Profile processing utilities for feature-by-sample abundance matrices.
#
# 20240308: create profile processing functions.
# 20250729: add CLR transformation.
# 20260419: update profile_collapse() and add Hellinger transformation.
# 20260916: standardize function naming, documentation, and code style.
# 20260929: improve profile transformations and preserve dimension names.
# 20261128: standardize function headers, internal utilities, and code formatting.

#### transform_log2 20261128 ####

# 对数值向量进行 log2 转换
# x               : 待转换的数值向量
# pseudocount     : 非正值或缺失值的替代伪计数
# use_half_minimum: 是否使用最小正值的一半进行替换
# 转换前调用 .check_log_input() 处理非正值及缺失值。
# 返回保留原始 names 的数值向量

#' @title Log2 Transformation of a Numeric Vector
#' @description Replace non-positive or missing values with a positive
#'   value before applying a log2 transformation.
#' @param x Numeric vector to transform.
#' @param pseudocount Positive replacement value used when
#'   `use_half_minimum = FALSE` or when no positive value is available.
#' @param use_half_minimum Whether to use half of the smallest positive
#'   value as the replacement.
#' @return A numeric vector of log2-transformed values.
#' @export

transform_log2 <- function(x, pseudocount = 1e-6, use_half_minimum = TRUE) {
  # 1. Prepare input
  x <- .check_log_input(
    x, pseudocount = pseudocount, use_half_minimum = use_half_minimum
  )
  
  # 2. Log2 transformation
  return(log2(x))
}


#### transform_log10 20261128 ####

# 对数值向量进行 log10 转换
# x               : 待转换的数值向量
# pseudocount     : 非正值或缺失值的替代伪计数
# use_half_minimum: 是否使用最小正值的一半进行替换
# 转换前调用 .check_log_input() 处理非正值及缺失值。

#' @title Log10 Transformation of a Numeric Vector
#' @description Replace non-positive or missing values with a positive
#'   value before applying a log10 transformation.
#' @param x Numeric vector to transform.
#' @param pseudocount Positive replacement value used when
#'   `use_half_minimum = FALSE` or when no positive value is available.
#' @param use_half_minimum Whether to use half of the smallest positive
#'   value as the replacement.
#' @return A numeric vector of log10-transformed values.
#' @export

transform_log10 <- function(x, pseudocount = 1e-6, use_half_minimum = TRUE) {
  # 1. Prepare input
  x <- .check_log_input(
    x, pseudocount = pseudocount, use_half_minimum = use_half_minimum
  )
  
  # 2. Log10 transformation
  return(log10(x))
}


#### transform_clr 20261128 ####

# 对单个组成向量进行中心化对数比（CLR）转换
# x               : 数值向量，代表一个组成
# pseudocount     : 非正值或缺失值的替代伪计数
# use_half_minimum: 是否使用最小正值的一半进行替换
# CLR = log(x) - mean(log(x))
# 转换前使用 .check_log_input() 处理非正值及缺失值。

#' @title Centered Log-Ratio Transformation of a Numeric Vector
#' @description Apply the centered log-ratio (CLR) transformation to
#'   a composition after replacing non-positive and missing values.
#' @param x Numeric vector representing one composition.
#' @param pseudocount Positive replacement value used when
#'   `use_half_minimum = FALSE` or when no positive value is available.
#' @param use_half_minimum Whether to use half of the smallest positive
#'   value as the replacement.
#' @return A numeric vector of CLR-transformed values.
#' @export

transform_clr <- function(x, pseudocount = 1e-6, use_half_minimum = FALSE) {
  # 1. Prepare input
  x <- .check_log_input(
    x, pseudocount = pseudocount, use_half_minimum = use_half_minimum
  )
  
  # 2. Centered log-ratio transformation
  log_x <- log(x)
  clr <- log_x - mean(log_x)
  
  return(clr)
}


#### profile_trans_log2 20261128 ####

# 对 feature × sample 丰度表进行 log2 转换
# profile         : 行为 feature、列为 sample 的丰度表
# pseudocount     : 非正值或缺失值的替代伪计数
# use_half_minimum: 是否使用每个 feature 最小正值的一半
# 按 feature（行）执行转换，保留原始行名和列名。

#' @title Log2 Transformation of a Feature Profile
#' @description Apply a feature-wise log2 transformation to a
#'   feature-by-sample abundance profile.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param pseudocount Positive replacement value for non-positive
#'   or missing values.
#' @param use_half_minimum Whether to use half of the smallest
#'   positive value within each feature as the replacement.
#' @return A feature-by-sample data frame of log2-transformed values.
#' @export

profile_trans_log2 <- function(
  profile, pseudocount = 1e-6, use_half_minimum = FALSE
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  # 2. Transform each feature
  transformed <- apply(profile, 1, \(x) {
    transform_log2(
      x, pseudocount = pseudocount,
      use_half_minimum = use_half_minimum
    )
  })
  
  # 3. Restore feature-by-sample dimensions
  # apply() 的结果方向为 sample × feature
  # 强制恢复矩阵结构，避免单行或单列时自动降维
  transformed <- matrix(
    transformed, nrow = ncol(profile), ncol = nrow(profile)
  ) |> t()
  
  dimnames(transformed) <- dimnames(profile)
  
  return(data.frame(transformed, check.names = FALSE))
}


#### profile_trans_log10 20261128 ####

# 对 feature × sample 丰度表进行 log10 转换
# profile         : 行为 feature、列为 sample 的丰度表
# pseudocount     : 非正值或缺失值的替代伪计数
# use_half_minimum: 是否使用每个 feature 最小正值的一半
# 按 feature（行）执行转换，保留原始行名和列名。

#' @title Log10 Transformation of a Feature Profile
#' @description Apply a feature-wise log10 transformation to a
#'   feature-by-sample abundance profile.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param pseudocount Positive replacement value for non-positive
#'   or missing values.
#' @param use_half_minimum Whether to use half of the smallest
#'   positive value within each feature as the replacement.
#' @return A feature-by-sample data frame of log10-transformed values.
#' @export

profile_trans_log10 <- function(
  profile, pseudocount = 1e-6, use_half_minimum = FALSE
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  # 2. Transform each feature
  transformed <- apply(profile, 1, \(x) {
    transform_log10(
      x, pseudocount = pseudocount,
      use_half_minimum = use_half_minimum
    )
  })
  
  # 3. Restore feature-by-sample dimensions
  # apply() 的结果方向为 sample × feature
  transformed <- matrix(
    transformed, nrow = ncol(profile), ncol = nrow(profile)
  ) |> t()
  
  dimnames(transformed) <- dimnames(profile)
  
  return(data.frame(transformed, check.names = FALSE))
}


#### profile_trans_clr 20261128 ####

# 对 feature × sample 丰度表进行 CLR 转换
# profile         : 行为 feature、列为 sample 的丰度表
# pseudocount     : 非正值或缺失值的替代伪计数
# use_half_minimum: 是否使用每个 sample 最小正值的一半
# 每个 sample 视为一个组成，按列执行 CLR 转换。
# CLR = log(x) - mean(log(x))

#' @title CLR Transformation of a Feature Profile
#' @description Apply a sample-wise centered log-ratio (CLR)
#'   transformation to a feature-by-sample abundance profile.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param pseudocount Positive replacement value for non-positive
#'   or missing values.
#' @param use_half_minimum Whether to use half of the smallest
#'   positive value within each sample as the replacement.
#' @return A feature-by-sample data frame of CLR-transformed values.
#' @export

profile_trans_clr <- function(
    profile, pseudocount = 1e-6, use_half_minimum = FALSE
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  # 2. Transform each sample
  transformed <- apply(profile, 2, \(x) {
    transform_clr(
      x, pseudocount = pseudocount,
      use_half_minimum = use_half_minimum
    )
  })
  
  # 3. Restore feature-by-sample dimensions
  # 强制恢复矩阵结构，避免 apply() 自动降维
  transformed <- matrix(
    transformed, nrow = nrow(profile), ncol = ncol(profile)
  )
  
  dimnames(transformed) <- dimnames(profile)
  
  return(data.frame(transformed, check.names = FALSE))
}


#### profile_trans_sqrt 20261128 ####

# 对 feature × sample 丰度表进行平方根转换
# profile: 行为 feature、列为 sample 的非负丰度表
# 对每个丰度值执行 sqrt()，保留原始行名和列名。

#' @title Square-Root Transformation of a Feature Profile
#' @description Apply an element-wise square-root transformation
#'   to a non-negative feature-by-sample abundance profile.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @return A feature-by-sample data frame of square-root-transformed values.
#' @export

profile_trans_sqrt <- function(profile) {
  profile <- .check_profile(profile)
  
  # 平方根转换要求输入值非负
  if (any(profile < 0, na.rm = TRUE)) {
    stop("Square-root transformation requires non-negative values.")
  }
  
  profile <- sqrt(profile)
  
  return(data.frame(profile, check.names = FALSE))
}


#### profile_trans_ra 20261128 ####

# 将 feature × sample 丰度表转换为相对丰度
# profile     : 行为 feature、列为 sample 的丰度表
# base        : 相对丰度缩放基数；1 为比例，100 为百分比
# remove_empty: 是否删除全零 feature 和全零 sample
# 按 sample（列）进行标准化，缺失值及非有限转换结果统一设为 0。
# 保留原始计算精度，不进行四舍五入。

#' @title Relative-Abundance Transformation of a Feature Profile
#' @description Normalize each sample by its total abundance.
#'   Missing and non-finite transformed values are replaced with zero.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param base Scaling constant. Use 1 for proportions
#'   and 100 for percentages.
#' @param remove_empty Whether to remove all-zero features and samples.
#' @return A feature-by-sample relative-abundance data frame.
#' @export

profile_trans_ra <- function(profile, base = 100, remove_empty = FALSE) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  if (any(profile < 0, na.rm = TRUE)) {
    stop("Relative-abundance transformation requires non-negative values.")
  }
  
  # 2. Calculate relative abundance
  # 每个 sample 的总丰度作为标准化分母
  sample_sum <- colSums(profile, na.rm = TRUE)
  
  # 避免空样本除以 0
  sample_sum[sample_sum == 0] <- NA_real_
  
  profile <- sweep(profile, 2, sample_sum, "/") * base
  
  # 缺失值及非有限转换结果统一设为 0
  profile[!is.finite(profile)] <- 0
  
  # 3. Remove empty features and samples
  if (isTRUE(remove_empty)) {
    profile <- profile[rowSums(profile) != 0, colSums(profile) != 0, drop = FALSE]
  }
  
  return(data.frame(profile, check.names = FALSE))
}


#### profile_trans_hellinger 20261128 ####

# 对 feature × sample 丰度表进行 Hellinger 转换
# profile: 行为 feature、列为 sample 的非负丰度表
# Hellinger = sqrt(x / sample_total)
# 使用 vegan::decostand() 按 sample 进行转换。

#' @title Hellinger Transformation of a Feature Profile
#' @description Apply a sample-wise Hellinger transformation to a
#'   non-negative feature-by-sample abundance profile.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @return A feature-by-sample data frame of Hellinger-transformed values.
#' @export

profile_trans_hellinger <- function(profile) {
  profile <- .check_profile(profile)
  
  if (any(profile < 0, na.rm = TRUE)) {
    stop("Hellinger transformation requires non-negative values.")
  }
  
  # vegan::decostand() 使用 sample × feature 结构
  # 因此先转置，转换完成后恢复原始方向
  profile <- vegan::decostand(t(profile), method = "hellinger") |> 
    t()
  
  return(data.frame(profile, check.names = FALSE))
}


#### profile_collapse 20261129 ####

# 按样本分组对 profile 进行合并
# profile    : 行为 feature，列为 sample 的丰度表
# sample_meta: 样本分组信息表
# sample_col : 样本 ID 列名，默认 "sample"
# group_col  : 分组列名，默认 "group"
# method     : "mean"、"median"、"sum" 或自定义函数
# na_fill    : NA 填充值；NULL 表示不填充
# group_level: 指定输出分组顺序；NULL 使用原始分组出现顺序
# 
# 输出：行为 feature，列为 group 的数值 data.frame
# 未匹配的样本及缺失分组标签的样本不参与计算

#' @title Collapse a Feature Profile by Sample Groups
#' @description Aggregate a feature-by-sample profile according to
#'   sample groups using a summary function.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Name of the sample identifier column.
#' @param group_col Name of the grouping column.
#' @param method Summary method: "mean", "median", "sum", or a function
#'   returning one numeric value per feature.
#' @param na_fill Value used to replace missing observations.
#'   NULL preserves missing values, which are omitted during aggregation.
#' @param group_level Optional order of group levels.
#' @return A feature-by-group numeric data frame.
#' @export

profile_collapse <- function(
  profile, sample_meta, sample_col = "sample", group_col = "group",
  method = c("mean", "median", "sum"), na_fill = 0, group_level = NULL
) {
  # 1. Prepare method
  stat_fun <- if (is.function(method)) {
    method
  } else {
    match.fun(match.arg(method))
  }
  
  # 2. Prepare data
  aligned <- .align_profile_meta(profile, sample_meta, sample_col)
  
  profile <- aligned$profile
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  if (!all(vapply(profile, is.numeric, logical(1)))) {
    stop("All profile columns must be numeric.")
  }
  
  if (!is.null(na_fill)) {
    profile[is.na(profile)] <- na_fill
  }
  
  # 3. Prepare sample metadata
  meta <- sample_meta |>
    dplyr::transmute(
      sample = .data[[sample_col]],
      group = as.character(.data[[group_col]])
    ) |>
    dplyr::filter(!is.na(group))
  
  if (is.null(group_level)) {
    group_level <- unique(meta$group)
  } else if (anyDuplicated(group_level) ||
             !setequal(group_level, unique(meta$group))) {
    stop("group_level must contain all observed groups exactly once.")
  }
  
  meta$group <- factor(meta$group, levels = group_level)
  
  # 4. Convert profile to sample-by-feature data
  profile_df <- data.frame(t(as.matrix(profile)), check.names = FALSE) |>
    tibble::rownames_to_column("sample") |>
    dplyr::inner_join(meta, by = "sample")
  
  # 5. Collapse profile by groups
  result <- profile_df |>
    dplyr::select(-sample) |>
    dplyr::group_by(group) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::everything(), \(x) stat_fun(x, na.rm = TRUE)
      ),
      .groups = "drop"
    ) |>
    tibble::column_to_rownames("group") |>
    t() |>
    data.frame(check.names = FALSE)
  
  return(result)
}


#### profile_filter 20261128 ####

# 根据检出率或检出样本数过滤 feature
# profile       : 行为 feature、列为 sample 的丰度表
# sample_meta   : 样本分组信息表
# sample_col    : 样本 ID 列名
# group_col     : 样本分组列名
# by_group      : 是否按分组分别进行过滤
#   by_group = FALSE: 在全部样本中进行过滤。
#   by_group = TRUE : 分别计算各组的检出率或检出样本数。
# all_group     : TRUE 要求所有分组均满足过滤条件
# n_group       : 至少满足过滤条件的分组数量
# min_prevalence: 最低检出比例，范围 0-1
# min_n         : 最低检出样本数；非 NULL 时优先于 min_prevalence
# min_abundance : 检出阈值，丰度大于该值视为存在
# 缺失丰度视为未检出，保留原始样本列。

#' @title Filter Features by Detection Prevalence
#' @description Filter features based on detection prevalence or
#'   occurrence counts across all samples or within sample groups.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta Optional sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param by_group Whether to perform filtering within sample groups.
#' @param all_group Whether all groups must pass the filtering criterion.
#' @param n_group Minimum number of groups required to pass.
#' @param min_prevalence Minimum detection fraction between 0 and 1.
#' @param min_n Minimum number of detected samples. If specified,
#'   this takes precedence over `min_prevalence`.
#' @param min_abundance Abundance threshold above which a feature is detected.
#' @return A filtered feature-by-sample data frame.
#' @export

profile_filter <- function(
  profile, sample_meta = NULL, sample_col = "sample", group_col = "group",
  by_group = FALSE, all_group = FALSE, n_group = 1,
  min_prevalence = 0.1, min_n = NULL, min_abundance = 0
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  # 丰度严格大于阈值视为检出，NA 视为未检出
  present <- !is.na(profile) & profile > min_abundance
  
  # 2. Filter across all samples
  if (isFALSE(by_group)) {
    present_n <- rowSums(present)
    
    keep <- if (!is.null(min_n)) {
      present_n >= min_n
    } else {
      present_n / ncol(profile) >= min_prevalence
    }
    
    return(data.frame(
      profile[keep, , drop = FALSE], check.names = FALSE
    ))
  }
  
  # 3. Prepare sample groups
  if (is.null(sample_meta)) {
    stop("sample_meta is required when by_group = TRUE.")
  }
  
  sample_meta <- data.frame(sample_meta, check.names = FALSE)
  
  .check_columns(sample_meta, c(sample_col, group_col), object = "sample_meta")
  
  if (anyDuplicated(sample_meta[[sample_col]])) {
    stop("Duplicated sample names found in sample_meta.")
  }
  
  # 按 profile 的样本顺序匹配 metadata
  sample_meta <- sample_meta[
    match(colnames(profile), sample_meta[[sample_col]]), ,
    drop = FALSE
  ]
  
  if (anyNA(sample_meta[[sample_col]]) || anyNA(sample_meta[[group_col]])) {
    stop("Some profile samples have missing metadata or group labels.")
  }
  
  group_vec <- as.character(sample_meta[[group_col]])
  group_level <- unique(group_vec)

  # 4. Calculate detection counts within groups
  count_mat <- vapply(group_level, \(x) {
    rowSums(present[, group_vec == x, drop = FALSE])
  }, FUN.VALUE = numeric(nrow(profile)))
  
  # 恢复 feature × group 矩阵结构，避免自动降维
  count_mat <- matrix(
    count_mat, nrow = nrow(profile), ncol = length(group_level),
    dimnames = list(rownames(profile), group_level)
  )
  
  # 5. Apply filtering criteria
  if (!is.null(min_n)) {
    pass_mat <- count_mat >= min_n
  } else {
    group_size <- as.numeric(table(factor(group_vec, levels = group_level)))
    pass_mat <- sweep(count_mat, 2, group_size, "/") >= min_prevalence
  }
  
  # 判断每个 feature 满足过滤条件的分组数量
  keep <- if (isTRUE(all_group)) {
    rowSums(pass_mat) == ncol(pass_mat)
  } else {
    rowSums(pass_mat) >= n_group
  }

  # 6. Format output
  profile <- profile[keep, , drop = FALSE]
  
  return(data.frame(profile, check.names = FALSE))
}


#### profile_top_n 20261128 ####

# 选择丰度最高的前 n 个 feature
# profile       : 行为 feature、列为 sample 的丰度表
# n             : 保留的 feature 数量
# collapse_other: 是否将剩余 feature 合并为 Other
# other_name    : 剩余 feature 合并后的名称
# rank_method   : 排名依据，mean、sum、median 或自定义函数
# 根据各 feature 在全部样本中的汇总统计量进行降序排列。
# out_other = TRUE 时，将未进入 Top n 的 feature 丰度合并求和。
# 返回按丰度排序的 feature × sample 丰度表。

#' @title Select Top Abundant Features
#' @description Select the highest-ranking features based on a
#'   summary statistic and optionally combine remaining features
#'   into a residual category.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param n Number of top features to retain.
#' @param collapse_other Whether to combine remaining features.
#' @param other_name Name of the residual category.
#' @param rank_method Ranking method: "mean", "sum", "median",
#'   or a custom summary function.
#' @return A feature-by-sample data frame containing top-ranked
#'   features and optionally a residual category.
#' @export

profile_top_n <- function(
  profile, n = 12, collapse_other = FALSE, other_name = "Other", 
  rank_method = c("mean", "sum", "median")
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  if (n <= 0) stop("n must be greater than zero.")

  if (nrow(profile) == 0L) return(data.frame())
  
  n <- min(n, nrow(profile))

  # 2. Calculate ranking statistics
  if (is.function(rank_method)) {
    stat <- apply(profile, 1, \(x) rank_method(x, na.rm = TRUE))
  } else {
    rank_method <- match.arg(rank_method)
    
    stat <- switch(
      rank_method,
      mean = rowMeans(profile, na.rm = TRUE),
      sum = rowSums(profile, na.rm = TRUE),
      median = apply(profile, 1, stats::median, na.rm = TRUE)
    )
  }
  
  # 按统计量降序排列，缺失统计量排在最后
  idx <- utils::head(order(stat, decreasing = TRUE), n)
  feats <- rownames(profile)[idx]
  
  # 3. Select top features
  if (isFALSE(collapse_other)) {
    profile <- profile[idx, , drop = FALSE]
  } else {
    # 将未进入 Top n 的 feature 统一合并为 Other
    group <- rownames(profile)
    group[!group %in% feats] <- other_name
    
    profile <- rowsum(profile, group = group, reorder = FALSE, na.rm = TRUE)
    
    # 保留 Top n 的排序顺序，将 Other 放在最后
    row_order <- unique(c(setdiff(feats, other_name), other_name))
    row_order <- row_order[row_order %in% rownames(profile)]
    
    profile <- profile[row_order, , drop = FALSE]
  }

  return(data.frame(profile, check.names = FALSE))
}


#### profile_top_frac 20261128 ####

# 按比例选择丰度最高的 feature
# profile       : 行为 feature、列为 sample 的丰度表
# frac          : 保留比例，范围 (0, 1]
# collapse_other: 是否将其余 feature 合并为 Other
# other_name    : 其余 feature 合并后的名称
# rank_method   : 排序方法，mean、sum、median 或自定义函数
# 根据 feature 总数和 frac 计算需要保留的 feature 数量。
# 非空 profile 至少保留一个 feature。
# 复用 profile_top_n() 完成排序和筛选。

#' @title Select Top Fraction of Abundant Features
#' @description Retain the highest-ranking fraction of features
#'   using the ranking and aggregation options of `profile_top_n()`.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param frac Fraction of features retained, within (0, 1].
#' @param collapse_other Whether to combine remaining features.
#' @param other_name Name of the residual category.
#' @param rank_method Ranking method: "mean", "sum", "median",
#'   or a custom summary function.
#' @return A feature-by-sample data frame containing selected
#'   features and optionally a residual category.
#' @export

profile_top_frac <- function(
    profile, frac = 0.1, collapse_other = FALSE, other_name = "Other",
    rank_method = c("mean", "sum", "median")
) {
  if (!is.numeric(frac) || frac <= 0 || frac > 1) {
    stop("frac must be within (0, 1].")
  }
  
  if (nrow(profile) == 0L) return(data.frame())
  
  # 根据比例计算保留数量，至少保留一个 feature
  n <- max(1L, floor(nrow(profile) * frac))
  
  profile_top_n(
    profile = profile, n = n, collapse_other = collapse_other,
    other_name = other_name, rank_method = rank_method
  )
}


#### profile_replace 20261128 ####

# 根据丰度阈值替换 profile 中的数值
# profile     : 行为 feature、列为 sample 的丰度表
# min_value   : 丰度阈值，小于或等于该值时替换
# fill_value  : 替换后的数值，默认 0
# trans_ra    : 是否先转换为相对丰度
# base        : 相对丰度缩放基数，默认 100
# remove_empty: 是否删除全部为 fill_value 的 feature 和 sample
#
# 将非有限值及小于或等于 min_value 的丰度替换为 fill_value。
# trans_ra = TRUE 时，在替换前按样本进行相对丰度转换。

#' @title Replace Low-Abundance Values in a Feature Profile
#' @description Replace abundances at or below a specified threshold,
#'   optionally after relative-abundance normalization.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param min_value Abundance threshold at or below which values are replaced.
#' @param fill_value Replacement value for low or non-finite abundances.
#' @param trans_ra Whether to calculate relative abundance before replacement.
#' @param base Scaling constant for relative abundance.
#' @param remove_empty Whether to remove features and samples containing
#'   only replacement values.
#' @return A feature-by-sample data frame with replaced values.
#' @export

profile_replace <- function(
  profile, min_value = 1, fill_value = 0,
  trans_ra = FALSE, base = 100, remove_empty = TRUE
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  # 2. Optional relative-abundance transformation
  if (isTRUE(trans_ra)) {
    sample_sum <- colSums(profile, na.rm = TRUE)
    sample_sum[sample_sum == 0] <- NA_real_
    profile <- sweep(profile, 2, sample_sum, "/") * base
  }
  
  # 3. Replace low-abundance and non-finite values
  profile[!is.finite(profile)] <- fill_value
  profile[profile <= min_value] <- fill_value
 
  # 4. Remove empty features and samples
  if (isTRUE(remove_empty)) {
    profile <- profile[
      rowSums(profile != fill_value, na.rm = TRUE) > 0,
      colSums(profile != fill_value, na.rm = TRUE) > 0,
      drop = FALSE
    ]
  }
  
  return(data.frame(profile, check.names = FALSE))
}


#### profile_adjacency 20261128 ####

# 将丰度表转换为 feature × sample 的存在/缺失矩阵
# profile      : 行为 feature、列为 sample 的丰度表
# logical      : TRUE 返回 TRUE/FALSE；FALSE 返回 1/0
# min_abundance: 检出阈值，丰度严格大于该值视为存在
#
# 缺失丰度视为未检出。
# 返回与原始 profile 维度一致的数据框。

#' @title Convert a Feature Profile to Presence-Absence Data
#' @description Convert feature abundances to presence-absence values
#'   using a specified detection threshold.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param logical Whether to return logical values instead of integers.
#' @param min_abundance Abundance threshold above which a feature is detected.
#' @return A feature-by-sample data frame of logical or binary values.
#' @export

profile_adjacency <- function(profile, logical = FALSE, min_abundance = 0) {
  
  profile <- .check_profile(profile)
  
  # 丰度严格大于阈值视为存在，NA 视为不存在
  profile <- !is.na(profile) & profile > min_abundance
  
  # 默认返回 1/0，而非 TRUE/FALSE
  if (isFALSE(logical)) {
    storage.mode(profile) <- "integer"
  }
  
  return(data.frame(profile, check.names = FALSE))
}


#### profile_prevalence 20261128 ####

# 计算 feature 在全部样本或不同分组中的检出率
#
# profile      : 行为 feature、列为 sample 的丰度表
# sample_meta  : 样本分组信息表
# by_group     : 是否按样本分组计算
# sample_col   : 样本 ID 列名
# group_col    : 样本分组列名
# min_abundance: 检出阈值，丰度大于该值视为存在
# count        : TRUE 返回检出样本数；FALSE 返回检出率
# base         : 检出率缩放基数，1 为比例，100 为百分比
#
# 缺失丰度视为未检出。
# 分组统计仅使用匹配且具有有效分组标签的样本。
# 不分组时返回 name 和 prevalence 两列。
# 分组时返回行为 feature、列为 group 的数据框。

#' @title Calculate Feature Detection Prevalence
#' @description Calculate feature detection counts or prevalence
#'   across all samples or separately within metadata groups.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta Optional sample metadata table.
#' @param by_group Whether to calculate prevalence within sample groups.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param min_abundance Abundance threshold above which a feature is detected.
#' @param count Whether to return detection counts instead of prevalence.
#' @param base Scaling constant for prevalence proportions.
#' @return A feature-level data frame containing detection counts
#'   or prevalence, optionally stratified by sample group.
#' @export

profile_prevalence <- function(
    profile, sample_meta = NULL, by_group = TRUE,
    sample_col = "sample", group_col = "group",
    min_abundance = 0, count = FALSE, base = 100
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  # 2. Calculate prevalence across all samples
  if (isFALSE(by_group)) {
    present <- !is.na(profile) & profile > min_abundance
    value <- rowSums(present)
    
    if (isFALSE(count)) {
      value <- value / ncol(profile) * base
    }
    
    return(data.frame(
      name = rownames(profile),
      prevalence = value,
      check.names = FALSE
    ))
  }

  # 3. Align profile and sample metadata
  if (is.null(sample_meta)) {
    stop("sample_meta is required when by_group = TRUE.")
  }
  
  aligned <- .align_profile_meta(profile, sample_meta, sample_col)
  
  profile <- as.matrix(aligned$profile)
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  # 排除缺失分组标签的样本
  keep <- !is.na(sample_meta[[group_col]])
  profile <- profile[, keep, drop = FALSE]
  
  group_vec <- as.character(sample_meta[[group_col]][keep])
  group_level <- unique(group_vec)
  
  # 4. Calculate detection counts within groups
  present <- !is.na(profile) & profile > min_abundance
  
  result <- vapply(group_level, \(x) {
    rowSums(present[, group_vec == x, drop = FALSE])
  }, FUN.VALUE = numeric(nrow(profile)))
  
  # 保留 feature × group 结构，避免单行或单组时自动降维
  result <- matrix(
    result, nrow = nrow(profile), ncol = length(group_level),
    dimnames = list(rownames(profile), group_level)
  )
  
  # 5. Convert detection counts to prevalence
  if (isFALSE(count)) {
    group_size <- as.numeric(table(factor(group_vec, levels = group_level)))
    result <- sweep(result, 2, group_size, "/") * base
  }
  
  return(data.frame(result, check.names = FALSE))
}


#### profile_statistics 20261128 ####

# 计算 feature 在全部样本或不同分组中的基础统计量
#
# profile      : 行为 feature、列为 sample 的丰度表
# sample_meta  : 样本分组信息表
# by_group     : 是否按样本分组计算
# sample_col   : 样本 ID 列名
# group_col    : 样本分组列名
# min_abundance: 检出阈值，丰度大于该值视为存在
# base         : 检出率缩放基数，1 为比例，100 为百分比
#
# 统计指标包括 mean、sd、median 和 prevalence。
# mean、sd 和 median 计算时忽略 NA。
# prevalence 将缺失丰度视为未检出，分母为全部有效分组样本数。
# 分组统计时，在各统计指标前添加 group 名称。

#' @title Summarize Feature Abundance Statistics
#' @description Calculate mean, standard deviation, median, and
#'   detection prevalence across all samples or within sample groups.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta Optional sample metadata table.
#' @param by_group Whether to calculate statistics within sample groups.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param min_abundance Abundance threshold above which a feature is detected.
#' @param base Scaling constant for prevalence proportions.
#' @return A feature-level data frame containing abundance statistics
#'   and prevalence, optionally with group-prefixed column names.
#' @export

profile_statistics <- function(
    profile, sample_meta = NULL, by_group = TRUE,
    sample_col = "sample", group_col = "group",
    min_abundance = 0, base = 100
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  # 2. Calculate statistics across all samples
  if (isFALSE(by_group)) {
    return(data.frame(
      name = rownames(profile),
      mean = rowMeans(profile, na.rm = TRUE),
      sd = apply(profile, 1, stats::sd, na.rm = TRUE),
      median = apply(profile, 1, stats::median, na.rm = TRUE),
      prevalence = rowSums(
        profile > min_abundance, na.rm = TRUE
      ) / ncol(profile) * base,
      check.names = FALSE
    ))
  }
  
  # 3. Align profile and sample metadata
  if (is.null(sample_meta)) {
    stop("sample_meta is required when by_group = TRUE.")
  }
  
  aligned <- .align_profile_meta(profile, sample_meta, sample_col)
  
  profile <- as.matrix(aligned$profile)
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  # 排除缺失分组标签的样本
  keep <- !is.na(sample_meta[[group_col]])
  profile <- profile[, keep, drop = FALSE]
  
  group_vec <- as.character(sample_meta[[group_col]][keep])
  group_level <- unique(group_vec)
  
  # 4. Calculate statistics within each group
  result <- purrr::map_dfc(group_level, \(x) {
    group_profile <- profile[, group_vec == x, drop = FALSE]
    data.frame(
      mean = rowMeans(group_profile, na.rm = TRUE),
      sd = apply(group_profile, 1, stats::sd, na.rm = TRUE),
      median = apply(group_profile, 1, stats::median, na.rm = TRUE),
      prevalence = rowSums(
        group_profile > min_abundance, na.rm = TRUE
      ) / ncol(group_profile) * base,
      check.names = FALSE
    ) |>
      dplyr::rename_with(\(name) paste0(x, "_", name))
  })
  
  # 5. Format output
  result <- result |>
    tibble::add_column(name = rownames(profile), .before = 1) |>
    data.frame(check.names = FALSE)
  
  return(result)
}


#### profile_aggregate 20261128 ####

# 根据 feature 注释信息汇总丰度表
#
# profile        : 行为 feature、列为 sample 的丰度表
# feature_meta   : feature 注释表
# feature_col    : feature ID 列；NULL 使用注释表第 1 列
# group_col      : 汇总分组列；NULL 使用注释表第 2 列，可指定多列
# method         : 汇总方法，sum、mean、median 或自定义函数
# unknown        : 缺失或未知注释的填充值
# remove_unknown : 是否删除未知或未分类的 feature
# unknown_pattern: 匹配未知分类的正则表达式
# sep            : 多个分组列合并为行名时使用的分隔符
#
# 根据 profile 行名匹配 feature_meta 中的注释。
# 支持使用列名或列号指定 feature_col 和 group_col。
# 将具有相同注释的 feature 按指定方法汇总。
# 返回行为注释分组、列为 sample 的丰度表。

#' @title Aggregate a Feature Profile by Metadata
#' @description Aggregate feature abundances according to one or more
#'   metadata annotations using a specified summary function.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param feature_meta A feature metadata table containing identifiers
#'   and annotation columns.
#' @param feature_col Feature identifier column, specified by name or index.
#'   NULL uses the first column.
#' @param group_col Annotation columns used for aggregation, specified
#'   by names or indices. NULL uses the second column.
#' @param method Aggregation method: "sum", "mean", "median",
#'   or a custom summary function.
#' @param unknown Label assigned to missing annotations.
#' @param remove_unknown Whether to exclude unknown or unclassified features.
#' @param unknown_pattern Regular expression identifying unknown annotations.
#' @param sep Separator used to combine multiple annotation columns.
#' @return A feature-by-sample data frame aggregated by metadata annotations.
#' @export

profile_aggregate <- function(
  profile, feature_meta, feature_col = NULL, group_col = NULL,
  method = c("sum", "mean", "median"), unknown = "unknown",
  remove_unknown = FALSE,  
  unknown_pattern = "unknown|unclassified|unassigned", sep = "|"
) {
  # 1. Prepare profile and feature metadata
  profile <- .check_profile(profile) |>
    data.frame(check.names = FALSE) |>
    tibble::rownames_to_column(".feature")
  
  feature_meta <- data.frame(feature_meta, check.names = FALSE)
  
  if (ncol(feature_meta) < 2L) {
    stop("feature_meta must contain at least two columns.")
  }
  
  # 默认第 1 列为 feature ID，第 2 列为汇总分组
  if (is.null(feature_col)) feature_col <- colnames(feature_meta)[1]
  if (is.null(group_col)) group_col <- colnames(feature_meta)[2]
  
  # 支持使用列号指定注释列
  if (is.numeric(feature_col)) feature_col <- colnames(feature_meta)[feature_col]
  if (is.numeric(group_col)) group_col <- colnames(feature_meta)[group_col]
  
  .check_columns(
    feature_meta, c(feature_col, group_col), object = "feature_meta"
  )
  
  sample_cols <- setdiff(colnames(profile), ".feature")
  
  # 2. Prepare summary method
  stat_fun <- if (is.function(method)) {
    method
  } else {
    match.fun(match.arg(method))
  }
  
  # 3. Match feature annotations
  data <- profile |>
    dplyr::left_join(
      dplyr::select(feature_meta, dplyr::all_of(c(feature_col, group_col))),
      by = c(".feature" = feature_col)
    ) |>
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(group_col), \(x) {
          x <- as.character(x)
          x[is.na(x) | x == ""] <- unknown
          x
        }
      )
    )
  
  # 4. Remove unknown annotations
  # 多列分组时，任意一列匹配 unknown_pattern 即删除
  if (isTRUE(remove_unknown)) {
    data <- data |>
      dplyr::filter(
        dplyr::if_all(
          dplyr::all_of(group_col),
          \(x) !grepl(unknown_pattern, x, ignore.case = TRUE)
        )
      )
  }
  
  if (nrow(data) == 0L) {
    warning("No features remained after filtering metadata.")
    return(data.frame())
  }
  
  # 5. Aggregate feature abundances
  result <- data |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_col))) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(sample_cols), \(x) stat_fun(x, na.rm = TRUE)
      ),
      .groups = "drop"
    )
  
  # 6. Construct output row names
  # 多列分组时，使用 sep 拼接各列注释
  group_name <- if (length(group_col) == 1L) {
    result[[group_col]]
  } else {
    apply(result[, group_col, drop = FALSE], 1, paste, collapse = sep)
  }
  
  result <- result |>
    dplyr::select(-dplyr::all_of(group_col)) |>
    data.frame(check.names = FALSE)
  
  rownames(result) <- group_name
  
  # 7. Remove zero-abundance features and samples
  result <- result[
    rowSums(result, na.rm = TRUE) != 0,
    colSums(result, na.rm = TRUE) != 0,
    drop = FALSE
  ]
  
  return(result)
}


#### profile_remove_zero_var 20261128 ####

# 删除在全部样本间没有变异的 feature
#
# profile: 行为 feature、列为 sample 的丰度表
#
# 按 feature（行）计算标准差，计算时忽略 NA。
# 仅保留标准差有限且大于 0 的 feature。
# 全 NA 或有效值不足的 feature 同样被删除。
# 保留输入数据的原始类型。

#' @title Remove Zero-Variance Features
#' @description Remove features with zero or undefined standard
#'   deviation across samples.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @return A filtered profile of the same type as the input,
#'   retaining features with positive and finite standard deviation.
#' @export

profile_remove_zero_var <- function(profile) {
  # 按 feature 计算标准差，并删除零方差及无法计算方差的 feature
  row_sd <- apply(profile, 1, stats::sd, na.rm = TRUE)
  keep <- is.finite(row_sd) & row_sd > 0
  
  return(profile[keep, , drop = FALSE])
}


#### aggregate_df 20261128 ####

# 根据样本 metadata 汇总普通数值数据框
#
# df         : 行为 sample、列为 feature 的数据框
# sample_meta: 样本注释表
# join_by    : df 与 sample_meta 的匹配列，可指定多列
# group_cols : 用于分组汇总的 metadata 列，可指定多列
# value_cols : 需要汇总的数值列；NULL 自动选择数值列
# method     : 汇总方法，mean、median 或 sum
#
# 根据 join_by 将 df 与 sample_meta 进行匹配。
# 按 group_cols 对指定数值列进行汇总。
# 匹配键和分组列不参与数值汇总。
# 计算时忽略 NA，整组全部为 NA 时保留 NA。
# 返回每个分组一行的汇总结果。

#' @title Aggregate Numeric Features by Sample Metadata
#' @description Join numeric feature data with sample metadata
#'   and aggregate selected features by one or more grouping columns.
#' @param df A data frame with samples in rows and numeric features in columns.
#' @param sample_meta A sample metadata table containing matching keys
#'   and grouping columns.
#' @param join_by Character vector of matching columns.
#' @param group_cols Character vector of metadata grouping columns.
#' @param value_cols Optional numeric feature columns to aggregate.
#'   NULL selects all numeric columns except matching keys and grouping columns.
#' @param method Aggregation method: "mean", "median", or "sum".
#' @return A data frame containing one row per metadata group
#'   and the aggregated numeric features.
#' @export

aggregate_df <- function(
    df, sample_meta, join_by = "sample", group_cols = "group",
    value_cols = NULL, method = c("mean", "median", "sum")
) {
  # 1. Prepare data and summary method
  stat_fun <- match.fun(match.arg(method))
  
  .check_columns(df, join_by, object = "df")
  .check_columns(sample_meta, c(join_by, group_cols), object = "sample_meta")
  
  # metadata 中匹配键必须唯一，避免 join 后重复计算样本
  if (anyDuplicated(sample_meta[join_by])) {
    stop("Duplicated join keys were found in sample_meta.")
  }
  
  # 2. Select numeric features
  # 默认选择所有数值列，排除匹配键和分组列
  if (is.null(value_cols)) {
    value_cols <- names(df)[vapply(df, is.numeric, logical(1))]
  }
  
  value_cols <- setdiff(value_cols, c(join_by, group_cols))
  
  if (length(value_cols) == 0L) {
    stop("No numeric feature columns were selected.")
  }
  
  .check_columns(df, value_cols, object = "df")
  
  if (!all(vapply(df[value_cols], is.numeric, logical(1)))) {
    stop("All value_cols must be numeric.")
  }
  
  # 3. Match sample metadata
  # 要求 df 中的样本均能匹配到 sample_meta
  unmatched <- dplyr::anti_join(
    df[join_by], sample_meta[join_by], by = join_by
  )
  
  if (nrow(unmatched) > 0L) {
    stop("Some samples in df were not found in sample_meta.")
  }
  
  # 仅保留需要的匹配键、分组列和数值列
  meta <- sample_meta[, unique(c(join_by, group_cols)), drop = FALSE]
  
  df <- df[, unique(c(join_by, value_cols)), drop = FALSE] |>
    dplyr::left_join(meta, by = join_by)
  
  # 4. Aggregate numeric features
  df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(value_cols), \(x) {
          # 整组均为 NA 时保留 NA，避免将全缺失误认为 0
          if (all(is.na(x))) { 
            NA_real_
          } else {
            stat_fun(x, na.rm = TRUE)
          }
        }
      ),
      .groups = "drop"
    )
}
