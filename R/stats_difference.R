#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20220101, 20261130 ####

# 20220601: support Wilcoxon rank-sum, one-way ANOVA, and Student's t-test.
# 20231204: replace loops in diff_test_profile() with purrr::map_dfr().
# 20250404: standardize argument names and update iteration methods.
# 20250908: integrate difference_analysis() and reorganize the script.
# 20250915: simplify statistical functions using formula-based interfaces.
# 20251013: separate statistical testing and abundance estimation scales.
# 20260523: add calcu_empirical_p().
# 20260916: standardize script metadata, function sections, documentation,
#           and naming style.
# 20260923: clarify metadata argument names and remove Chinese text
#           from Roxygen documentation.
# 20261102: refine P-value calculation functions.
# 20261112: update difference_analysis().
# 20261130: standardize function names, reuse internal utilities,
#           and refine documentation and code formatting.

#### .replace_nonpositive 20261130 ####

# 使用 feature 特异性伪值替换非正值
#
# profile      : 行为 feature、列为 sample 的数值矩阵
# pseudo_factor: 当前 feature 最小正值的倍数
# replace_na   : 是否同时替换 NA、NaN 和 Inf 等非有限值
#
# 当 feature 不包含有限正值时，使用全局最小正值。
# 如果整个矩阵均不存在有限正值，则使用固定值 1e-12。

.replace_nonpositive <- function(
    profile, pseudo_factor = 0.5, replace_na = TRUE
) {
  # 1. Prepare profile
  profile <- as.matrix(profile)
  result <- profile
  
  positive <- result[is.finite(result) & result > 0]
  global_min <- if (length(positive)) min(positive) else 1e-12
  
  # 2. Replace non-positive values by feature
  for (i in seq_len(nrow(result))) {
    value <- result[i, ]
    positive <- value[is.finite(value) & value > 0]
    
    pseudo <- if (length(positive)) {
      min(positive) * pseudo_factor
    } else {
      global_min * pseudo_factor
    }
    
    if (!is.finite(pseudo) || pseudo <= 0) {
      pseudo <- 1e-12
    }
    
    idx <- if (isTRUE(replace_na)) {
      !is.finite(value) | value <= 0
    } else {
      is.finite(value) & value <= 0
    }
    
    value[idx] <- pseudo
    result[i, ] <- value
  }
  
  return(result)
}


#### add_plab 20261130 ####

# 根据 P 值生成显著性标签
#
# pval  : P 值或校正后的 P 值向量
# format: 显著性标签格式
#   1: "***", "**", "*", "ns"
#   2: "***", "**", "*", ""
#   3: "+",   "**", "*", ""
#
# 缺失 P 值统一返回空字符串。

#' @title Generate Significance Labels from P-values
#' @description Convert numeric P-values into significance labels
#'   using thresholds of 0.001, 0.01, and 0.05.
#' @param pval A numeric vector of raw or adjusted P-values.
#' @param format An integer specifying the significance label format:
#'   \describe{
#'     \item{1}{`"***"`, `"**"`, `"*"`, `"ns"`.}
#'     \item{2}{`"***"`, `"**"`, `"*"`, `""` (default).}
#'     \item{3}{`"+"`, `"**"`, `"*"`, `""`.}
#'   }
#' @details Missing values are converted to empty strings.
#' @return A character vector of significance labels.
#' @export

add_plab <- function(pval, format = 2) {
  labs <- switch(
    as.character(format),
    "1" = c("***", "**", "*", "ns"),
    "2" = c("***", "**", "*", ""),
    "3" = c("+", "**", "*", ""),
    stop("format must be 1, 2, or 3.")
  )
  
  label <- cut(
    pval,
    breaks = c(0, 0.001, 0.01, 0.05, Inf),
    labels = labs,
    include.lowest = TRUE
  ) |>
    as.character()
  
  label[is.na(label)] <- ""
  
  return(label)
}

#### calc_empirical_p 20261130 ####

# 计算经验 P 值及标准化效应量 SES
#
# obs        : 观测统计量
# random     : 随机化产生的零分布统计量
# alternative: 检验方向
#   auto     : 根据观测值与零分布均值的关系选择单侧检验
#   greater  : 右尾检验
#   less     : 左尾检验
#   two.sided: 双侧检验
# simplify   : 是否将结果转换为 data.frame
#
# 使用 +1 校正计算经验 P 值。

#' @title Calculate Empirical P-values
#' @description Calculate empirical P-values and standardized
#'   effect sizes (SES) from a randomization null distribution.
#' @param obs A single observed numeric statistic.
#' @param random Numeric vector of randomized statistics.
#' @param alternative Alternative hypothesis: "auto", "greater",
#'   "less", or "two.sided".
#'   "auto" selects the tail based on the observed statistic
#'   relative to the null mean.
#' @param simplify Whether to return a data frame instead of a list.
#' @return A list or data frame containing the observed statistic,
#'   null mean, SES, empirical P-value, and test direction.
#' @export

calcu_empirical_p <- function(
  obs, random, alternative = c("auto", "greater", "less", "two.sided"),
  simplify = FALSE
) {
  # 1. Check input
  alternative <- match.arg(alternative)
  
  if (!is.numeric(obs) || length(obs) != 1L) {
    stop("obs must be a single numeric value.")
  }
  
  if (!is.numeric(random)) {
    stop("random must be a numeric vector.")
  }
  
  # 2. Prepare null distribution
  random <- random[is.finite(random)]
  n <- length(random)
  
  if (!is.finite(obs) || n == 0L) {
    result <- list(
      observed = obs,
      random_mean = NA_real_,
      SES = NA_real_,
      pval = NA_real_,
      side = NA_character_
    )
    
    if (isTRUE(simplify)) {
      result <- as.data.frame(result, check.names = FALSE)
    }
    
    return(result)
  }
  
  random_mean <- mean(random)
  
  # 3. Calculate empirical P-value
  if (alternative == "auto") {
    alternative <- if (obs >= random_mean) "greater" else "less"
  }
  
  pval <- switch(
    alternative,
    greater = (sum(random >= obs) + 1) / (n + 1),
    less = (sum(random <= obs) + 1) / (n + 1),
    two.sided = {
      p_greater <- (sum(random >= obs) + 1) / (n + 1)
      p_less <- (sum(random <= obs) + 1) / (n + 1)
      min(1, 2 * min(p_greater, p_less))
    }
  )
  
  # 4. Calculate standardized effect size
  sd_random <- stats::sd(random)
  
  ses <- if (is.finite(sd_random) && sd_random > 0) {
    (obs - random_mean) / sd_random
  } else {
    NA_real_
  }
  
  # 5. Format output
  result <- list(
    observed = obs,
    random_mean = random_mean,
    SES = ses,
    pval = pval,
    side = alternative
  )
  
  if (isTRUE(simplify)) {
    result <- as.data.frame(result, check.names = FALSE)
  }
  
  return(result)
}


#### calc_pairwise_p 20261130 ####

# 根据 formula 进行两两差异检验
#
# data     : 包含数值及分组信息的数据框
# formula  : response ~ group 形式的公式
# method   : wilcox / t
# var_equal: t 检验是否假设方差齐性
# ...      : 传递给相应统计检验函数的额外参数
#
# 对所有分组执行两两比较，并进行 BH 多重检验校正。

#' @title Calculate Pairwise P-values
#' @description Perform pairwise statistical tests between
#'   independent groups.
#' @param data A data frame containing response and grouping variables.
#' @param formula A two-sided formula, e.g. value ~ group.
#' @param method Statistical test: "wilcox" or "t".
#' @param var_equal Whether the t-test assumes equal variances.
#' @param ... Additional arguments passed to the statistical test.
#' @return A data frame containing pairwise test results and
#'   BH-adjusted P-values.
#' @export

calc_pairwise_p <- function(
    data, formula, method = c("wilcox", "t"), var_equal = FALSE, ...
) {
  # 1. Check input
  method <- match.arg(method)
  
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !is.symbol(formula[[2L]]) || !is.symbol(formula[[3L]])) {
    stop("formula must be in the form: response ~ group.")
  }
  
  response <- as.character(formula[[2L]])
  group <- as.character(formula[[3L]])
  
  .check_columns(data, c(response, group), object = "data")
  
  if (!is.numeric(data[[response]])) {
    stop("Response variable must be numeric.")
  }
  
  # 2. Prepare data
  data <- data |>
    dplyr::filter(
      is.finite(.data[[response]]),
      !is.na(.data[[group]])
    )
  
  data[[group]] <- droplevels(factor(data[[group]]))
  group_level <- levels(data[[group]])
  
  if (length(group_level) < 2L) {
    stop("At least two groups are required.")
  }
  
  comparison <- utils::combn(
    group_level, 2, simplify = FALSE
  )
  
  method_name <- switch(
    method,
    wilcox = "Wilcoxon rank-sum test",
    t = if (var_equal) "Student's t-test" else "Welch t-test"
  )
  
  # 3. Perform pairwise tests
  result <- purrr::map_dfr(comparison, \(x) {
    pair_df <- data[
      data[[group]] %in% x, , drop = FALSE
    ]
    
    pair_df[[group]] <- droplevels(pair_df[[group]])
    
    n1 <- sum(pair_df[[group]] == x[1])
    n2 <- sum(pair_df[[group]] == x[2])
    
    # 保留检验失败的比较，并将 P 值设为 NA
    test <- tryCatch(
      suppressWarnings(
        switch(
          method,
          wilcox = stats::wilcox.test(
            formula, data = pair_df, ...
          ),
          t = stats::t.test(
            formula, data = pair_df, var.equal = var_equal, ...
          )
        )
      ),
      error = \(e) {
        warning(
          paste(x, collapse = " vs "), ": ",
          conditionMessage(e), call. = FALSE
        )
        NULL
      }
    )
    
    data.frame(
      comparison = paste(x, collapse = "_vs_"),
      group1 = x[1],
      group2 = x[2],
      n1 = n1,
      n2 = n2,
      pval = if (is.null(test)) NA_real_ else test$p.value,
      method = method_name
    )
  })
  
  # 4. Multiple testing correction
  result <- result |>
    dplyr::mutate(
      padj = stats::p.adjust(pval, method = "BH"),
      .after = "pval"
    )
  
  return(result)
}


#### calc_group_p 20261130 ####

# 根据 formula 进行整体组间差异检验
#
# data     : 包含数值及分组信息的数据框
# formula  : response ~ group 形式的公式
# method   : kruskal / anova
# var_equal: ANOVA 是否假设方差齐性
# ...      : 传递给相应统计检验函数的额外参数

#' @title Calculate Overall Group P-values
#' @description Perform overall statistical tests between
#'   independent groups.
#' @param data A data frame containing response and grouping variables.
#' @param formula A two-sided formula, e.g. value ~ group.
#' @param method Statistical test: "kruskal" or "anova".
#' @param var_equal Whether ANOVA assumes equal variances.
#' @param ... Additional arguments passed to the statistical test.
#' @return A data frame containing the overall test result.
#' @export

calc_group_p <- function(
    data, formula, method = c("kruskal", "anova"), var_equal = FALSE, ...
) {
  # 1. Check input
  method <- match.arg(method)
  
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !is.symbol(formula[[2L]]) || !is.symbol(formula[[3L]])) {
    stop("formula must be in the form: response ~ group.")
  }
  
  response <- as.character(formula[[2L]])
  group <- as.character(formula[[3L]])
  
  .check_columns(data, c(response, group), object = "data")
  
  if (!is.numeric(data[[response]])) {
    stop("Response variable must be numeric.")
  }
  
  # 2. Prepare data
  data <- data |>
    dplyr::filter(
      is.finite(.data[[response]]),
      !is.na(.data[[group]])
    )
  
  data[[group]] <- droplevels(factor(data[[group]]))
  
  n_groups <- nlevels(data[[group]])
  n <- nrow(data)
  
  if (n_groups < 2L) {
    stop("At least two groups are required.")
  }
  
  method_name <- switch(
    method,
    kruskal = "Kruskal-Wallis test",
    anova = if (var_equal) "One-way ANOVA" else "Welch ANOVA"
  )
  
  # 3. Perform overall group test
  test <- tryCatch(
    suppressWarnings(
      switch(
        method,
        kruskal = stats::kruskal.test(
          formula, data = data, ...
        ),
        anova = stats::oneway.test(
          formula, data = data, var.equal = var_equal, ...
        )
      )
    ),
    error = \(e) {
      warning(
        "Statistical test failed: ",
        conditionMessage(e), call. = FALSE
      )
      NULL
    }
  )
  
  # 4. Format output
  statistic <- if (is.null(test)) {
    NA_real_
  } else {
    unname(test$statistic)
  }
  
  df1 <- if (is.null(test)) {
    NA_real_
  } else {
    unname(test$parameter[1])
  }
  
  df2 <- if (is.null(test) || length(test$parameter) < 2L) {
    NA_real_
  } else {
    unname(test$parameter[2])
  }
  
  pval <- if (is.null(test)) NA_real_ else test$p.value
  
  result <- data.frame(
    response = response,
    group = group,
    n_groups = n_groups,
    n = n,
    statistic = statistic,
    df1 = df1,
    df2 = df2,
    pval = pval,
    method = method_name
  )
  
  return(result)
}

#### calc_pairwise_p_profile 20261130 ####

# 对 profile 中每个 feature 执行两两差异检验
#
# profile     : 行为 feature、列为 sample 的丰度表
# sample_meta : 样本分组信息表
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# comparison  : 比较组向量或比较组 list，NULL 时执行所有两两比较
# method      : wilcox / t
# var_equal   : t 检验是否假设方差齐性
# progress    : 是否显示进度条
# ...         : 传递给 calc_pairwise_p() 的额外参数
#
# 所有 feature 和所有指定比较的 P 值统一进行 BH 校正。

#' @title Calculate Pairwise P-values for a Feature Profile
#' @description Perform pairwise statistical tests for each feature
#'   in a feature-by-sample matrix.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param comparison A pair of groups or a list of group pairs.
#'   NULL performs all pairwise comparisons.
#' @param method Statistical test: "wilcox" or "t".
#' @param var_equal Whether the t-test assumes equal variances.
#' @param progress Whether to display a progress bar.
#' @param ... Additional arguments passed to `calc_pairwise_p()`.
#' @return A data frame containing feature-wise pairwise test results,
#'   with BH-adjusted P-values across all tests.
#' @export

calc_pairwise_p_profile <- function(
    profile, sample_meta, sample_col = "sample", group_col = "group",
    comparison = NULL, method = c("wilcox", "t"),
    var_equal = FALSE, progress = TRUE, ...
) {
  # 1. Prepare profile and metadata
  method <- match.arg(method)
  
  aligned <- .align_profile_meta(
    profile, sample_meta, sample_col
  )
  
  profile <- .check_profile(aligned$profile)
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  group_vec <- sample_meta[[group_col]]
  
  if (anyNA(group_vec)) {
    stop("Missing group labels found in sample_meta.")
  }
  
  group_level <- if (is.factor(group_vec)) {
    levels(droplevels(group_vec))
  } else {
    unique(as.character(group_vec))
  }
  
  group_vec <- as.character(group_vec)
  features <- rownames(profile)
  
  if (length(group_level) < 2L) {
    stop("At least two groups are required.")
  }
  
  # 2. Prepare comparisons
  if (is.null(comparison)) {
    comparison <- utils::combn(
      group_level, 2, simplify = FALSE
    )
  } else if (!is.list(comparison)) {
    comparison <- list(comparison)
  }
  
  check_ok <- vapply(
    comparison,
    \(x) length(x) == 2L && !anyNA(x) &&
      length(unique(x)) == 2L && all(x %in% group_level),
    logical(1)
  )
  
  if (!length(comparison) || !all(check_ok)) {
    stop("comparison must contain pairs of distinct valid groups.")
  }
  
  method_name <- switch(
    method,
    wilcox = "Wilcoxon rank-sum test",
    t = if (var_equal) "Student's t-test" else "Welch t-test"
  )
  
  min_n <- if (method == "t") 2L else 1L
  
  # 3. Perform feature-wise pairwise tests
  result <- purrr::map_dfr(comparison, \(x) {
    idx <- group_vec %in% x
    
    purrr::map_dfr(features, \(f) {
      test_df <- data.frame(
        value = as.numeric(profile[f, idx]),
        group = factor(group_vec[idx], levels = x)
      )
      
      n1 <- sum(
        is.finite(test_df$value) & test_df$group == x[1]
      )
      
      n2 <- sum(
        is.finite(test_df$value) & test_df$group == x[2]
      )
      
      # 样本量不足时保留 feature，但不执行统计检验
      if (min(n1, n2) < min_n) {
        test <- data.frame(
          comparison = paste(x, collapse = "_vs_"),
          group1 = x[1],
          group2 = x[2],
          n1 = n1,
          n2 = n2,
          pval = NA_real_,
          method = method_name
        )
      } else {
        test <- calc_pairwise_p(
          test_df, value ~ group,
          method = method, var_equal = var_equal, ...
        )
      }
      
      test |>
        dplyr::select(-dplyr::any_of("padj")) |>
        dplyr::mutate(name = f, .before = 1)
      
    }, .progress = progress)
  })
  
  # 4. Multiple testing correction
  result <- result |>
    dplyr::mutate(
      padj = stats::p.adjust(pval, method = "BH"),
      .after = "pval"
    ) |>
    dplyr::arrange(name, comparison)
  
  return(result)
}


#### calc_group_p_profile 20261130 ####

# 对 profile 中每个 feature 执行整体组间差异检验
#
# profile     : 行为 feature、列为 sample 的丰度表
# sample_meta : 样本分组信息表
# sample_col  : 样本 ID 列名
# group_col   : 样本分组列名
# method      : kruskal / anova
# var_equal   : ANOVA 是否假设方差齐性
# progress    : 是否显示进度条
# ...         : 传递给 calc_group_p() 的额外参数
#
# 所有 feature 的 P 值统一进行 BH 多重检验校正。

#' @title Calculate Overall Group P-values for a Feature Profile
#' @description Perform overall group tests for each feature
#'   in a feature-by-sample matrix.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param method Statistical test: "kruskal" or "anova".
#' @param var_equal Whether ANOVA assumes equal variances.
#' @param progress Whether to display a progress bar.
#' @param ... Additional arguments passed to `calc_group_p()`.
#' @return A data frame containing feature-wise overall tests,
#'   with BH-adjusted P-values across all features.
#' @export

calc_group_p_profile <- function(
    profile, sample_meta, sample_col = "sample", group_col = "group",
    method = c("kruskal", "anova"), var_equal = FALSE, progress = TRUE, ...
) {
  # 1. Prepare profile and metadata
  method <- match.arg(method)
  
  aligned <- .align_profile_meta(
    profile, sample_meta, sample_col
  )
  
  profile <- .check_profile(aligned$profile)
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  group_vec <- sample_meta[[group_col]]
  
  if (anyNA(group_vec)) {
    stop("Missing group labels found in sample_meta.")
  }
  
  features <- rownames(profile)
  
  method_name <- switch(
    method,
    kruskal = "Kruskal-Wallis test",
    anova = if (var_equal) "One-way ANOVA" else "Welch ANOVA"
  )
  
  # 2. Perform feature-wise overall group tests
  result <- purrr::map_dfr(features, \(f) {
    test_df <- data.frame(
      value = as.numeric(profile[f, ]),
      group = group_vec
    )
    
    valid <- is.finite(test_df$value)
    n_group <- table(as.character(test_df$group[valid]))
    
    # 判断有效样本是否满足统计检验要求
    insufficient <- length(n_group) < 2L ||
      (method == "anova" && (
        if (var_equal) {
          sum(n_group) <= length(n_group)
        } else {
          any(n_group < 2L)
        }
      ))
    
    if (insufficient) {
      test <- data.frame(
        response = "value",
        group = "group",
        n_groups = length(n_group),
        n = sum(valid),
        statistic = NA_real_,
        df1 = NA_real_,
        df2 = NA_real_,
        pval = NA_real_,
        method = method_name
      )
    } else {
      test <- calc_group_p(
        test_df, value ~ group,
        method = method, var_equal = var_equal, ...
      )
    }
    
    dplyr::mutate(test, name = f, .before = 1)
    
  }, .progress = progress)
  
  # 3. Multiple testing correction
  result <- result |>
    dplyr::mutate(
      padj = stats::p.adjust(pval, method = "BH"),
      .after = "pval"
    ) |>
    dplyr::arrange(pval)
  
  return(result)
}


#### difference_analysis 20261130 ####

# 对 profile 执行差异分析
#
# profile      : 行为 feature、列为 sample 的丰度表
# sample_meta  : 样本分组信息表
# sample_col   : 样本 ID 列名
# group_col    : 样本分组列名
# comparison   : 指定比较组及顺序，支持向量或 list
# input_scale  : 输入数据尺度，raw / log10 / log2
# test_trans   : 统计检验前的转换方法
#                none / log10 / log2 / sqrt / ra / clr
# fc_method    : FC 计算方法，arithmetic / geometric
# method       : 差异检验方法，wilcox / t
# exact        : 是否使用 Wilcoxon 精确检验
# var_equal    : t 检验是否假设方差齐性
# min_abundance: 计算 prevalence 时的最低丰度阈值
# fc_pseudo    : 算术均值 FC 计算时使用的伪值
# pseudo_factor: feature 最小正值的倍数，用于 log 转换
# detailed     : 是否返回分析设置
# progress     : 是否显示进度条
# digits       : 输出丰度及 FC 指标的小数位数
# ...          : 传递给统计检验函数的额外参数
#
# comparison 中第一个分组为 FC 的分子，第二个分组为分母。
# 统计检验的数据尺度与 FC 计算的数据尺度相互独立。
# 缺失值不自动填补，计算 prevalence 时视为未检出。
# 所有 feature 和所有指定比较的 P 值统一进行 BH 校正。

# 推荐用法示例：
# 1. 微生物相对丰度，Wilcoxon 检验
# result <- difference_analysis(
#   profile_ra, sample_meta, comparison = c('Treat', 'Control'),
#   input_scale = 'raw', test_trans = 'none', fc_method = 'arithmetic',
#   method = 'wilcox', fc_pseudo = 1e-6
# )
# 2. 微生物相对丰度，log10 转换后 Welch t-test
# res_micro_t <- difference_analysis(
#   profile, sample_meta, comparison = c('Treat', 'Control'),
#   input_scale = 'raw', test_trans = 'log10', fc_method = 'arithmetic',
#   method = 't', var_equal = FALSE, fc_pseudo = 1e-6
# )
# 3. 代谢组原始 peak area / intensity，log10 转换后 Welch t-test，
#    FC 使用几何均值倍数
# res_meta_raw <- difference_analysis(
#   profile, sample_meta, comparison = c('DSS', 'Control'),
#   input_scale = 'raw', test_trans = 'log10', fc_method = 'geometric',
#   method = 't', var_equal = FALSE, log_pseudo_factor = 0.5
# )
# 4. 代谢组已经 log10 转换后的 intensity
# res_meta_log10 <- difference_analysis(
#   profile, sample_meta, comparison = c('DSS', 'Control'),
#   input_scale = 'log10', test_trans = 'none', fc_method = 'geometric',
#   method = 't', var_equal = FALSE
# )
# 注意事项：
# 1. comparison 的顺序决定 FC 方向：comparison = c('A', 'B') 时，FC = A / B
# 2. 微生物相对丰度是组成型数据，mean RA FC 适合作为描述性指标，不应过度解释为绝对丰度变化。
#    如果需要更严格的组成型差异分析，可结合 ANCOM-BC、ALDEx2、MaAsLin 或 LinDA 等方法。
# 3. 代谢组数据如果已经 log10 转换，不能直接用 log10 均值相除计算 FC。
#    推荐使用：FC = 10^(mean_log10_group1 - mean_log10_group2)
# 4. 差异检验使用的数据尺度和 FC 使用的数据尺度可以不同。
#    例如代谢组常用 log10 数据做 t-test，但 FC 用几何均值倍数解释。
# 5. z-score 数据不适合用于 FC 计算，也不建议作为差异检验的原始输入。
# 6. 输入数据中的 NA 不会自动填补；仅在 log 转换时处理非正值。
# 7. prevalence = 组内丰度 > min_abundance 的样本比例，NA 视为未检出。
# 8. 全零特征（raw）或全缺失特征（log）在各比较中独立过滤。
# 9. 所有特征、所有指定比较的 P 值统一使用 BH 校正。
# 10. test_trans 与 fc_method 相互独立，检验尺度不一定是 FC 尺度。

#' @title Differential Analysis of Feature Profiles
#' @description Calculate mean abundance, prevalence, fold change,
#'   log2 fold change, and pairwise P-values for feature profiles.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Column containing sample identifiers.
#' @param group_col Column containing sample groups.
#' @param comparison A required group pair or list of group pairs.
#'   The first group is the numerator of the fold change.
#' @param input_scale Input data scale: "raw", "log10", or "log2".
#' @param test_trans Transformation for statistical testing:
#'   "none", "log10", "log2", "sqrt", "ra", or "clr".
#' @param fc_method Fold-change calculation: "arithmetic" or "geometric".
#' @param method Statistical test: "wilcox" or "t".
#' @param exact Whether to use an exact Wilcoxon test.
#' @param var_equal Whether the t-test assumes equal variances.
#' @param min_abundance Abundance threshold for prevalence calculation.
#' @param fc_pseudo Pseudocount added for arithmetic fold changes.
#' @param pseudo_factor Multiplier of the feature-specific minimum
#'   positive value used for logarithmic transformations and
#'   geometric fold changes.
#' @param detailed Whether to include analysis settings in the output.
#' @param progress Whether to display a progress bar.
#' @param digits Number of decimal places for abundance, prevalence,
#'   and fold-change statistics.
#' @param ... Additional arguments passed to the statistical test.
#' @return A data frame containing feature-wise abundance, prevalence,
#'   fold change, P-values, and BH-adjusted P-values across all tests.
#' @export

difference_analysis <- function(
    profile, sample_meta, sample_col = "sample", group_col = "group",
    comparison, input_scale = c("raw", "log10", "log2"),
    test_trans = c("none", "log10", "log2", "sqrt", "ra", "clr"),
    fc_method = c("arithmetic", "geometric"), method = c("wilcox", "t"),
    exact = NULL, var_equal = FALSE, min_abundance = 0, fc_pseudo = 1e-6,
    pseudo_factor = 0.5, detailed = FALSE, progress = TRUE, digits = 6, ...
) {
  # 1. Prepare profile and metadata
  input_scale <- match.arg(input_scale)
  test_trans <- match.arg(test_trans)
  fc_method <- match.arg(fc_method)
  method <- match.arg(method)
  
  aligned <- .align_profile_meta(
    profile, sample_meta, sample_col
  )
  
  profile <- .check_profile(aligned$profile)
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  group_vec <- sample_meta[[group_col]]
  
  if (anyNA(group_vec)) {
    stop("Missing group labels found in sample_meta.")
  }
  
  group_level <- if (is.factor(group_vec)) {
    levels(droplevels(group_vec))
  } else {
    unique(as.character(group_vec))
  }
  
  group_vec <- as.character(group_vec)
  
  if (length(group_level) < 2L) {
    stop("At least two groups are required.")
  }
  
  # 2. Prepare comparisons
  if (missing(comparison) || is.null(comparison)) {
    stop("comparison must be specified.")
  }
  
  if (!is.list(comparison)) {
    comparison <- list(comparison)
  }
  
  check_ok <- vapply(
    comparison,
    \(x) length(x) == 2L && !anyNA(x) &&
      length(unique(x)) == 2L && all(x %in% group_level),
    logical(1)
  )
  
  if (!length(comparison) || !all(check_ok)) {
    stop("comparison must contain pairs of distinct valid groups.")
  }
  
  # 3. Perform differential analysis
  result <- purrr::map_dfr(comparison, \(x) {
    idx <- group_vec %in% x
    mat_input <- profile[, idx, drop = FALSE]
    
    # 根据输入尺度过滤无有效信息的 feature
    keep <- if (input_scale == "raw") {
      rowSums(is.finite(mat_input) & mat_input != 0) > 0
    } else {
      rowSums(is.finite(mat_input)) > 0
    }
    
    mat_input <- mat_input[keep, , drop = FALSE]
    
    if (nrow(mat_input) == 0L) {
      stop(
        "No features left for comparison: ",
        paste(x, collapse = "_vs_")
      )
    }
    
    features <- rownames(mat_input)
    pair_group <- group_vec[idx]
    
    # 4. Recover raw-scale abundances
    mat_raw <- switch(
      input_scale,
      raw = mat_input,
      log10 = 10^mat_input,
      log2 = 2^mat_input
    )
    
    # 5. Prepare abundance matrix for statistical testing
    mat_test <- mat_input
    
    if (test_trans != "none") {
      mat_test <- mat_raw
      
      if (test_trans == "ra") {
        library_size <- colSums(mat_test, na.rm = TRUE)
        library_size[library_size == 0] <- NA_real_
        
        mat_test <- sweep(
          mat_test, 2, library_size, "/"
        )
      }
      
      if (test_trans == "sqrt") {
        if (any(mat_test < 0, na.rm = TRUE)) {
          stop("sqrt transformation requires nonnegative values.")
        }
        
        mat_test <- sqrt(mat_test)
      }
      
      if (test_trans %in% c("log10", "log2", "clr")) {
        mat_test <- .replace_nonpositive(
          mat_test, pseudo_factor, replace_na = FALSE
        )
        
        mat_test <- switch(
          test_trans,
          log10 = log10(mat_test),
          log2 = log2(mat_test),
          clr = {
            log_mat <- log(mat_test)
            
            sweep(
              log_mat, 2,
              colMeans(log_mat, na.rm = TRUE), "-"
            )
          }
        )
      }
    }
    
    # 6. Perform feature-wise statistical tests
    pair_meta <- data.frame(
      sample = colnames(mat_test),
      group = factor(pair_group, levels = x)
    )
    
    if (method == "wilcox") {
      difference <- calc_pairwise_p_profile(
        profile = mat_test, sample_meta = pair_meta,
        comparison = x, method = method, exact = exact,
        progress = progress, ...
      )
    } else {
      difference <- calc_pairwise_p_profile(
        profile = mat_test, sample_meta = pair_meta,
        comparison = x, method = method, var_equal = var_equal,
        progress = progress, ...
      )
    }
    
    difference <- difference |>
      dplyr::select(name, pval, method)
    
    # 7. Calculate mean abundance and fold change
    idx1 <- pair_group == x[1]
    idx2 <- pair_group == x[2]
    
    if (fc_method == "arithmetic") {
      avg_ab1 <- rowMeans(
        mat_raw[, idx1, drop = FALSE], na.rm = TRUE
      )
      
      avg_ab2 <- rowMeans(
        mat_raw[, idx2, drop = FALSE], na.rm = TRUE
      )
      
      FC <- (avg_ab1 + fc_pseudo) / (avg_ab2 + fc_pseudo)
      log2FC <- log2(FC)
    }
    
    if (fc_method == "geometric") {
      mat_fc <- .replace_nonpositive(
        mat_raw, pseudo_factor, replace_na = FALSE
      )
      
      mat_log2 <- log2(mat_fc)
      
      mean_log2_1 <- rowMeans(
        mat_log2[, idx1, drop = FALSE], na.rm = TRUE
      )
      
      mean_log2_2 <- rowMeans(
        mat_log2[, idx2, drop = FALSE], na.rm = TRUE
      )
      
      avg_ab1 <- 2^mean_log2_1
      avg_ab2 <- 2^mean_log2_2
      
      log2FC <- mean_log2_1 - mean_log2_2
      FC <- 2^log2FC
    }
    
    # 8. Calculate prevalence
    prev_mat <- is.finite(mat_raw) & mat_raw > min_abundance
    
    prev1 <- rowMeans(prev_mat[, idx1, drop = FALSE])
    prev2 <- rowMeans(prev_mat[, idx2, drop = FALSE])
    
    # 9. Combine abundance and statistical results
    output <- data.frame(
      name = features,
      comparison = paste(x, collapse = "_vs_"),
      avg_ab1 = avg_ab1,
      avg_ab2 = avg_ab2,
      prev1 = prev1,
      prev2 = prev2,
      FC = FC,
      log2FC = log2FC,
      check.names = FALSE
    )
    
    if (isTRUE(detailed)) {
      output <- output |>
        dplyr::mutate(
          input_scale = input_scale,
          test_trans = test_trans,
          fc_method = fc_method
        )
    }
    
    dplyr::left_join(output, difference, by = "name")
  })
  
  # 10. Multiple testing correction and output formatting
  result <- result |>
    dplyr::mutate(
      padj = stats::p.adjust(pval, method = "BH"),
      .after = "pval"
    ) |>
    dplyr::mutate(
      dplyr::across(
        c(avg_ab1, avg_ab2, prev1, prev2, FC, log2FC),
        \(value) round(value, digits)
      )
    ) |>
    dplyr::arrange(name, comparison)
  
  return(result)
}
