#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20220101, 20261102 ####

# 20220601: 可选择'wilcox rank-sum','one-way anova','student's t test'三种方法做差异分析；
# 20231204: 修改diff_test_profile函数中的for循环，使用purrr::map_dfr，速度上稍微快一丢丢。
# 20250404: 修改部分参数名称，sig <- filter_by_pval, xx_colnames <- xx_rename，使用 map_xx 代替 for循环，加速计算速度
# 20250908: 合并difference_analysis, 改本脚本名称为calcu_difference.R
# 20250915: 更新部分函数，简化函数，使用formula代替分组文件
# 20251013: 更新difference_analysis，计算P与丰度估计使用的数据是否转换要分开；
# 20260523: add new function 'calcu_empirical_p()'
# 20260916: standardize script metadata, function sections, documentation, and naming style.
# 20260923: clarify metadata argument names and remove Chinese text from Roxygen documentation.
# 20261102: update some details of calcu_xxx_p() functions.

#### .replace_nonpositive 20261102 ####

# Replace nonpositive values using feature-specific pseudocounts.
# replace_na = TRUE  : 同时替换 NA、NaN、Inf 等非有限值
# replace_na = FALSE : 仅替换有限的非正值，保留缺失及非有限值

.replace_nonpositive <- function(
  profile, pseudo_factor = 0.5, replace_na = TRUE
) {
  profile <- as.matrix(profile)
  result <- profile
  
  positive <- result[is.finite(result) & result > 0]
  global_min <- if (length(positive)) min(positive) else 1e-12
  
  for (i in seq_len(nrow(result))) {
    value <- result[i, ]
    positive <- value[is.finite(value) & value > 0]
    
    pseudo <- if (length(positive)) {
      min(positive) * pseudo_factor
    } else {
      global_min * pseudo_factor
    }

    if (!is.finite(pseudo) || pseudo <= 0) pseudo <- 1e-12
    
    idx <- if (replace_na) {
      !is.finite(value) | value <= 0
    } else {
      is.finite(value) & value <= 0
    }
    
    value[idx] <- pseudo
    result[i, ] <- value
  }
  
  result
}


#### add_plab 20261102 ####

#' @title Generate Significance Labels from P-values
#' @description
#' Convert numeric p-values into significance labels using predefined
#' thresholds (0.001, 0.01, and 0.05). Three labeling formats are supported.
#' @param pval A numeric vector of p-values (also for p-adjusted values).
#' @param format An integer specifying the significance label format:
#'   \describe{
#'     \item{1}{`"***"`, `"**"`, `"*"`, `"ns"`.}
#'     \item{2}{`"***"`, `"**"`, `"*"`, `""` (default).}
#'     \item{3}{`"+"`, `"**"`, `"*"`, `""`.}
#'   }
#' @details
#' Missing values (`NA`) are converted to empty strings.
#' @return A character vector of significance labels with the same
#'   length as `pval`.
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
  
  label
}

#### calcu_empirical_p 20261102 ####

# 计算经验 P 值和标准化效应量 SES
# obs: 观测值
# random: 随机 null 分布
# alternative:
#   auto: obs >= random mean 时右尾，否则左尾
#   greater: P(random >= obs)
#   less:  P(random <= obs)
#   two.sided: 双尾经验 P 值

#' @title Calculate Empirical P-values
#' @description Calculate empirical P-values and standardized effect sizes
#'   (SES) based on a randomization null distribution.
#' @param obs A single observed numeric statistic.
#' @param random Numeric vector of randomized statistics.
#' @param alternative Alternative hypothesis: "auto", "greater",
#'   "less", or "two.sided". "auto" selects the tail based on
#'   the observed statistic relative to the null mean.
#' @param simplify Whether to return a data frame instead of a list.
#' @return A list or data frame containing the observed statistic,
#'   null mean, SES, empirical P-value, and test direction.
#' @export

calcu_empirical_p <- function(
  obs, random, alternative = c("auto", "greater", "less", "two.sided"),
  simplify = FALSE
) {
  alternative <- match.arg(alternative)

  # 1. Check input
  if (!is.numeric(obs) || length(obs) != 1L) {
    stop("obs must be a single numeric value.")
  }
  
  if (!is.numeric(random)) {
    stop("random must be a numeric vector.")
  }
  
  # 2. Prepare data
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
  
  # 3. Calculate empirical P-value
  random_mean <- mean(random, na.rm = TRUE)

  if (alternative == "auto") {
    alternative <- if (obs >= random_mean) "greater" else "less"
  }
  
  pval <- switch(
    alternative,
    greater = (sum(random >= obs, na.rm = TRUE) + 1) / (n + 1),
    less    = (sum(random <= obs, na.rm = TRUE) + 1) / (n + 1),
    two.sided = {
      p_greater <- (sum(random >= obs, na.rm = TRUE) + 1) / (n + 1)
      p_less    <- (sum(random <= obs, na.rm = TRUE) + 1) / (n + 1)
      min(1, 2 * min(p_greater, p_less))
    }
  )
  
  # 4. Calculate standardized effect size
  sd_random <- stats::sd(random, na.rm = TRUE)
  ses <- if (is.finite(sd_random) && sd_random > 0) {
    (obs - random_mean) / sd_random
  } else {
    NA_real_
  }
  
  # 5. Extract results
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

  result
}


#### calcu_pairwise_p 20261102 ####

# 根据 formula 进行两两差异检验
# data: 数据框
# formula: value ~ group
# method: wilcox / anova / t
# var_equal: t 检验是否假设方差齐性
# add_plab: 是否添加显著性标签

#' @title Calculate Pairwise P-values
#' @description Perform pairwise statistical tests between independent groups.
#' @param data A data frame containing response and grouping variables.
#' @param formula A two-sided formula, e.g. value ~ group.
#' @param method Statistical test: "wilcox" or "t".
#' @param var_equal Whether the t-test assumes equal variances.
#' @param ... Additional arguments passed to the statistical test.
#' @return A data frame containing pairwise test results.
#' @export

calcu_pairwise_p <- function(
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

  if (!all(c(response, group) %in% names(data))) {
    stop("Variables in formula were not found in data.")
  }
  
  if (!is.numeric(data[[response]])) {
    stop("Response variable must be numeric.")
  }
  
  # 2. Prepare data
  data <- data |> 
    dplyr::filter(is.finite(.data[[response]]), !is.na(.data[[group]]))
  
  data[[group]] <- droplevels(factor(data[[group]]))
  
  group_level <- levels(data[[group]])
  
  if (length(group_level) < 2) {
    stop("At least two groups are required.")
  }
  
  comparison <- utils::combn(group_level, 2, simplify = FALSE)
  
  # 3. Statistical test
  method_name <- switch(
    method, 
    wilcox = "Wilcoxon rank-sum test",
    t = if (var_equal) "Student's t-test" else "Welch t-test"
  )
  
  result <- lapply(comparison, \(x) {
    pair_df <- data[as.character(data[[group]]) %in% x, , drop = FALSE]
    pair_df[[group]] <- droplevels(pair_df[[group]])
    n1 <- sum(pair_df[[group]] == x[1])
    n2 <- sum(pair_df[[group]] == x[2])

  # 捕获检验失败，并给出对应的比较信息
  test <- tryCatch(
    suppressWarnings(
      switch(
        method,
        wilcox = stats::wilcox.test(formula, data = pair_df, ...),
        t = stats::t.test(formula, data = pair_df, var.equal = var_equal, ...)
      )
    ),
    error = \(e) {
      warning(
        paste(x, collapse = " vs "), ": ", conditionMessage(e), call. = FALSE
      )
      NULL
    }
  )
  
  data.frame(
    comparison = paste(x, collapse = "_vs_"),
    group1 = x[1], group2 = x[2],
    n1 = n1, n2 = n2,
    pval = if (is.null(test)) NA_real_ else test$p.value,
    method = method_name
  )
})
  
  # 4. Extract results
  dplyr::bind_rows(result) |>
    dplyr::mutate(padj = stats::p.adjust(pval, method = "BH"), .after = "pval")
}

#### calcu_group_p 20261102 ####

#' @title Calculate Overall Group P-values
#' @description Perform overall statistical tests between independent groups.
#' @param data A data frame containing response and grouping variables.
#' @param formula A two-sided formula, e.g. value ~ group.
#' @param method Statistical test: "kruskal" or "anova".
#' @param var_equal Whether ANOVA assumes equal variances.
#' @param ... Additional arguments passed to the statistical test.
#' @return A data frame containing the overall test result.
#' @export

calcu_group_p <- function(
  data, formula, method = c("kruskal", "anova"), var_equal = FALSE, ...
) {
  method <- match.arg(method)
  
  # 1. Check input
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !is.symbol(formula[[2L]]) || !is.symbol(formula[[3L]])) {
    stop("formula must be in the form: response ~ group.")
  }
  
  response <- as.character(formula[[2L]])
  group <- as.character(formula[[3L]])
  
  if (!all(c(response, group) %in% names(data))) {
    stop("Variables in formula were not found in data.")
  }
  
  if (!is.numeric(data[[response]])) {
    stop("Response variable must be numeric.")
  }
  
  # 2. Prepare data
  data <- data |>
    dplyr::filter(is.finite(.data[[response]]), !is.na(.data[[group]]))
  
  data[[group]] <- droplevels(factor(data[[group]]))
  n_groups <- nlevels(data[[group]])
  n <- nrow(data)
  
  if (n_groups < 2L) {
    stop("At least two groups are required.")
  }
  
  # 3. Statistical test
  method_name <- switch(
    method,
    kruskal = "Kruskal-Wallis test",
    anova = if (var_equal) "One-way ANOVA" else "Welch ANOVA"
  )
  
  test <- tryCatch(
    suppressWarnings(
      switch(
        method,
        kruskal = stats::kruskal.test(formula, data = data, ...),
        anova = stats::oneway.test(formula, data = data, 
          var.equal = var_equal, ...
        )
      )
    ),
    error = \(e) {
      warning(
        "Statistical test failed: ", conditionMessage(e), call. = FALSE
      )
      NULL
    }
  )
  
  # 4. Extract results
  statistic = if (is.null(test)) NA_real_ else unname(test$statistic)
  df1 = if (is.null(test)) NA_real_ else unname(test$parameter[1])
  df2 = if (is.null(test) || length(test$parameter) < 2L) {
    NA_real_
  } else {
    unname(test$parameter[2])
  }
  pval = if (is.null(test)) NA_real_ else test$p.value
 
  data.frame(
    response = response, group = group, 
    n_groups = n_groups, n = n,
    statistic = statistic,
    df1 = df1, df2 = df2, pval = pval,
    method = method_name
  )
}

#### calcu_pairwise_p_profile 20261102 ####

#' @title Calculate Pairwise P-values for a Feature Profile
#' @description Perform pairwise statistical tests for each feature
#'   in a feature-by-sample matrix.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Name of the sample identifier column.
#' @param group_col Name of the grouping column.
#' @param comparison A pair of groups or a list of group pairs.
#'   NULL performs all pairwise comparisons.
#' @param method Statistical test: "wilcox" or "t".
#' @param var_equal Whether the t-test assumes equal variances.
#' @param progress Whether to display a progress bar.
#' @param ... Additional arguments passed to calcu_pairwise_p().
#' @return A data frame containing feature-wise pairwise test results,
#'   with BH-adjusted P-values across all tests.
#' @export

calcu_pairwise_p_profile <- function(
  profile, sample_meta, sample_col = "sample", group_col = "group",
  comparison = NULL, method = c("wilcox", "t"), 
  var_equal = FALSE, progress = TRUE, ...
) {
  method <- match.arg(method)
  
  # 1. Prepare data
  aligned <- .align_profile_group(profile, sample_meta, sample_col)
  profile <- aligned$profile
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  if (!all(vapply(profile, is.numeric, logical(1)))) {
    stop("All profile columns must be numeric.")
  }
  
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
    comparison <- utils::combn(group_level, 2, simplify = FALSE)
  } else if (!is.list(comparison)) {
    comparison <- list(comparison)
  }
  
  check_ok <- vapply(
    comparison,
    \(x) length(x) == 2L && !anyNA(x) &&
      length(unique(x)) == 2L && all(x %in% group_level),
    logical(1)
  )
  
  if (length(comparison) == 0L || !all(check_ok)) {
    stop("comparison must contain pairs of distinct valid groups.")
  }
  
  # 3. Statistical tests
  result <- purrr::map_dfr(comparison, \(x) {
    idx <- group_vec %in% x
    
    purrr::map_dfr(
      features, \(f) {
        test_df <- data.frame(
          value = as.numeric(profile[f, idx]),
          group = factor(group_vec[idx], levels = x)
        )
        
        n1 <- sum(is.finite(test_df$value) & test_df$group == x[1])
        n2 <- sum(is.finite(test_df$value) & test_df$group == x[2])
        
        min_n <- if (method == "t") 2L else 1L
        
        if (min(n1, n2) < min_n) {
          test <- data.frame(
            comparison = paste(x, collapse = "_vs_"),
            group1 = x[1], 
            group2 = x[2], 
            n1 = n1,
            n2 = n2,
            pval = NA_real_,
            method = if (method == "wilcox") {
              "Wilcoxon rank-sum test"
            } else if (var_equal) {
              "Student's t-test"
            } else {
              "Welch t-test"
            }
          )
        } else {
          test <- calcu_pairwise_p(
            test_df, value ~ group, method = method, var_equal = var_equal, ...
          )
        }
        
        test |>
          dplyr::select(-dplyr::any_of("padj")) |>
          dplyr::mutate(name = f, .before = 1)
      }, .progress = progress
    )
  })

  # 4. Multiple testing correction
  result |>
    dplyr::mutate(
      padj = stats::p.adjust(pval, method = "BH"),
      .after = "pval"
    ) |> 
    dplyr::arrange(name, comparison)
}


#### calcu_group_p_profile 20261102 ####

#' @title Calculate Overall Group P-values for a Feature Profile
#' @description Perform overall group tests for each feature.
#' @param profile A feature-by-sample numeric matrix or data frame.
#' @param sample_meta A sample metadata table.
#' @param sample_col Name of the sample identifier column.
#' @param group_col Name of the grouping column.
#' @param method Statistical test: "kruskal" or "anova".
#' @param var_equal Whether ANOVA assumes equal variances.
#' @param progress Whether to display a progress bar.
#' @param ... Additional arguments passed to calcu_group_p().
#' @return A data frame containing feature-wise overall tests,
#'   with BH-adjusted P-values across all features.
#' @export

calcu_group_p_profile <- function(
  profile, sample_meta, sample_col = "sample", group_col = "group",
  method = c("kruskal", "anova"), var_equal = FALSE, progress = TRUE, ...
) {
  method <- match.arg(method)
  
  # 1. Prepare data
  aligned <- .align_profile_group(profile, sample_meta, sample_col)
  
  profile <- aligned$profile
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  if (!all(vapply(profile, is.numeric, logical(1)))) {
    stop("All profile columns must be numeric.")
  }
  
  group_vec <- sample_meta[[group_col]]
  
  if (anyNA(group_vec)) {
    stop("Missing group labels found in sample_meta.")
  }
  
  features <- rownames(profile)
  
  # 2. Statistical tests
  result <- purrr::map_dfr(features, \(f) {
    test_df <- data.frame(
      value = as.numeric(profile[f, ]),
      group = group_vec
    )
    
    valid <- is.finite(test_df$value)
    n_group <- table(as.character(test_df$group[valid]))
    
    insufficient <- length(n_group) < 2L ||
      (method == "anova" && (
        if (var_equal) sum(n_group) <= length(n_group) else any(n_group < 2L)
        )
      )
    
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
        method = if (method == "kruskal") {
          "Kruskal-Wallis test"
        } else if (var_equal) {
          "One-way ANOVA"
        } else {
          "Welch ANOVA"
        }
      )
    } else {
      test <- calcu_group_p(
        test_df, value ~ group, method = method, var_equal = var_equal, ...
      )
    }
    
    dplyr::mutate(test, name = f, .before = 1)
  }, .progress = progress
  )
  
  # 3. Multiple testing correction
  result |>
    dplyr::mutate(
      padj = stats::p.adjust(pval, method = "BH"),
      .after = "pval"
    ) |> 
    dplyr::arrange(pval)
}


#### difference_analysis 20261112 ####

# 对 profile 做差异分析，输出均值、FC、log2FC、prevalence 和 P/Q 值。
# profile    : 行为 feature / metabolite / taxon，列为 sample
# comparison : 必须指定比较组及顺序
#   c("A", "B")                    : 单个比较
#   list(c("A", "B"), c("A", "C")) : 多个比较
#   FC = comparison[[i]][1] / comparison[[i]][2]
# input_scale: 输入 profile 当前的数据尺度
#   "raw"   : 原始丰度 / 相对丰度 / peak area / intensity
#   "log10" : 已经过 log10 转换
#   "log2"  : 已经过 log2 转换
# test_trans : 差异检验时的数据转换方式
#   "none"  : 直接使用输入数据
#   "log10" : raw 数据经 log10 转换
#   "log2"  : raw 数据经 log2 转换
#   "sqrt"  : raw 数据经平方根转换
#   "ra"    : raw 数据转相对丰度
#   "clr"   : raw 数据经 CLR 转换
# fc_method :
#   arithmetic: 使用 raw 尺度算术均值比值 
#     FC = mean_raw_group1 / mean_raw_group2
#     适合微生物相对丰度常规描述
#   geometric: 使用几何均值比值
#     FC = geometric_mean_group1 / geometric_mean_group2
#     适合代谢组 peak area / intensity，尤其是 log 转换数据
# fc_pseudo:
#   arithmetic FC 计算时加入的伪值，避免分母为 0
#   微生物相对丰度常用 1e-6
# log_pseudo_factor:
#   log 转换或 geometric FC 计算时，0 或非正值替换为该 feature 最小正值的倍数
#   代谢组常用 0.5
# 
# 输出结果主要列：
#   name        : feature 名称
#   comparison  : 比较名称，例如 Treat_vs_Control
#   avg_ab1     : group1 的丰度估计值
#                 arithmetic 时为算术均值
#                 geometric 时为几何均值
#   avg_ab2     : group2 的丰度估计值
#   prev1       : group1 中 feature prevalence
#   prev2       : group2 中 feature prevalence
#   mean_input1 : group1 在输入尺度下的均值
#   mean_input2 : group2 在输入尺度下的均值
#   mean_raw1   : group1 反变换到 raw 尺度后的算术均值
#   mean_raw2   : group2 反变换到 raw 尺度后的算术均值
#   FC          : group1 / group2 的 fold change
#   log2FC      : log2(FC)
#   pval        : 差异检验 p 值
#   padj        : BH 校正后的 q 值
#   method      : 使用的检验方法
# 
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
#' @param sample_col Name of the sample identifier column.
#' @param group_col Name of the grouping column.
#' @param comparison Required. A group pair or a list of group pairs.
#'   The first group is the numerator of the fold change.
#'   Comparisons are evaluated in the specified order.
#' @param input_scale Input data scale: "raw", "log10", or "log2".
#' @param test_trans Transformation for statistical testing:
#'   "none", "log10", "log2", "sqrt", "ra", or "clr".
#' @param fc_method Fold-change calculation: "arithmetic" or "geometric".
#' @param method Statistical test: "wilcox" or "t".
#' @param exact Whether to use an exact Wilcoxon test.
#' @param var_equal Whether the t-test assumes equal variances.
#' @param min_abundance Abundance threshold for prevalence calculation.
#' @param fc_pseudo Pseudocount added for arithmetic fold changes.
#' @param pseudo_factor Multiplier of the minimum positive value
#'   used for log transformations and geometric fold changes.
#' @param detailed Whether to include additional details in the output.
#' @param progress Whether to display a progress bar.
#' @param digits Number of decimal places for summary statistics.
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
  input_scale <- match.arg(input_scale)
  test_trans <- match.arg(test_trans)
  fc_method <- match.arg(fc_method)
  method <- match.arg(method)
  
  # 1. Prepare data
  aligned <- .align_profile_group(profile, sample_meta, sample_col)
  
  profile <- aligned$profile
  sample_meta <- aligned$sample_meta
  
  .check_columns(sample_meta, group_col, object = "sample_meta")
  
  if (!all(vapply(profile, is.numeric, logical(1)))) {
    stop("All profile columns must be numeric.")
  }
  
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
  
  if (length(comparison) == 0L || !all(check_ok)) {
    stop("comparison must contain pairs of distinct valid groups.")
  }
  
  # 3. Differential analysis
  result <- purrr::map_dfr(comparison, \(x) {
    
    idx <- group_vec %in% x
    mat_input <- as.matrix(profile[, idx, drop = FALSE])
  
    # 根据输入尺度过滤无有效信息的 feature
    keep <- if (input_scale == "raw") {
      rowSums(is.finite(mat_input) & mat_input != 0) > 0
    } else {
      rowSums(is.finite(mat_input)) > 0
    }
    
    mat_input <- mat_input[keep, , drop = FALSE]
    
    if (nrow(mat_input) == 0L) {
      stop("No features left for comparison: ", paste(x, collapse = "_vs_"))
    }
    
    features <- rownames(mat_input)
    pair_group <- group_vec[idx]
    
    # 4. 根据 input_scale 恢复 raw 尺度矩阵
    mat_raw <- switch(
      input_scale,
      raw = mat_input,
      log10 = 10^mat_input,
      log2 = 2^mat_input
    )
  
    # 5. 为差异检验准备转换矩阵
    mat_test <- mat_input
    
    if (test_trans != "none") {
      mat_test <- mat_raw
      
      if (test_trans == "ra") {
        library_size <- colSums(mat_test, na.rm = TRUE)
        library_size[library_size == 0] <- NA_real_
        mat_test <- sweep(mat_test, 2, library_size, "/")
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
    
    # 6. 逐 feature 差异检验
    pair_meta <- data.frame(
      sample = colnames(mat_test),
      group = factor(pair_group, levels = x)
    )
    
    if (method == "wilcox") {
      difference <- calcu_pairwise_p_profile(
        profile = mat_test, sample_meta = pair_meta,
        comparison = x, method = method, exact = exact,
        progress = progress, ...
      )
    } else {
      difference <- calcu_pairwise_p_profile(
        profile = mat_test, sample_meta = pair_meta,
        comparison = x, method = method, var_equal = var_equal,
        progress = progress, ...
      )
    }
    
    difference <- difference |>
      dplyr::select(name, pval, method)
    
    # 7. 计算各组均值、FC 和 log2FC
    idx1 <- pair_group == x[1]
    idx2 <- pair_group == x[2]
    
    if (fc_method == "arithmetic") {
      avg_ab1 <- rowMeans(mat_raw[, idx1, drop = FALSE], na.rm = TRUE)
      avg_ab2 <- rowMeans(mat_raw[, idx2, drop = FALSE], na.rm = TRUE)
      FC <- (avg_ab1 + fc_pseudo) / (avg_ab2 + fc_pseudo)
      log2FC <- log2(FC)
    }
    
    if (fc_method == "geometric") {
      mat_fc <- .replace_nonpositive(
        mat_raw, pseudo_factor, replace_na = FALSE
      )
      mat_log2 <- log2(mat_fc)
      mean_log2_1 <- rowMeans(mat_log2[, idx1, drop = FALSE], na.rm = TRUE)
      mean_log2_2 <- rowMeans(mat_log2[, idx2, drop = FALSE], na.rm = TRUE)
      avg_ab1 <- 2^mean_log2_1
      avg_ab2 <- 2^mean_log2_2
      log2FC <- mean_log2_1 - mean_log2_2
      FC <- 2^log2FC
    }
    
    # 8. 计算 prevalence
    prev_mat <- is.finite(mat_raw) & mat_raw > min_abundance
    prev1 <- rowMeans(prev_mat[, idx1, drop = FALSE])
    prev2 <- rowMeans(prev_mat[, idx2, drop = FALSE])
    
    # 9. 合并结果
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
    
    if (detailed) {
      output <- output |>
        dplyr::mutate(
          input_scale = input_scale,
          test_trans = test_trans,
          fc_method = fc_method,
        )
    }
    
    dplyr::left_join(output, difference, by = "name")
  })
  
  # 10. 多重检验校正并输出结果
  result |>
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
}
  
