#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20220914, 20261211 ####

# 20250405: Update some parameters.
# 20260916: Standardize script metadata, function sections,
#           documentation, and naming style.
# 20261103: Reuse calcu_metafor() and add feature-level BH adjustment.
# 20261211: Support meta-analysis with a shared control group
#           using variance-covariance matrices and metafor::rma.mv().

# Method description:
# For each case-control comparison, feature-level effect sizes were
# calculated separately for CF-family and species-level abundance profiles.
# Hedges' g standardized mean differences and corresponding sampling
# variances were calculated using metafor::escalc() (v3.8-0).
# Random-effects meta-analysis was performed using metafor::rma().
# Between-study heterogeneity was evaluated using Cochran's Q test,
# I2, and tau2. P-values from the pooled effects were adjusted using
# the Benjamini-Hochberg method. FDR < 0.05 was considered significant.
#
# 注：以上为具体研究采用 SMD + 随机效应模型的 Methods 描述。
#     函数本身还支持 MD、ROM 和 FE 模型。
# 
# 参考：
#   https://www.programmingr.com/tutorial/arcsine-transformation/
#   https://bookdown.org/robcrystalornelas/meta-analysis_of_ecological_data/#recommended-citation
#   https://metafor-project.org/doku.php/analyses:gleser2009
#   https://jepusto.com/posts/correlations-between-smds/s/
#   https://doi.org/10.1890/11-0423.1
#   https://metafor-project.org/doku.php/tips:i2_multilevel_multivariate

#### calc_metafor 20261116 ####

# 针对单个指标进行 Meta-analysis
# 输入数据：
#   name : 研究或队列名称
#   m1   : 第 1 组均值（case / treatment）
#   sd1  : 第 1 组标准差
#   n1   : 第 1 组样本量
#   m2   : 第 2 组均值（control）
#   sd2  : 第 2 组标准差
#   n2   : 第 2 组样本量
# measure:
#   "SMD" : 标准化均数差，采用 Hedges' g
#   "MD"  : 均数差，estimate = m1 - m2
#   "ROM" : 对数均值比，estimate = log(m1 / m2)
# method:
#   "REML": 随机效应模型，限制最大似然估计 tau^2
#   "FE"  : 固定效应模型
# simplify:
#   TRUE  : 只返回汇总结果
#   FALSE : 返回每项研究的 yi、vi 及汇总结果
# estimate > 0 表示第 1 组更高，反之第 2 组更高。
# ROM 可通过 exp(estimate) 恢复为均值比。

#' @title Meta-analysis for a Single Feature
#' @description Calculate study-level effect sizes and pooled effects
#'   using the metafor package.
#' @param data A data frame containing name, m1, sd1, n1, m2, sd2, and n2.
#' @param measure Effect-size measure: "SMD", "MD", or "ROM".
#' @param method Estimation method passed to metafor::rma().
#' @param simplify Whether to return only the pooled result.
#' @param quiet Whether to suppress messages and warnings from this function.
#' @param ... Additional arguments passed to metafor::rma().
#' @return A data frame containing pooled effects, confidence intervals,
#'   heterogeneity statistics, and study-level effects when requested.
#' @export

calc_metafor <- function(
  data, measure = "SMD", method = "REML",
  simplify = FALSE, quiet = FALSE, ...
) {
  measure <- match.arg(measure, c("SMD", "MD", "ROM"))
  method <- match.arg(
    method, c("REML", "ML", "DL", "HE", "SJ", "EB", "PM", "FE")
  )
  
  # 1. Prepare data
  data <- data.frame(data, check.names = FALSE)
  
  required_cols <- c("name", "m1", "sd1", "n1", "m2", "sd2", "n2")
  
  if (!all(required_cols %in% names(data))) {
    stop("data must contain: ", paste(required_cols, collapse = ", "))
  }
  
  # 2. Prepare study statistics
  data <- data |>
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(required_cols[-1]),
        \(x) suppressWarnings(as.numeric(x))
      )
    ) |>
    dplyr::filter(
      n1 >= 2, n2 >= 2,
      is.finite(m1), is.finite(m2),
      is.finite(sd1), is.finite(sd2),
      sd1 >= 0, sd2 >= 0
    )
  
  # SMD 需要有效的组内标准差；ROM 需要两组均值为正
  if (measure == "SMD") {
    data <- data |>
      dplyr::filter(sd1 > 0 | sd2 > 0)
  }
  
  if (measure == "ROM") {
    data <- data |>
      dplyr::filter(m1 > 0, m2 > 0)
  }
  
  if (nrow(data) == 0L) {
    if (!quiet) warning("No valid rows for meta-analysis.")
    return(data.frame())
  }
  
  # 3. Calculate study-level effect sizes
  effect_df <- metafor::escalc(
    measure = measure, data = data, append = TRUE,
    m1i = m1, m2i = m2,
    sd1i = sd1, sd2i = sd2,
    n1i = n1, n2i = n2
  ) |>
    dplyr::filter(is.finite(yi), is.finite(vi), vi > 0)
  
  if (nrow(effect_df) == 0L) {
    if (!quiet) warning("No valid effect sizes were calculated.")
    return(data.frame())
  }
  
  # 4. Meta-analysis
  fit <- tryCatch(
    metafor::rma(
      yi = yi, vi = vi, data = effect_df, method = method,
      control = list(stepadj = 0.5, maxiter = 10000), ...
    ),
    error = function(e) {
      if (!quiet) {
        warning("Meta-analysis failed: ", conditionMessage(e))
      }
      NULL
    }
  )
  
  if (is.null(fit)) {
    return(data.frame())
  }
  
  # 5. Extract results
  summary_df <- data.frame(
    measure = measure,                            # 效应值类型
    model = if (method == "FE") "FE" else "RM",   # Meta-analysis 模型
    method_tau2 = method,                         # tau² 估计方法
    tau2 = as.numeric(fit$tau2),                  # 研究间方差
    I2 = round(fit$I2, 2),                        # 异质性比例 (%)
    Q = as.numeric(fit$QE),                       # Cochran's Q
    Q_pval = as.numeric(fit$QEp),                 # 异质性检验 P 值
    estimate = as.numeric(fit$beta),              # 汇总效应值
    ci_lb = as.numeric(fit$ci.lb),                # 95% CI 下限
    ci_ub = as.numeric(fit$ci.ub),                # 95% CI 上限
    pval = as.numeric(fit$pval)                   # 汇总效应 P 值
  )
  
  if (isTRUE(simplify)) {
    result <- summary_df
  } else {
    result <- dplyr::bind_cols(
      data.frame(effect_df, row.names = NULL),
      data.frame(
        summary_df[rep(1L, nrow(effect_df)), , drop = FALSE], 
        row.names = NULL
      )
    )
  }
  
  if (!quiet) {
    message("estimate > 0: group 1; estimate < 0: group 2")
  }
  
  result
}

#### calc_metafor_profile 20261103 ####

# 多 feature Meta-analysis，比较多个队列中 case vs control 的效应方向。
#
# 输入数据：每行一个样本，包含 sample、group、proj 和数值 feature。
#
#   sample   feat1   feat2   group   proj
#   S1       0.12    1.35    HC      Study1
#   S2       0.30    0.85    IBD     Study1
#   S3       0.08    1.10    HC      Study2
#   S4       0.42    0.60    IBD     Study2
# 
# comparison:
#   c("IBD", "HC")，第一个为 case，第二个为 control。
#   estimate > 0 表示 IBD 更高，反之 HC 更高。
#
# measure:
#   "SMD" : Hedges' g，标准化均数差
#   "MD"  : 原始均数差
#   "ROM" : 对数均值比
#
# method:
#   "REML": 随机效应模型，限制最大似然估计 tau²
#   "FE"  : 固定效应模型
# 
# 输出主要字段:
#   yi         : 每项研究的效应值
#   vi         : 每项研究的抽样方差
#   estimate   : Meta-analysis 汇总效应值
#   ci_lb/ci_ub: 汇总效应值的 95% 置信区间
#   pval       : 汇总效应值的 P 值
#   padj       : 跨 feature 的 BH 校正 P 值
#   tau2       : 研究间真实效应的方差估计
#   I2         : 异质性比例 (%)
#   Q          : Cochran's Q 统计量
#   Q_pval     : Q 检验 P 值，不显著不代表不存在异质性
#
# 菌群相对丰度的常用转换（在调用本函数之前完成）：
#   1. 相对丰度 0–1：
#      profile_meta <- asin(sqrt(profile))
#   2. 百分比丰度 0–100：
#      profile_meta <- asin(sqrt(profile / 100))
#   3. Count table：
#      profile_ra <- sweep(profile, 2, colSums(profile), "/")
#      profile_meta <- asin(sqrt(profile_ra))
#   4. Log 转换（敏感性分析）：
#      profile_meta <- log10(profile + 1e-6)
#   5. CLR 转换（组成型数据）：
#      profile_pc <- profile + 1e-6
#      profile_meta <- sweep(log(profile_pc), 2, colMeans(log(profile_pc)), "-")
#   6. Shannon、Simpson 等多样性指数通常可以直接使用原值。
#
# 注意：
#   1. 不同转换会改变效应量及其解释，不能视为等价处理。
#   2. SMD 为所使用数据尺度上的标准化均数差。
#   3. ROM 需要两组均值为正，不适用于 CLR 等可为负的尺度。
#   4. simplify = FALSE 时，汇总结果重复附加到各研究结果行。
#   5. 每个 feature 的汇总 P 值只参与一次 BH 校正。

#' @title Meta-analysis of Feature Profiles
#' @description Calculate study-level effect sizes and pooled effects
#'   for multiple features across independent studies.
#' @param data A sample-by-feature data frame containing sample,
#'   group, study, and numeric feature columns.
#' @param sample_col Name of the sample identifier column.
#' @param group_col Name of the grouping column.
#' @param proj_col Name of the study or cohort column.
#' @param comparison Two groups ordered as case and control.
#' @param measure Effect-size measure: "SMD", "MD", or "ROM".
#' @param method Estimation method passed to metafor::rma().
#' @param simplify Whether to return only one pooled result per feature.
#' @param quiet Whether to suppress progress and diagnostic messages.
#' @param progress Whether to display a progress bar.
#' @param ... Additional arguments passed to metafor::rma().
#' @return A data frame containing pooled effects, heterogeneity statistics,
#'   and BH-adjusted P-values across features, with study-level effects
#'   when simplify = FALSE.
#' @export

calc_metafor_profile <- function(
  data, sample_col = "sample", group_col = "group",
  proj_col = "proj", comparison = c("Case", "Control"),
  measure = "SMD", method = "REML", simplify = FALSE, 
  quiet = FALSE, progress = TRUE, ...
) {
  measure <- match.arg(measure, c("SMD", "MD", "ROM"))
  method <- match.arg(
    method, c("REML", "ML", "DL", "HE", "SJ", "EB", "PM", "FE")
  )
  
  # 1. Prepare data
  data <- data.frame(data, check.names = FALSE)
  
  required_cols <- c(sample_col, group_col, proj_col)
  
  if (!all(required_cols %in% names(data))) {
    stop("data must contain: ", paste(required_cols, collapse = ", "))
  }
  
  if (length(comparison) != 2L || anyNA(comparison) ||
      length(unique(comparison)) != 2L) {
    stop("comparison must contain two distinct groups.")
  }
  
  features <- setdiff(names(data), required_cols)
  
  if (length(features) == 0L) {
    stop("No feature columns found in data.")
  }
  
  if (!all(vapply(data[features], is.numeric, logical(1)))) {
    stop("All feature columns must be numeric.")
  }
  
  # 2. Prepare groups
  data <- data |>
    dplyr::filter(.data[[group_col]] %in% comparison)
  
  if (!all(comparison %in% data[[group_col]])) {
    stop("Both comparison groups must exist in data.")
  }
  
  case_group <- comparison[1]
  control_group <- comparison[2]
  
  # 3. Feature-wise meta-analysis
  result <- vector("list", length(features))
  
  if (isTRUE(progress) && !isTRUE(quiet)) {
    pb <- utils::txtProgressBar(
      min = 0, max = length(features), style = 3
    )
    on.exit(close(pb), add = TRUE)
  }
  
  for (j in seq_along(features)) {
    feature <- features[j]
    
    # 3.1 计算每个研究内 case/control 的均值、SD 和样本量
    study_stat <- data |>
      dplyr::transmute(
        proj = .data[[proj_col]],
        group = as.character(.data[[group_col]]),
        value = ifelse(is.finite(.data[[feature]]), .data[[feature]], NA_real_)
      ) |>
      dplyr::group_by(proj, group) |>
      dplyr::summarise(
        Mean = mean(value, na.rm = TRUE),
        Sd = stats::sd(value, na.rm = TRUE),
        N = sum(!is.na(value)),
        .groups = "drop"
      ) |>
      tidyr::pivot_wider(
        names_from = group,
        values_from = c(Mean, Sd, N),
        names_glue = "{.value}_{group}"
      )
    
    # 3.2 整理为 calcu_metafor() 的输入格式
    required_stat <- c(
      paste0("Mean_", comparison),
      paste0("Sd_", comparison),
      paste0("N_", comparison)
    )
    
    if (all(required_stat %in% names(study_stat))) {
      meta_input <- data.frame(
        name = study_stat$proj,
        m1 = study_stat[[paste0("Mean_", case_group)]],
        sd1 = study_stat[[paste0("Sd_", case_group)]],
        n1 = study_stat[[paste0("N_", case_group)]],
        m2 = study_stat[[paste0("Mean_", control_group)]],
        sd2 = study_stat[[paste0("Sd_", control_group)]],
        n2 = study_stat[[paste0("N_", control_group)]]
      )
      
      # 3.3 计算各研究效应值与 Meta-analysis 汇总结果
      meta_result <- calcu_metafor(
        data = meta_input, measure = measure, method = method,
        simplify = simplify, quiet = TRUE, ...
      )
      
      if (nrow(meta_result) > 0L) {
        if (!simplify) {
          meta_result <- meta_result |>
            dplyr::rename(
              proj = name,
              x_Mean = m1, x_Sd = sd1, x_N = n1,
              y_Mean = m2, y_Sd = sd2, y_N = n2
            )
        }
        
        result[[j]] <- meta_result |>
          dplyr::mutate(feature = .env$feature, .before = 1)
        
      } else if (!quiet) {
        message("Skipped feature: ", feature)
      }
    } else if (!quiet) {
      message("Skipped feature (missing groups): ", feature)
    }
    
    if (isTRUE(progress) && !isTRUE(quiet)) {
      utils::setTxtProgressBar(pb, j)
    }
  }
  
  # 4. Combine results
  result <- dplyr::bind_rows(result)
  
  if (nrow(result) == 0L) {
    if (!quiet) warning("No valid meta-analysis results.")
    return(result)
  }
  
  # 5. BH correction across features
  # 详细结果中同一 feature 的汇总 P 值会重复，
  # 因此每个 feature 只校正一次，再映射回各研究行。
  feature_index <- match(result$feature, unique(result$feature))
  feature_pval <- result$pval[!duplicated(result$feature)]
  
  result$padj <- stats::p.adjust(feature_pval, method = "BH")[feature_index]
  
  if (!quiet) {
    message("estimate > 0: ", case_group, "; estimate < 0: ", control_group)
  }
  
  result
}