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


#### .calc_shared_effect 20261211 ####

# 计算共享对照情况下的效应量及采样协方差矩阵
#
# data          : 已完成预处理的研究统计信息表
# measure       : SMD / MD / ROM
# shared_control: TRUE 或用于识别共享对照组的列名
#
# 同一共享对照组内的 m2、sd2、n2 必须一致。
# 不同处理组及不同共享对照组之间假设相互独立。
#
# SMD 使用共同 pooled SD，假设总体方差相同。
# SMD 和 ROM 的采样协方差采用近似公式。
#
# 返回：
#   effect_df: 包含 yi 和 vi 的效应量信息表
#   V        : sampling variance-covariance matrix

.calc_shared_effect <- function(
  data, measure, shared_control
) {
  # 1. Determine shared control groups
  control_id <- if (isTRUE(shared_control)) {
    rep("control", nrow(data))
  } else {
    .check_columns(data, shared_control, object = "data")
    data[[shared_control]]
  }
  
  if (anyNA(control_id)) {
    stop("Missing shared control identifiers.")
  }
  
  effect_df <- data
  effect_df$yi <- NA_real_
  
  V <- matrix(0, nrow(data), nrow(data))
  
  # 2. Calculate effect sizes and covariance matrix
  for (idx in split(seq_len(nrow(data)), control_id, drop = TRUE)) {
    x <- data[idx, , drop = FALSE]
    k <- nrow(x)
    
    if (nrow(unique(x[c("m2", "sd2", "n2")])) != 1L) {
      stop("Control statistics must be identical within each group.")
    }
    
    # 2.1 Independent comparison
    if (k == 1L) {
      if (measure == "SMD" && x$sd1 == 0 && x$sd2 == 0) next
      
      effect_x <- metafor::escalc(
        measure = measure, data = x,
        m1i = m1, m2i = m2,
        sd1i = sd1, sd2i = sd2,
        n1i = n1, n2i = n2
      )
      
      effect_df$yi[idx] <- effect_x$yi
      V[idx, idx] <- effect_x$vi
      
      next
    }
    
    mc <- x$m2[1]
    sc <- x$sd2[1]
    nc <- x$n2[1]
    
    # 2.2 Mean difference
    if (measure == "MD") {
      yi <- x$m1 - mc
      v <- matrix(sc^2 / nc, k, k)
      diag(v) <- diag(v) + x$sd1^2 / x$n1
    }
    
    # 2.3 Standardized mean difference
    if (measure == "SMD") {
      df <- sum(x$n1 - 1) + nc - 1
      
      # Common pooled variance
      sp2 <- (sum((x$n1 - 1) * x$sd1^2) + (nc - 1) * sc^2) / df
      
      if (!is.finite(sp2) || sp2 <= 0) next
      
      d <- (x$m1 - mc) / sqrt(sp2)
      
      # Hedges' small-sample correction
      J <- exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
      
      yi <- J * d
      
      # Approximate sampling covariance
      v <- matrix(1 / nc, k, k) + outer(d, d) / (2 * df)
      diag(v) <- diag(v) + 1 / x$n1
      v <- J^2 * v
    }
    
    # 2.4 Log response ratio
    if (measure == "ROM") {
      yi <- log(x$m1 / mc)
      v <- matrix(sc^2 / (nc * mc^2), k, k)
      diag(v) <- diag(v) + x$sd1^2 / (x$n1 * x$m1^2)
    }
    
    effect_df$yi[idx] <- yi
    V[idx, idx] <- v
  }
  
  # 3. Format output
  effect_df$vi <- diag(V)
  result <- list(
    effect_df = effect_df,
    V = V
  )
  
  return(result)
}


#### calc_metafor 20261211 ####

# 针对单个指标进行 Meta-analysis
#
# 输入数据：
#   name : 研究、队列或比较组名称
#   m1   : 第 1 组均值（case / treatment）
#   sd1  : 第 1 组标准差
#   n1   : 第 1 组样本量
#   m2   : 第 2 组均值（control）
#   sd2  : 第 2 组标准差
#   n2   : 第 2 组样本量
#
# measure:
#   "SMD": 标准化均数差，采用 Hedges' g，两组相差多少个标准差？无量纲
#          适用：
#          - 不同队列采用不同测量尺度，但衡量的是同一种生物学特征。
#          - 不同队列的指标分布及组内变异程度存在差异。
#          - 希望比较不同 feature 的标准化效应大小。
#          - 需要进行大规模、多队列微生物组差异分析。
#   "MD" : 均数差，estimate = m1 - m2，两组的平均值相差多少？原始单位
#          适用：
#          - 不同队列采用相同的测量方法、单位和可比的测量尺度，而且研究关注绝对变化量
#   "ROM": 对数均值比，estimate = log(m1 / m2)，第 1 组是第 2 组的多少倍？无量纲
#          适用：
#          - 抗生素或益生菌处理后微生物丰度的倍数变化。
#          - 不同实验条件下代谢物浓度的相对变化。
#          - 不同饲养条件对动物生长性能的影响。
#          - 环境变化对微生物生物量的影响。
#          - 基因表达量、蛋白表达量的相对变化。
#
# method:
#   "REML": 随机效应模型，限制最大似然估计 tau²
#   "FE"  : 固定效应模型
#   其他方法参见 metafor::rma()。
#
# simplify:
#   TRUE : 只返回汇总结果
#   FALSE: 返回每项比较的 yi、vi 及汇总结果
#
# quiet:
#   是否关闭本函数产生的消息及警告
#
# shared_control:
#   FALSE : 各比较相互独立
#   TRUE  : 所有比较共享同一个对照组
#   字符串: 指定用于识别共享对照组的列名
#
# estimate > 0 表示第 1 组更高，反之第 2 组更高。
# ROM 可通过 exp(estimate) 恢复为均值比。

#' @title Meta-analysis for a Single Feature
#' @description Calculate study-level effect sizes and pooled
#'   effects using independent or shared-control meta-analysis.
#' @param data A data frame containing name, m1, sd1, n1,
#'   m2, sd2, and n2.
#' @param measure Effect-size measure: "SMD", "MD", or "ROM".
#' @param method Estimation method for meta-analysis.
#'   Shared-control analysis supports REML, ML, and FE.
#' @param simplify Whether to return only the pooled result.
#' @param quiet Whether to suppress messages and warnings
#'   generated by this function.
#' @param shared_control FALSE for independent comparisons,
#'   TRUE for a single shared control group, or a column name
#'   identifying shared control groups.
#' @param ... Additional arguments passed to `metafor::rma()`
#'   or `metafor::rma.mv()`. Only intercept-only models
#'   without additional subsetting or custom weights are supported.
#' @details Shared-control analyses account for sampling covariance
#'   among effect sizes. SMD uses a common pooled standard deviation
#'   within each shared-control block and assumes homogeneous
#'   population variances. SMD and ROM sampling covariances are
#'   approximate. Random-effects models assume independent true
#'   effects across comparisons.
#' @return A data frame containing pooled effects, confidence
#'   intervals, heterogeneity statistics, and individual effects
#'   when requested. For shared-control analyses, the sampling
#'   covariance matrix is retained in the V attribute.
#' @export

calc_metafor <- function(
  data, measure = "SMD", method = "REML",
  simplify = FALSE, quiet = FALSE,
  shared_control = FALSE, ...
) {
  measure <- match.arg(measure, c("SMD", "MD", "ROM"))
  method <- match.arg(
    method, c("REML", "ML", "DL", "HE", "SJ", "EB", "PM", "FE")
  )
  
  shared <- !identical(shared_control, FALSE)
  
  if (shared && !method %in% c("REML", "ML", "FE")) {
    stop("Shared-control analysis supports REML, ML and FE only.")
  }
  
  # 1. Prepare data
  data <- data.frame(data, check.names = FALSE)
  
  required_cols <- c("name", "m1", "sd1", "n1", "m2", "sd2", "n2")
  .check_columns(data, required_cols, object = "data")
  
  # 2. Prepare study statistics
  data <- data |>
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(required_cols[-1]),
        \(x) suppressWarnings(
          as.numeric(if (is.factor(x)) as.character(x) else x)
        )
      )
    ) |>
    dplyr::filter(
      n1 >= 2, n2 >= 2,
      is.finite(n1), is.finite(n2),
      is.finite(m1), is.finite(m2),
      is.finite(sd1), is.finite(sd2),
      sd1 >= 0, sd2 >= 0
    )
  
  if (measure == "SMD" && !shared) {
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
  if (!shared) {
    effect_df <- metafor::escalc(
      measure = measure, data = data, append = TRUE,
      m1i = m1, m2i = m2,
      sd1i = sd1, sd2i = sd2,
      n1i = n1, n2i = n2
    )
    
  } else {
    effect <- .calc_shared_effect(data, measure, shared_control)
    effect_df <- effect$effect_df
    V <- effect$V
  }
  
  keep <- with(effect_df, is.finite(yi) & is.finite(vi) & vi > 0)
  
  effect_df <- effect_df[keep, , drop = FALSE]
  k <- nrow(effect_df)
  
  if (k == 0L) {
    if (!quiet) warning("No valid effect sizes were calculated.")
    return(data.frame())
  }
  
  if (shared) {
    V <- V[keep, keep, drop = FALSE]
    dimnames(V) <- list(
      as.character(effect_df$name),
      as.character(effect_df$name)
    )
  }
  
  # 4. Meta-analysis
  use_mv <- shared && k > 1L
  
  fit <- tryCatch({
    if (!use_mv) {
      metafor::rma(
        yi = yi, vi = vi, data = effect_df, method = method,
        control = list(stepadj = 0.5, maxiter = 10000), ...
      )
    } else {
      chol(V)
      model_df <- effect_df
      model_df$.effect_id <- seq_len(k)
      metafor::rma.mv(
        yi = yi, V = V, data = model_df,
        random = if (method == "FE") NULL else ~ 1 | .effect_id,
        method = method, ...
      )
    }
  }, error = function(e) {
    if (!quiet) {
      warning("Meta-analysis failed: ", conditionMessage(e))
    }
    NULL
  })
  
  if (is.null(fit)) {
    return(data.frame())
  }
  
  if (!isTRUE(fit$int.only) || fit$k != k) {
    stop("Only intercept-only models without additional subsetting are supported.")
  }
  
  # 5. Heterogeneity statistics
  if (!use_mv) {
    tau2 <- as.numeric(fit$tau2)
    I2 <- as.numeric(fit$I2)
    
  } else {
    tau2 <- if (method == "FE") 0 else fit$sigma2[1]
    
    # Generalized I2 for correlated effect sizes
    W <- chol2inv(chol(V))
    P <- W - outer(rowSums(W), colSums(W)) / sum(W)
    vt <- (k - 1) / sum(diag(P))
    I2 <- 100 * tau2 / (tau2 + vt)
  }
  
  # 6. Extract results
  summary_df <- data.frame(
    measure = measure,
    model = if (method == "FE") "FE" else "RM",
    method_tau2 = method,
    tau2 = tau2,
    I2 = round(I2, 2),
    Q = as.numeric(fit$QE),
    Q_pval = as.numeric(fit$QEp),
    estimate = as.numeric(fit$beta),
    ci_lb = as.numeric(fit$ci.lb),
    ci_ub = as.numeric(fit$ci.ub),
    pval = as.numeric(fit$pval),
    se = as.numeric(fit$se),
    k = k,
    shared_control = shared
  )
  
  if (isTRUE(simplify)) {
    result <- summary_df
  } else {
    result <- dplyr::bind_cols(
      data.frame(effect_df, row.names = NULL),
      data.frame(
        summary_df[rep(1L, k), , drop = FALSE],
        row.names = NULL
      )
    )
  }
  
  if (shared) {
    attr(result, "V") <- V
  }
  
  if (!quiet) {
    message("estimate > 0: group 1; estimate < 0: group 2")
  }
  
  return(result)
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