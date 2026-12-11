#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20260820, 20261129 ####

# 20260916: standardize script metadata, function sections,
#           documentation, and naming style.
# 20260923: rename sample metadata arguments in internal alignment helpers.
# 20261102: remove unused functions and update internal utilities.
# 20261128: simplify profile validation and logarithmic input processing.
# 20261129: rename .align_profile_group() to .align_profile_meta().


#### .check_columns 20261102 ####

.check_columns <- function(data, columns, object = "data") {
  missing_cols <- setdiff(columns, colnames(data))
  if (length(missing_cols)) {
    stop(
      object, " is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  invisible(TRUE)
}


#### .resolve_group_colors 20261102 ####

.resolve_group_colors <- function(group_level, group_color = NULL) {
  if (is.null(group_color)) {
    group_color <- scales::hue_pal()(length(group_level))
  } else if (!is.null(names(group_color))) {
    if (!all(group_level %in% names(group_color))) {
      stop("Named group_color should contain every value in group_level.")
    }
    group_color <- group_color[group_level]
  } else {
    group_color <- rep(group_color, length.out = length(group_level))
  }

  stats::setNames(group_color, group_level)
}


#### .align_profile_meta 20261129 ####

#' @title Align Profile and Sample Metadata
#' 
#' @description Match samples between a feature-by-sample profile and sample metadata.
#'   Only shared samples are retained, preserving the sample order in profile.
#'
#' @param profile A feature-by-sample matrix or data frame.
#'   Row names represent features and column names represent samples.
#' @param sample_meta A data frame containing sample metadata.
#' @param sample_col Column name containing sample identifiers in sample_meta.
#'   Defaults to "sample".
#'
#' @return A list containing:
#' \describe{
#'   \item{profile}{Aligned feature-by-sample data frame.}
#'   \item{sample_meta}{Aligned sample metadata.}
#'   \item{common_sample}{Matched sample identifiers in profile order.}
#' }
#' @noRd

.align_profile_meta <- function(
  profile, sample_meta, sample_col = "sample"
) {
  profile <- data.frame(profile, check.names = FALSE)
  sample_meta <- data.frame(sample_meta, check.names = FALSE)
  
  .check_columns(sample_meta, sample_col, object = "sample_meta")
  
  sample_meta[[sample_col]] <- as.character(sample_meta[[sample_col]])
  
  if (anyDuplicated(colnames(profile))) {
    stop("Duplicated sample identifiers found in profile.")
  }
  
  if (anyDuplicated(sample_meta[[sample_col]])) {
    stop("Duplicated sample identifiers found in sample_meta.")
  }
  
  common_sample <- intersect(colnames(profile), sample_meta[[sample_col]])
  
  if (!length(common_sample)) {
    stop("No matched samples between profile and sample_meta.")
  }

  profile <- profile[, common_sample, drop = FALSE]
  sample_meta <- sample_meta[
    match(common_sample, sample_meta[[sample_col]]), ,
    drop = FALSE
  ]
    
  list(
    profile = profile,
    sample_meta = sample_meta,
    common_sample = common_sample
  )
}

#### .profile_long 20261102 ####

#' @title Convert Feature Profile to Long Format
#' @description Convert a feature-by-sample profile into long format.
#'   Feature identifiers are taken from row names by default, or from
#'   a specified column.
#' @param profile A feature-by-sample matrix or data frame.
#' @param feature_col Optional column containing feature identifiers.
#'   Defaults to NULL, using row names.
#' @param value_col Name of the value column. Defaults to "value".
#'
#' @return A tibble with columns `name`, `sample`, and `value`.
#' @noRd

.profile_long <- function(
  profile, feature_col = NULL, value_col = "value"
) {
  profile <- data.frame(profile, check.names = FALSE)
  
  if (is.null(feature_col)) {
    profile <- tibble::rownames_to_column(profile, var = "name")
  } else {
    profile <- dplyr::rename(profile, name = dplyr::all_of(feature_col))
  }

  tidyr::pivot_longer(
    profile, cols = -dplyr::all_of("name"),
    names_to = "sample", values_to = value_col
  )
}


#### .check_profile 20261128 ####

# 将 profile 转换为数值矩阵，并保留行名和列名

.check_profile <- function(profile) {
  profile <- as.matrix(profile)
  
  if (!is.numeric(profile)) {
    stop("profile must contain numeric values.")
  }
  
  return(profile)
}


#### .check_log_input 20261128 ####

# 处理 log 转换前的非正值及缺失值
# x               : 待转换的数值向量
# pseudocount     : 固定伪计数，默认 1e-6
# use_half_minimum: 是否使用最小正值的一半替换
#   TRUE  : 使用当前向量最小正值的一半，无正值时使用 pseudocount
#   FALSE : 使用固定 pseudocount
# 保留原始向量 names

.check_log_input <- function(
  x, pseudocount = 1e-6, use_half_minimum = TRUE
) {
  # 1. Prepare numeric vector
  x_names <- names(x)
  x <- as.numeric(x)
  
  # 2. Determine replacement value
  if (isTRUE(use_half_minimum)) {
    positive_values <- x[x > 0 & is.finite(x)]
    
    replacement <- if (length(positive_values) > 0L) {
      min(positive_values) / 2
    } else {
      pseudocount
    }
  } else {
    replacement <- pseudocount
  }
  
  # 3. Replace non-positive and missing values
  x[x <= 0 | is.na(x)] <- replacement
  names(x) <- x_names
  
  return(x)
}

#### .database_file 20261204 ####

# 获取 mengr 包内置数据库文件路径
# ...: database 目录下的文件或子目录名称

.database_file <- function(...) {
  system.file("database", ..., package = "mengr", mustWork = TRUE)
}

