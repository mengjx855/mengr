#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20220529, 20261205 ####

# 20260916: standardize script metadata, function sections,
#           documentation, and naming style.
# 20260923: remove Chinese text from Roxygen documentation.
# 20261205: reuse internal utilities, simplify count normalization,
#           and unify output formats.


#### .align_gene_length 20261205 ####

# 根据 profile 行名对齐基因长度
#
# profile    : 行为 feature、列为 sample 的数值矩阵
# gene_length: feature 长度信息表
# feature_col: feature ID 所在列
# length_col : feature 长度所在列，单位为 bp
#
# 根据 feature ID 进行匹配，不依赖输入数据的行顺序。

.align_gene_length <- function(
  profile, gene_length, feature_col = "name", length_col = "length"
) {
  # 1. Prepare input data
  profile <- .check_profile(profile)
  gene_length <- data.frame(gene_length, check.names = FALSE)
  
  .check_columns(
    gene_length, c(feature_col, length_col), object = "gene_length"
  )
  
  if (is.null(rownames(profile))) {
    stop("profile must contain feature identifiers as row names.")
  }
  
  if (anyDuplicated(gene_length[[feature_col]])) {
    stop("Duplicated feature identifiers found in gene_length.")
  }
  
  # 2. Align gene lengths
  length_vec <- as.numeric(as.character(
    gene_length[[length_col]][
      match(rownames(profile), gene_length[[feature_col]])
    ]
  ))
  
  if (!all(is.finite(length_vec) & length_vec > 0)) {
    stop("Every profile feature must have a finite positive gene length.")
  }
  
  # 3. Format output
  result <- list(
    profile = profile,
    length_vec = length_vec
  )
  
  return(result)
}


#### rc2tpm 20261205 ####

# 将 read count 转换为 TPM
#
# profile    : 行为 feature、列为 sample 的 count 矩阵
# gene_length: feature 长度信息表
# feature_col: feature ID 所在列
# length_col : feature 长度所在列，单位为 bp
#
# TPM: Transcripts Per Million
# 首先根据 feature 长度进行标准化，
# 然后将每个样本的 length-normalized count 总和缩放至 1e6。

#' @title Convert Read Counts to TPM
#' @description Convert read or fragment counts to transcripts
#'   per million by normalizing for feature length and the
#'   total length-normalized counts within each sample.
#' @param profile A feature-by-sample numeric count matrix or data frame.
#' @param gene_length A data frame containing feature identifiers
#'   and feature lengths in base pairs.
#' @param feature_col Column containing feature identifiers.
#' @param length_col Column containing feature lengths in base pairs.
#' @return A feature-by-sample data frame containing TPM values.
#' @export

rc2tpm <- function(
  profile, gene_length, feature_col = "name", length_col = "length"
) {
  # 1. Align profile and gene lengths
  data <- .align_gene_length(
    profile, gene_length, feature_col, length_col
  )
  
  # 2. Normalize by feature length
  profile <- data$profile / data$length_vec
  
  # 3. Convert to TPM
  scale_vec <- colSums(profile, na.rm = TRUE) / 1e6
  
  if (!all(is.finite(scale_vec) & scale_vec > 0)) {
    stop("Every sample must have a finite positive length-normalized count sum.")
  }
  
  result <- sweep(profile, 2, scale_vec, "/") |>
    data.frame(check.names = FALSE)
  
  return(result)
}


#### rc2fpkm 20261205 ####

# 将 fragment/read count 转换为 FPKM/RPKM
#
# profile    : 行为 feature、列为 sample 的 count 矩阵
# gene_length: feature 长度信息表
# feature_col: feature ID 所在列
# length_col : feature 长度所在列，单位为 bp
#
# FPKM: Fragments Per Kilobase per Million mapped fragments
# RPKM: Reads Per Kilobase per Million mapped reads
#
# FPKM 与 RPKM 的计算公式相同，
# 区别在于输入为 fragment count 还是 read count。
# 使用 profile 各列的 count 总和作为 library size。

#' @title Convert Counts to FPKM or RPKM
#' @description Normalize read or fragment counts by feature
#'   length and sample library size to calculate RPKM or FPKM.
#' @inheritParams rc2tpm
#' @details Library sizes are calculated from the column sums
#'   of the input count matrix. Fragment counts produce FPKM,
#'   whereas read counts produce RPKM.
#' @return A feature-by-sample data frame containing FPKM
#'   or RPKM values.
#' @export

rc2fpkm <- function(
  profile, gene_length, feature_col = "name", length_col = "length"
) {
  # 1. Align profile and gene lengths
  data <- .align_gene_length(
    profile, gene_length, feature_col, length_col
  )
  
  profile <- data$profile
  length_vec <- data$length_vec
  
  # 2. Calculate library sizes
  library_size <- colSums(profile, na.rm = TRUE)
  
  if (!all(is.finite(library_size) & library_size > 0)) {
    stop("Every sample must have a finite positive library size.")
  }
  
  # 3. Convert counts to FPKM/RPKM
  result <- sweep(
    profile / length_vec, 2, library_size / 1e9, "/"
  ) |>
    data.frame(check.names = FALSE)
  
  return(result)
}


#### rc2rpm 20261205 ####

# 将 read count 转换为 RPM
#
# profile         : 行为 feature、列为 sample 的 count 矩阵
# library_size    : 各样本的 library size
# sample_col      : library size 信息表中的 sample ID 列
# library_size_col: library size 信息表中的数值列
# library_size_sep: library size 文件的字段分隔符
#
# RPM: Reads Per Million
#
# library_size 支持以下输入格式：
#   NULL         : 使用 profile 各列之和
#   named vector : 根据向量名称匹配 sample ID
#   data.frame   : 根据指定列名匹配 sample ID
#   file path    : 读取 CSV/TSV 文件后匹配 sample ID
#
# library_size_sep = NULL 时，根据文件扩展名自动判断分隔符。
# CSV 文件使用逗号，其他文件默认使用制表符。
# 支持 gzip 压缩文件。
#
# library size 根据样本名称进行匹配，不依赖输入顺序。

#' @title Convert Read Counts to RPM
#' @description Convert read counts to reads per million
#'   using sample-specific library sizes.
#' @param profile A feature-by-sample numeric count matrix or data frame.
#' @param library_size Optional library sizes supplied as a named
#'   numeric vector, a data frame, or a delimited file path.
#'   NULL uses the column sums of profile.
#' @param sample_col Column containing sample identifiers.
#' @param library_size_col Column containing library sizes.
#' @param library_size_sep Field separator for library-size files.
#'   NULL uses a comma for CSV files and a tab otherwise.
#' @return A feature-by-sample data frame containing RPM values.
#' @export

rc2rpm <- function(
  profile, library_size = NULL, sample_col = "sample",
  library_size_col = "library_size", library_size_sep = NULL
) {
  # 1. Prepare profile
  profile <- .check_profile(profile)
  
  if (!is.null(library_size) && is.null(colnames(profile))) {
    stop("profile must contain sample identifiers as column names.")
  }
  
  # 2. Determine library sizes
  if (is.null(library_size)) {
    library_size_vec <- colSums(profile, na.rm = TRUE)
    
  } else if (is.numeric(library_size) && !is.null(names(library_size))) {
    # 根据 named vector 匹配样本
    if (anyDuplicated(names(library_size))) {
      stop("Duplicated sample identifiers found in library_size.")
    }
    
    library_size_vec <- library_size[
      match(colnames(profile), names(library_size))
    ]
    
  } else {
    # 读取 library size 文件或信息表
    if (is.character(library_size) && length(library_size) == 1L) {
      if (is.null(library_size_sep)) {
        library_size_sep <- if (
          grepl("\\.csv(\\.gz)?$", library_size, ignore.case = TRUE)
        ) "," else "\t"
      }
      
      library_size <- utils::read.delim(
        library_size, sep = library_size_sep,
        check.names = FALSE, stringsAsFactors = FALSE
      )
    } else {
      library_size <- data.frame(library_size, check.names = FALSE)
    }
    
    .check_columns(
      library_size, c(sample_col, library_size_col),
      object = "library_size"
    )
    
    if (anyDuplicated(library_size[[sample_col]])) {
      stop("Duplicated sample identifiers found in library_size.")
    }
    
    library_size_vec <- as.numeric(as.character(
      library_size[[library_size_col]][
        match(colnames(profile), library_size[[sample_col]])
      ]
    ))
  }
  
  # 3. Check library sizes
  if (!all(is.finite(library_size_vec) & library_size_vec > 0)) {
    stop("Every profile sample must have a finite positive library size.")
  }
  
  # 4. Convert counts to RPM
  result <- sweep(profile, 2, library_size_vec / 1e6, "/") |>
    data.frame(check.names = FALSE)
  
  return(result)
}