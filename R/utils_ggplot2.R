#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20260911, 20261211 ####

# 20260911: create new file for ggplot2-related utility functions.
# 20260911: add add_strip() and format_stat_label().
# 20260916: validate inputs, standardize documentation, and prevent
#           add_strip() from replacing existing fill scales.
# 20260923: correct Roxygen export tags.
# 20261211: rename add_strip() to add_stripe(), refine statistical
#           labels and background stripes, and correct extended
#           discrete color scales.


#### format_p_label 20261211 ####

# 将 P 值或校正 P 值转换为 plotmath 标签
#
# p         : P 值或校正 P 值向量
# digits    : 小数位数或科学计数法的有效数字位数
# scientific: 是否使用科学计数法显示较小的 P 值
# label     : 统计量的标签名称
#
# 当 P 值小于 10^(-digits) 时：
#   scientific = FALSE: 显示为 p < threshold
#   scientific = TRUE : 使用科学计数法
#
# 缺失值保留为 NA_character_。
# 输出可用于 ggplot2 中 parse = TRUE 的文本图层。

#' @title Format Statistical Values as Plotmath Labels
#' @description Format raw or adjusted P-values as character
#'   strings that can be parsed by ggplot2.
#' @param p A numeric vector of raw or adjusted P-values.
#' @param digits Number of decimal places or significant digits
#'   used in scientific notation.
#' @param scientific Whether to display small P-values using
#'   scientific notation instead of a less-than threshold.
#' @param label Label displayed before the statistical value.
#' @return A character vector of plotmath-compatible labels.
#'   Missing values remain NA.
#' @export

format_p_label <- function(
  p, digits = 3, scientific = FALSE,
  label = c(
    "p", "q", "pvalue", "qvalue", "padjust", 
    "p.value", "p.adjust", "FDR"
  )
) {
  # 1. Prepare statistical values
  label <- match.arg(label)
  
  label_expr <- if (label == "p") {
    "italic(p)"
  } else {
    paste0("'", label, "'")
  }
  
  # 2. Format statistical values
  threshold <- 10^(-digits)
  small_p <- !is.na(p) & p < threshold
  
  value <- sprintf(paste0("%.", digits, "f"), p)
  operator <- rep("=", length(p))
  
  if (isTRUE(scientific)) {
    value[small_p] <- format(
      p[small_p], scientific = TRUE,
      digits = digits, trim = TRUE
    )
  } else {
    value[small_p] <- sprintf(
      paste0("%.", digits, "f"), threshold
    )
    operator[small_p] <- "<"
  }
  
  # 3. Generate plotmath labels
  result <- sprintf(
    "%s~'%s'~'%s'", label_expr, operator, value
  )
  
  result[is.na(p)] <- NA_character_
  
  return(result)
}


#### add_stripe 20261211 ####

# 为 ggplot2 图形添加交替背景条纹
#
# p    : ggplot 对象
# fill : 交替使用的两种背景颜色
# alpha: 背景颜色透明度
# axis : auto / x / y / both
#
# 根据原始 position scales 确定离散坐标轴，
# 支持 coord_flip() 及 ggpubr 中 rotate = TRUE 的图形。
#
# axis 指原始数据映射的 x/y 轴，而不是翻转后的显示方向。
# auto 和 both 均对所有离散坐标轴添加背景条纹。
#
# 背景图层放置于原有图层之前，不影响原有 fill scale。
# 根据第一个 panel 确定条纹位置。

#' @title Add Alternating Background Stripes to ggplot
#' @description Add alternating rectangular background stripes
#'   along discrete position scales without replacing existing
#'   fill scales. Supports plots with flipped coordinates.
#' @param p A ggplot object.
#' @param fill A character vector of two alternating colors.
#' @param alpha Opacity of the background stripes.
#' @param axis Original discrete axis on which stripes are added:
#'   "auto", "x", "y", or "both".
#' @details Stripe positions are determined from the first panel.
#'   Plots with free facet scales may require separate background
#'   layers for individual panels.
#' @return A ggplot object with background layers prepended.
#' @export

add_stripe <- function(
  p, fill = c("white", "grey95"), alpha = 1,
  axis = c("auto", "x", "y", "both")
) {
  # 1. Prepare plot and parameters
  axis <- match.arg(axis)
  
  if (!inherits(p, "ggplot")) {
    stop("p must be a ggplot object.")
  }
  
  if (length(fill) != 2L) {
    stop("fill must contain two colors.")
  }
  
  # 2. Determine discrete position scales
  scales <- ggplot2::layer_scales(p)
  
  x_scale <- scales$x
  y_scale <- scales$y
  
  x_discrete <- x_scale$is_discrete()
  y_discrete <- y_scale$is_discrete()
  
  if (axis == "x") y_discrete <- FALSE
  if (axis == "y") x_discrete <- FALSE
  
  stripe_layers <- list()
  
  # 3. Prepare stripes along the x scale
  if (x_discrete) {
    x_position <- seq_along(x_scale$get_limits())
    
    x_df <- data.frame(
      xmin = x_position - .5,
      xmax = x_position + .5,
      fill_index = rep(1:2, length.out = length(x_position))
    )
    
    for (i in seq_along(fill)) {
      stripe_layers[[length(stripe_layers) + 1L]] <-
        ggplot2::geom_rect(
          data = x_df[x_df$fill_index == i, , drop = FALSE],
          ggplot2::aes(xmin = xmin, xmax = xmax),
          ymin = -Inf, ymax = Inf,
          fill = fill[i], alpha = alpha, color = NA,
          inherit.aes = FALSE, show.legend = FALSE
        )
    }
  }
  
  # 4. Prepare stripes along the y scale
  if (y_discrete) {
    y_position <- seq_along(y_scale$get_limits())
    
    y_df <- data.frame(
      ymin = y_position - .5,
      ymax = y_position + .5,
      fill_index = rep(1:2, length.out = length(y_position))
    )
    
    for (i in seq_along(fill)) {
      stripe_layers[[length(stripe_layers) + 1L]] <-
        ggplot2::geom_rect(
          data = y_df[y_df$fill_index == i, , drop = FALSE],
          ggplot2::aes(ymin = ymin, ymax = ymax),
          xmin = -Inf, xmax = Inf,
          fill = fill[i], alpha = alpha, color = NA,
          inherit.aes = FALSE, show.legend = FALSE
        )
    }
  }
  
  # 5. Prepend background layers
  p$layers <- c(stripe_layers, p$layers)
  
  return(p)
}


#### scale_fill_extend 20261211 ####

# 扩展 RColorBrewer 离散填充颜色
#
# palette   : RColorBrewer 调色板名称
# direction : 1 为原始颜色顺序，-1 为反向顺序
# begin     : 渐变调色板起始位置，范围为 0-1
# end       : 渐变调色板终止位置，范围为 0-1
# aesthetics: 颜色映射对象
# ...       : 传递给 ggplot2::discrete_scale() 的额外参数
#
# 根据 RColorBrewer 调色板类型自动生成颜色：
#   div : 发散型调色板，使用颜色插值
#   seq : 顺序型调色板，使用颜色插值
#   qual: 定性调色板，颜色不足时循环使用
#
# begin 和 end 仅适用于 div 和 seq 类型。
# direction 适用于所有调色板类型。

#' @title Extend Brewer Fill Scales
#' @description Generate extended discrete color scales from
#'   RColorBrewer palettes. Sequential and diverging palettes
#'   are interpolated, whereas qualitative palettes are recycled.
#' @param palette Name of an RColorBrewer palette.
#' @param direction Color order: 1 for the original order
#'   or -1 for the reversed order.
#' @param begin Starting position of sequential or diverging
#'   palettes, between 0 and 1.
#' @param end Ending position of sequential or diverging
#'   palettes, between 0 and 1.
#' @param aesthetics Aesthetic or aesthetics to which the scale applies.
#' @param ... Additional arguments passed to
#'   `ggplot2::discrete_scale()`.
#' @return A discrete ggplot2 color scale.
#' @export

scale_fill_extend <- function(
  palette = "Spectral", direction = 1,
  begin = 0, end = 1, ..., aesthetics = "fill"
) {
  # 1. Prepare Brewer palette
  info <- RColorBrewer::brewer.pal.info[palette, ]
  cols <- RColorBrewer::brewer.pal(info$maxcolors, palette)
  
  # 2. Generate palette function
  if (info$category == "qual") {
    # Recycle qualitative colors
    if (direction == -1) cols <- rev(cols)
    
    palette_fun <- function(n) {
      rep(cols, length.out = n)
    }
    
  } else {
    # Interpolate sequential and diverging colors
    if (begin < 0 || end > 1 || begin > end) {
      stop("begin and end must satisfy 0 <= begin <= end <= 1.")
    }
    
    ramp <- grDevices::colorRamp(cols)
    
    palette_fun <- function(n) {
      if (n == 0L) return(character(0))
      
      position <- seq(begin, end, length.out = n)
      if (direction == -1) position <- rev(position)
      
      grDevices::rgb(ramp(position), maxColorValue = 255)
    }
  }
  
  # 3. Construct discrete scale
  result <- ggplot2::discrete_scale(
    aesthetics = aesthetics,
    palette = palette_fun,
    ...
  )
  
  return(result)
}


#### scale_color_extend 20261211 ####

# 扩展 RColorBrewer 离散颜色
#
# palette  : RColorBrewer 调色板名称
# direction: 颜色排列方向
# begin    : 渐变调色板起始位置，范围为 0-1
# end      : 渐变调色板终止位置，范围为 0-1
# ...      : 传递给 ggplot2::discrete_scale() 的额外参数
#
# 复用 scale_fill_extend() 的颜色生成逻辑。

#' @title Extend Brewer Color Scales
#' @description Generate extended discrete color scales using
#'   interpolation or recycling according to the Brewer palette type.
#' @inheritParams scale_fill_extend
#' @return A discrete ggplot2 color scale.
#' @export

scale_color_extend <- function(
  palette = "Spectral", direction = 1,
  begin = 0, end = 1, ...
) {
  result <- scale_fill_extend(
    palette = palette, direction = direction,
    begin = begin, end = end,
    ..., aesthetics = "colour"
  )
  
  return(result)
}