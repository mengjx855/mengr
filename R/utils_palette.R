#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20240304, 20261103 ####

# 20250418: update function.
# 20250727: update function.
# 20260407: add some palette.
# 20260905: add some new continuous palette.
# 20260916: integrate additional gradients into `palc()`, remove top-level package attachment, and standardize documentation.
# 20260923: remove Chinese text from Roxygen documentation.
# 20261029: standardize spacing in the newly added pastel12 palette.
# 20261103: add new discrete palette Contrast6.

#### palette data ####
.pal_sets <- list(
  npg = c(
    "#e64b35", "#4dbbd5", "#00a087", "#3c5488", "#f39b7f",
    "#8491b4", "#91d1c2", "#dc0000", "#7e6148", "#b09c85"
  ),
  aaas = c(
    "#3b4992", "#ee0000", "#008b45", "#631879", "#008280",
    "#bb0021", "#5f559b", "#a20056", "#808180", "#1b1919"
  ),
  nejm = c(
    "#bc3c29", "#0072b5", "#e18727", "#20854e", "#7876b1",
    "#6f99ad", "#ffdc91", "#ee4c97"
  ),
  lancet = c(
    "#00468b", "#ed0000", "#42b540", "#0099b4", "#925e9f",
    "#fdaf91", "#ad002a", "#adb6b6", "#1b1919"
  ),
  jama = c(
    "#374e55", "#df8f44", "#00a1d5", "#b24745", "#79af97",
    "#6a6599", "#80796b"
  ),
  jco = c(
    "#0073c2", "#efc000", "#868686", "#cd534c", "#7aa6dc",
    "#003c67", "#8f7700", "#3b3b3b", "#a73030"
  ),
  usscgb = c(
    "#ff0000", "#ff9900", "#ffcc00", "#00ff00", "#6699ff",
    "#cc33ff", "#99991e", "#999999", "#ff00cc", "#cc0000",
    "#ffcccc", "#ffff00", "#ccff00", "#358000", "#0000cc",
    "#99ccff", "#00ffff", "#ccffff", "#9900cc", "#cc99ff",
    "#996600", "#666600", "#666666", "#cccccc", "#79cc3d",
    "#cccc99"
  ),
  d3 = c(
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
    "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5",
    "#c49c94", "#f7b6d2", "#c7c7c7", "#dbdb8d", "#9edae5"
  ),
  locuszoom = c(
    "#d43f3a", "#eea236", "#5cb85c", "#46b8da", "#357ebd",
    "#9632b8", "#b8b8b8"
  ),
  uchicago = c(
    "#800000", "#767676", "#ffa319", "#8a9045", "#155f83",
    "#c16622", "#8f3931", "#58593f", "#350e20"
  ),
  startrek = c(
    "#cc0c00", "#5c88da", "#84bd00", "#ffcd00", "#7c878e",
    "#00b5e2", "#00af66"
  ),
  tron = c(
    "#ff410d", "#6ee2ff", "#f7c530", "#95cc5e", "#d0dfe6",
    "#f79d1e", "#748aa6"
  ),
  futurama = c(
    "#ff6f00", "#c71000", "#008ea0", "#8a4198", "#5a9599",
    "#ff6348", "#84d7e1", "#ff95a8", "#3d3b25", "#ade2d0",
    "#1a5354", "#3f4041"
  ),
  simpsons = c(
    "#fed439", "#709ae1", "#8a9197", "#d2af81", "#fd7446",
    "#d5e4a2", "#197ec0", "#f05c3b", "#46732e", "#71d0f5",
    "#370335", "#075149", "#c80813", "#91331f", "#1a9993",
    "#fd8cc1"
  ),
  igv      = c("#5773cc", "#ffb900"),
  xxx      = c("#4DBBD5", "#ff5a5f", "#ffb400", "#007a87"),
  Rainbow1 = c(
    "#FF0000", "#FF4D00", "#FF9900", "#FFE500", "#CCFF00",
    "#80FF00", "#33FF00", "#00FF19", "#00FF66", "#00FFB2",
    "#00FFFF", "#00B3FF", "#0066FF", "#001AFF", "#3300FF",
    "#7F00FF", "#CC00FF", "#FF00E6", "#FF0099", "#FF004D"
  ),
  Rainbow2 = c(
    "#f04e40", "#f26335", "#f3732d", "#f68424", "#f99d28",
    "#fdb82a", "#f6cc34", "#e3d63c", "#d4e04c", "#b1d353",
    "#8fc958", "#6fc162", "#60bf88", "#39beab", "#1db6c7",
    "#2899ce", "#3b7cbf", "#3769b3", "#2e56a6", "#22439c"
  ),
  Rainbow3 = c(
    "#f3732d", "#f68424", "#f99d28", "#fdb82a", "#f6cc34",
    "#e3d63c", "#d4e04c", "#b1d353", "#8fc958", "#6fc162",
    "#60bf88", "#39beab", "#1db6c7", "#2899ce", "#3b7cbf",
    "#3769b3"
  ),
  Rainbow4 = c(
    "#f99d28", "#fdb82a", "#f6cc34", "#e3d63c", "#d4e04c",
    "#b1d353", "#8fc958", "#6fc162", "#60bf88", "#39beab",
    "#1db6c7", "#2899ce"
  ),
  Rainbow5 = c(
    "#f57c6e", "#f2b56e", "#fbe79e", "#84c3b7", "#88d7da",
    "#71b8ed", "#b8aeea", "#f2a8da"
  ),
  pastel12 = c(
    "#60B6C4", "#F6C36B", "#F49574", "#CCA4F2", "#86C364",
    "#8DB5E7", "#FE88BD", "#C5D96C", "#74CDA0", "#9F88E2",
    "#CCA476", "#B5B5B5"
  ),
  Spectral = c(
    "#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B",
    "#FFFFBF", "#E6F598", "#ABDDA4", "#66C2A5", "#3288BD",
    "#5E4FA2"
  ),
  dusk = c(
    "#274753", "#297270", "#299d8f", "#8ab07c", "#e7c66b",
    "#f3a361", "#e66d50"
  ),
  gentle = c(
    "#a1a9d0", "#f0988c", "#b883d3", "#9e9e9e", "#cfeaf1",
    "#c4a5de", "#f6cae5", "#96cccb"
  ),
  Set2 = c(
    "#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854",
    "#ffd92f", "#e5c494", "#b3b3b3"
  ),
  hue = c(
    "#f8766d", "#ea8331", "#d89000", "#c09b00", "#a3a500",
    "#7cae00", "#39b600", "#00bb4e", "#00bf7d", "#00c1a3",
    "#00bfc4", "#00bae0", "#00b0f6", "#35a2ff", "#9590ff",
    "#c77cff", "#e76bf3", "#fa62db", "#ff62bc", "#ff6a98"
  ),
  Set3 = c(
    "#80b1d3", "#b3de69", "#fdb462", "#8dd3c7", "#bc80bd",
    "#fb8072", "#ffed6f", "#fccde5", "#bebada", "#ccebc5",
    "#ffffb3", "#d9d9d9"
  ),
  Accent = c(
    "#7fc97f", "#beaed4", "#fdc086", "#ffff99", "#386cb0",
    "#f0027f", "#bf5b17", "#666666"
  ),
  Paired = c(
    "#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99",
    "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a",
    "#ffff99", "#b15928"
  ),
  Paired2 = c(
    "#4e79a7", "#a0cbe8", "#f28e2b", "#ffbe7d", "#59a14f",
    "#8cd17d", "#b6992d", "#f1ce63", "#499894", "#86bcb6",
    "#e15759", "#ff9d9a", "#79706e", "#bab0ac", "#d37295",
    "#fabfd2", "#b07aa1", "#d4a6c8", "#9d7660", "#d7b5a6"
  ),
  Contrast2 = c("#56B4E9", "#E69F00"),
  Contrast3 = c("#f46d43", "#74add1"), # 多种免疫病病毒组研究中病例和对照组用的颜色
  Contrast4 = c("#f77d4d", "#1f78b4"), # MDD, IBS, ACVD 病例对照中的颜色方案
  Contrast5 = c("#f08178", "#69a7bc"),
  Contrast6 = c("#ffb900", "#5773cc"),
  Contrast7 = c("#2563EB", "#DC2626"),
  Contrast7 = c("#30b9eb", "#ecab20", "#81421c"),
  ReYebl = c(
    "#d53e4f", "#fc8d59", "#fee08b", "#ffffbf", "#e6f598",
    "#99d594", "#3288bd"
  ), # 渐变色 红-黄-蓝
  PuWhGr = c(
    "#c51b7d", "#e9a3c9", "#fde0ef", "#f7f7f7", "#e6f5d0",
    "#a1d76a", "#4d9221"
  ), # 渐变色 紫-白-绿
  ReWhBl = c(
    "#b2182b", "#ef8a62", "#fddbc7", "#f7f7f7", "#d1e5f0",
    "#67a9cf", "#2166ac"
  ), # 渐变色 红-白-蓝
  BrWhCy = c(
    "#8c510a", "#d8b365", "#f6e8c3", "#f5f5f5", "#c7eae5",
    "#5ab4ac", "#01665e"
  ) # 渐变色 褐-白-青
)

# colors <- c('#4E79A7','#F28E2B','#E15759','#76B7B2','#59A14F',
#             '#EDC948','#B07AA1','#FF9DA7','#9C755F','#BAB0AC')
# colors <- c('#3C5488','#00A087','#E64B35','#4DBBD5','#F39B7F',
#             '#8491B4','#91D1C2','#DC0000','#7E6148','#B09C85')
# colors <- c('#6B8E8D','#C27D38','#B85450','#8E6C8A','#7A9E59',
#             '#D0A85C','#7F8C8D','#A67C52','#C08A80','#A4B494')
# colors <- c('#3B5BA5','#57A0D3','#6CC3A0','#A1C349','#F2C14E',
#             '#F78154','#D8576B','#8D5A97','#5D576B','#B8B8B8')
# colors <- c('#4E79A7','#F28E2B','#E15759','#76B7B2','#59A14F',
#             '#EDC948','#B07AA1','#FF9DA7','#9C755F','#BAB0AC')
# colors <- c('#9DB8D7','#F9C78E','#EFB1B2','#B6D7D5','#ACCB9D',
#             '#F5E19A','#D1B2C8','#FFC9CF','#C9B3A7','#DED8D6')


#### pald ####
# name: 预设的颜色集, n: 输出颜色的数量, 不指定参数默认输出颜色集的名称
#' Pald utility
#'
#'
#'
#' @param name Name of a discrete palette; `NULL` lists available palettes.
#' @param reverse Whether to reverse the selected color sequence.
#' @param n Requested number of values, features, or results.
#' @param paste Whether palette colors are returned as copy-ready quoted text.
#' @param ... Additional arguments used by the selected discrete-palette provider.
#' @return A character vector of discrete colors, or a copyable `c(...)` string when `paste = TRUE`.
#' @export
pald <- function(name = NULL, reverse = FALSE, n = NULL, paste = FALSE, ...) {
  if (is.null(name) & is.null(n)) {
    vars <- purrr::map2_vec(.pal_sets, names(.pal_sets), ~ paste0(.y, "-", length(.x))) |>
      paste(collapse = ", ")
    return(vars)
  }

  if (!rlang::is_null(name) & !(name %in% names(.pal_sets))) {
    stop("Palette name not found.")
  }

  if (is.null(n)) {
    x <- .pal_sets[[name]]
  }

  if (!is.null(n)) {
    x <- .pal_sets[[name]]
    color_n <- length(x)
    x <- rep(x, times = ceiling(n / color_n))[seq_len(n)]
  }

  if (isTRUE(reverse)) x <- rev(x)

  if (isTRUE(paste)) cat(paste0("'", paste(x, collapse = "','"), "'"))

  if (isFALSE(paste)) {
    return(x)
  }
}

#### pald_show ####
#' Pald Show utility
#'
#'
#'
#' @param name Name of a discrete palette; `NULL` lists available palettes.
#' @param n Requested number of values, features, or results.
#' @param ... Additional arguments forwarded to `pald()`.
#' @return A palette preview or a character summary of available palettes.
#' @export
pald_show <- function(name = NULL, n = NULL, ...) {
  if (is.null(name) & is.null(n)) {
    vars <- purrr::map2_vec(.pal_sets, names(.pal_sets), ~ paste0(.y, "-", length(.x))) |>
      paste(collapse = ", ")
    return(vars)
  }

  color_vec <- pald(name = name, n = n, paste = FALSE)
  if (!is.null(name)) {
    return(scales::show_col(color_vec))
  }
}

#### palc ####
# palc
# name: 预设的颜色集
# n: 输出颜色的数量
# 不指定参数默认输出颜色集的名称
#' Palc utility
#'
#'
#'
#' @param name Name of a continuous palette; `NULL` lists available palettes.
#' @param n Requested number of values, features, or results.
#' @param paste Whether palette colors are returned as copy-ready quoted text.
#' @param ... Additional arguments passed to `grDevices::colorRampPalette()`.
#' @return A character vector of interpolated colors, or a copyable `c(...)` string when `paste = TRUE`.
#' @export
palc <- function(name = NULL, n = NULL, paste = FALSE, ...) {
  palette_names <- c(
    "hue", "YeBr", "BlWhRe", "BrWhCy", "YeWhBl", "ReWhBl", "ReYeBl",
    "ReWhGr", "Rainbow1", "Rainbow2", "Rainbow3", "PiWhCy",
    "Rainbow4", "Rainbow5", "Spectral", "Spectral-light",
    names(.palc_additional_sets)
  )

  if (is.null(name) & is.null(n)) {
    return(paste0(
      "\U0001f60a Palette name as following: ",
      paste(palette_names, collapse = ", ")
    ))
  }

  if (!(!is.null(name) & !is.null(n))) {
    stop("Both name and n must be specified simultaneously")
  }

  if (!rlang::is_null(name) & !(name %in% palette_names)) {
    stop("Palette name not found.")
  }

  if (name == "hue") {
    x <- scales::hue_pal()(n)
  }
  if (name == "YeBr") {
    x <- grDevices::colorRampPalette(c("#F3DA7D", "#A13043"))(n)
  } # 渐变色 黄-褐
  if (name == "BlWhRe") {
    x <- grDevices::colorRampPalette(c("#3288bd", "#ffffff", "#d53e4f"))(n)
  } # 渐变色 蓝-白-红
  if (name == "BrWhCy") {
    x <- grDevices::colorRampPalette(
      c("#a6611a", "#dfc27d", "#f5f5f5", "#80cdc1", "#018571")
    )(n)
  } # 渐变色：褐-白-青
  if (name == "YeWhBl") {
    x <- grDevices::colorRampPalette(
      c("#e66101", "#fdb863", "#f7f7f7", "#b2abd2", "#5e3c99")
    )(n)
  } # 渐变色：黄-白-紫
  if (name == "ReWhBl") {
    x <- grDevices::colorRampPalette(
      c("#ca0020", "#f4a582", "#f7f7f7", "#92c5de", "#0571b0")
    )(n)
  } # 渐变色：红-白-蓝
  if (name == "ReYeBl") {
    x <- grDevices::colorRampPalette(
      c("#d7191c", "#fdae61", "#ffffbf", "#abd9e9", "#2c7bb6")
    )(n)
  } # 渐变色：红-黄-蓝
  if (name == "ReWhGr") {
    x <- grDevices::colorRampPalette(
      c("#f46d43", "#fee08b", "#ffffff", "#d9ef8b", "#66bd63")
    )(n)
  } # 渐变色：红-白-绿
  if (name == "PiWhCy") {
    x <- grDevices::colorRampPalette(c(
      "#de77ae", "#f1b6da", "#fde0ef", "#ffffff", "#c7eae5",
      "#80cdc1", "#35978f"
    ))(n)
  } # 渐变色 粉-白-青
  if (name == "Rainbow1") {
    x <- grDevices::colorRampPalette(c(
      "#FF0000", "#FF4D00", "#FF9900", "#FFE500", "#CCFF00",
      "#80FF00", "#33FF00", "#00FF19", "#00FF66", "#00FFB2",
      "#00FFFF", "#00B3FF", "#0066FF", "#001AFF", "#3300FF",
      "#7F00FF", "#CC00FF", "#FF00E6", "#FF0099", "#FF004D"
    ))(n)
  }
  if (name == "Rainbow2") {
    x <- grDevices::colorRampPalette(c(
      "#f04e40", "#f26335", "#f3732d", "#f68424", "#f99d28",
      "#fdb82a", "#f6cc34", "#e3d63c", "#d4e04c", "#b1d353",
      "#8fc958", "#6fc162", "#60bf88", "#39beab", "#1db6c7",
      "#2899ce", "#3b7cbf", "#3769b3", "#2e56a6", "#22439c"
    ))(n)
  }
  if (name == "Rainbow3") {
    x <- grDevices::colorRampPalette(c(
      "#f3732d", "#f68424", "#f99d28", "#fdb82a", "#f6cc34",
      "#e3d63c", "#d4e04c", "#b1d353", "#8fc958", "#6fc162",
      "#60bf88", "#39beab", "#1db6c7", "#2899ce", "#3b7cbf",
      "#3769b3"
    ))(n)
  }
  if (name == "Rainbow4") {
    x <- grDevices::colorRampPalette(c(
      "#f99d28", "#fdb82a", "#f6cc34", "#e3d63c", "#d4e04c",
      "#b1d353", "#8fc958", "#6fc162", "#60bf88", "#39beab",
      "#1db6c7", "#2899ce"
    ))(n)
  }
  if (name == "Rainbow5") {
    x <- grDevices::colorRampPalette(c(
      "#f57c6e", "#f2b56e", "#fbe79e", "#84c3b7", "#88d7da",
      "#71b8ed", "#b8aeea", "#f2a8da"
    ))(n)
  }
  if (name == "Spectral") {
    x <- grDevices::colorRampPalette(c(
      "#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B",
      "#FFFFBF", "#E6F598", "#ABDDA4", "#66C2A5", "#3288BD",
      "#5E4FA2"
    ))(n)
  }
  if (name == "Spectral-light") {
    x <- grDevices::colorRampPalette(c(
      "#F46D43", "#FDAE61", "#FEE08B", "#FFFFBF", "#E6F598",
      "#ABDDA4", "#66C2A5", "#3288BD"
    ))(n)
  }
  if (name %in% names(.palc_additional_sets)) {
    x <- grDevices::colorRampPalette(.palc_additional_sets[[name]])(n)
  }

  return(x)
}

#### palc_show ####
#' Palc Show utility
#'
#'
#'
#' @param name Name of a continuous palette.
#' @param n Requested number of values, features, or results.
#' @param ... Additional arguments forwarded to `palc()`.
#' @return A palette preview or a character summary of available palettes.
#' @export
palc_show <- function(name = NULL, n = 2, ...) {
  color_vec <- palc(name = name, n = n, paste = FALSE)
  if (!is.null(name)) {
    return(scales::show_col(color_vec))
  }
}


# 新增连续渐变色。保存锚点而不是在 source 时创建多个顶层函数。
.palc_additional_sets <- list(
  rubl_1 = c("#7A4723", "#D9C7B8", "#B4E3EF", "#24A8D8"),
  rbgs_1 = c("#A8154C", "#F9C9B1", "#B7E0C8", "#36B17F"),
  rubl_2 = c("#222222", "#C4C4C4", "#FFF1CC", "#FFB017"),
  rbgs_2 = c("#1F4E79", "#A6C2DA", "#FFE5BC", "#FF9A36"),
  rubl_3 = c("#991A1A", "#E5C3C3", "#C7D9BC", "#678A5C"),
  rbgs_3 = c("#560FB8", "#C9A4ED", "#FFE3B0", "#FFA02B"),
  rubl_4 = c("#0F5F83", "#9DD3E7", "#F7BABA", "#EE6464"),
  rbgs_4 = c("#470C7A", "#B087CF", "#D3EAA2", "#72C136"),
  rubl_5 = c("#99281B", "#D9C4BB", "#B3D2CB", "#529890"),
  rbgs_5 = c("#097C8E", "#97C9CC", "#FFE3BC", "#FFA52F"),
  rubl_6 = c("#5F1563", "#D4B1D6", "#E8F2C9", "#83C647"),
  rbgs_6 = c("#103B73", "#A1B9D8", "#FFE2B0", "#FF5C22"),
  rubl_7 = c("#07613A", "#88B29A", "#F7B4BB", "#D93A56"),
  rbgs_7 = c("#0C3572", "#859CC0", "#FFE1B1", "#FF5B2B"),
  rubl_8 = c("#661F30", "#C3A8A8", "#B2E1D0", "#3B9970"),
  rbgs_8 = c("#550EA7", "#C9A7EC", "#FFE4A7", "#FFAB00"),
  rubl_9 = c("#7A4722", "#E2D2C2", "#A3E0EF", "#22A7D9"),
  rbgs_9 = c("#A7144B", "#F8C8B0", "#70C8B1", "#35B07E"),
  rubl_10 = c("#212121", "#C3C3C3", "#FFF0CB", "#FFAF16"),
  rbgs_10 = c("#1E4D78", "#A5C1D2", "#FFE4BB", "#FF9935"),
  rubl_11 = c("#981919", "#E4C2C2", "#C6D8BB", "#66895B"),
  rbgs_11 = c("#550EA7", "#C8A3EC", "#FFE2AF", "#FF9F2A"),
  rubl_12 = c("#0E5E82", "#9CD2E6", "#F6B9BA", "#ED6363"),
  rbgs_12 = c("#460B79", "#9158D6", "#D2E9A1", "#A3D865"),
  rubl_13 = c("#98271A", "#D8C3BA", "#B2D1CA", "#51978F"),
  rbgs_13 = c("#087B8D", "#96C8CB", "#FFE2BB", "#FFA42E"),
  rubl_14 = c("#5E1462", "#D3B0D5", "#E7F1C8", "#82C546"),
  rbgs_14 = c("#0F3A72", "#5175A9", "#FFA64E", "#FF5B21"),
  rubl_15 = c("#066039", "#87B199", "#F6B3BA", "#D83955"),
  rbgs_15 = c("#0B3471", "#849BBF", "#FFE0B0", "#FF5A2A"),
  rubl_16 = c("#651E2F", "#C2A7A7", "#B1E0CF", "#3A986F"),
  rbgs_16 = c("#540DA6", "#C8A6EB", "#FFE3A6", "#FFAA00")
)
