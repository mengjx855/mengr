#### .match_distance_method ####

.match_distance_method <- function(method) {
  ## 上层函数常用 c(default, alternatives) 展示选项，缺省时取第一个
  if (length(method) > 1L) method <- method[[1L]]
  
  match.arg(
    method,
    c(
      "bray", "jaccard", "euclidean", "manhattan", "canberra",
      "kulczynski", "gower", "altGower", "morisita", "horn",
      "mountford", "raup", "binomial", "chao", "cao",
      "mahalanobis", "unifrac"
    )
  )
}

#### .match_transform_method ####

.match_transform_method <- function(method) {
  if (is.null(method)) {
    return(NULL)
  }
  ## 上层函数常用 c(default, alternatives) 展示选项，缺省时取第一个
  if (length(method) > 1L) method <- method[[1L]]
  
  match.arg(
    method,
    c(
      "hellinger", "total", "max", "frequency", "normalize",
      "range", "rank", "rrank", "standardize", "pa",
      "chi.square", "log", "clr", "rclr", "alr"
    )
  )
}

.default_group_colors <- c(
  "#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3",
  "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3"
)
