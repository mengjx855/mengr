#### Jin-Xin Meng, jinxmeng@zju.edu.cn, 20241029, 20261118 ####

# 20241029: create functions.
# 20261118: format the functions without changing the original logic

#### plot_msa 20261118 ####

# 绘制蛋白质多序列比对结果
#
# path     : FASTA 格式的蛋白质多序列比对文件
# width    : 每个比对区块显示的氨基酸位点数
# font_size: 氨基酸字符的字体大小
#
# 使用 Biostrings 读取已经完成比对的蛋白质序列。
# 将各条序列拆分为单个氨基酸，并按 width 分块绘制。
# 最后一个区块不足 width 时，使用空白位点补齐。
# 使用固定氨基酸配色，通过 cowplot 纵向组合所有区块。
#
# 返回 cowplot 组合的 ggplot 对象。

#' @title Plot Protein Multiple Sequence Alignment
#' @description Visualize an aligned protein FASTA file as a sequence
#'   alignment plot, with amino acid coloring and optional position blocks.
#' @param path Path to an aligned protein FASTA file.
#' @param width Number of alignment positions displayed per block.
#' @param font_size Text size of amino acid characters.
#' @return A ggplot-compatible object combining all alignment blocks.
#' @export

plot_msa <- function(path, width = 80, font_size = 2) {
  ## 1. 读取 alignment，并把每条序列拆成单字符列
  sequence_list <- Biostrings::readAAMultipleAlignment(path) |>
    as.character() |>
    as.list()
  
  msa <- purrr::map2_dfc(
    sequence_list, names(sequence_list), \(sequence, sequence_name) {
      data.frame(aa = unlist(stringr::str_split(sequence, ""))) |>
        dplyr::rename(!!sequence_name := aa)
    }
  ) |>
    tibble::rownames_to_column("site") |>
    dplyr::mutate(site = as.integer(.data$site))
  
  # 2. Calculate alignment blocks
  seq_lens <- nrow(msa)
  num_seqs <- ceiling(seq_lens / width)
  total_lens <- num_seqs * width
  num_ids <- ncol(msa) - 1L
  
  # 按 width 将比对位点分为多个区块
  data <- purrr::map2(
    seq(0, width * (num_seqs - 1), by = width),
    seq(width, width * num_seqs, by = width),
    \(x, y) {
      msa |>
        dplyr::filter(.data$site >= x + 1, .data$site <= y) |>
        tidyr::pivot_longer(
          cols = -site,
          names_to = "name",
          values_to = "aa"
        ) |>
        dplyr::mutate(
          site = factor(.data$site, levels = seq(x + 1, y))
        )
    }
  ) |>
    rlang::set_names(paste0("seq_", seq_len(num_seqs)))
  
  # 最后一个区块不足 width 时，补齐空白位点
  if (seq_lens < total_lens) {
    last_start <- (num_seqs - 1L) * width + 1L
    
    blank_df <- tidyr::expand_grid(
      site = seq(seq_lens + 1L, total_lens),
      name = names(sequence_list)
    ) |>
      dplyr::mutate(
        aa = " ",
        site = factor(
          .data$site,
          levels = seq(last_start, total_lens)
        )
      )
    
    data[[num_seqs]] <- dplyr::bind_rows(
      data[[num_seqs]], blank_df
    )
  }
  
  # 3. Define amino acid colors
  aa_col <- c(
    "E" = "#ff6d6d", "D" = "#ff6d6d", "P" = "#f2be3c", "A" = "#f2be3c", "V" = "#f2be3c",
    "M" = "#f2be3c", "L" = "#f2be3c", "I" = "#f2be3c", "G" = "#f2be3c", "K" = "#769dcc",
    "R" = "#769dcc", "H" = "#769dcc", "N" = "#74ce98", "T" = "#74ce98", "C" = "#74ce98",
    "Q" = "#74ce98", "S" = "#74ce98", "F" = "#ffff66", "Y" = "#ffff66", "W" = "#ffff66",
    "-" = "#ffffff", " " = "#ffffff"
  )

  # 4. Plot each alignment block
  plots <- purrr::map(data, \(x) {
    site_range <- range(as.integer(as.character(x$site)))
    ggplot2::ggplot(x, ggplot2::aes(x = .data$site, y = .data$name)) +
      ggplot2::geom_tile(
        ggplot2::aes(fill = .data$aa), color = "white",
        linewidth = 0.4, show.legend = FALSE
      ) +
      ggplot2::geom_text(ggplot2::aes(label = .data$aa), size = font_size) +
      ggplot2::scale_x_discrete(
        breaks = as.character(site_range),
        labels = as.character(site_range)
      ) +
      ggplot2::scale_fill_manual(
        values = aa_col, na.value = "white"
      ) +
      ggplot2::coord_fixed() +
      ggplot2::labs(x = NULL, y = NULL) +
      ggplot2::theme_void() +
      ggplot2::theme(
        axis.line = ggplot2::element_blank(),
        axis.text = ggplot2::element_text(size = 8),
        axis.text.y = ggplot2::element_text(
          size = 8, face = "italic", hjust = 1
        ),
        axis.ticks = ggplot2::element_blank()
      )
  })
  
  # 5. Combine alignment blocks
  p <- patchwork::wrap_plots(plots, ncol = 1) & 
    ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))
  
  p
}
