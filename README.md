# mengr

我的个人 R 工具包，主要用于微生物组、转录组和单细胞分析，也收录常用的统计检验、建模和绘图函数。

[常用函数](#常用函数) · [最小示例](#最小示例) · [安装与路径](#安装与路径) · [源码维护](#源码维护)

## 常用函数

在项目根目录调试时，用 `pkgload::load_all(".", export_all = FALSE)` 加载当前源码。
日常分析用 `library(mengr)` 加载已安装的版本。两者的版本号可能相同，函数列表却有差异。

```r
library(mengr)
packageVersion("mengr")
grep("^profile_", getNamespaceExports("mengr"), value = TRUE)
?profile_collapse
```

### 丰度表与群落分析

| 想做什么 | 常用入口 |
| --- | --- |
| 转相对丰度、对数或组成数据 | `profile_trans_ra()`、`profile_trans_log2()`、`profile_trans_clr()`、`profile_trans_hellinger()` |
| 按检出率或丰度筛选 | `profile_prevalence()`、`profile_filter()`、`profile_top_n()`、`profile_top_frac()` |
| 按样本分组汇总 | `profile_collapse()`、`profile_statistics()` |
| 按特征注释合并行 | `profile_aggregate()`、`profile_kegg_aggregate()` |
| 拆分分类信息、画组成图 | `taxa_split()`、`taxa_trans()`、`plot_compos()`、`plot_taxa_boxplot()` |
| 计算多样性与组间差异 | `calc_alpha()`、`calc_distance()`、`calc_beta()`、`calc_betadisper()` |
| 看稀释曲线和丰度排序 | `calc_specaccum_by_depth()`、`plot_specaccum_by_depth()`、`plot_rankabund()` |
| 提取排序坐标 | `calc_pca()`、`calc_pcoa()`、`calc_nmds()` |
| 绘制排序图 | `plot_pca()`、`plot_pcoa()`、`plot_nmds()`、`plot_dbrda()` |

### 统计与建模

| 想做什么 | 常用入口 |
| --- | --- |
| 整体检验与两两比较 | `calc_group_p()`、`calc_pairwise_p()` |
| 按特征批量检验 | `calc_group_p_profile()`、`calc_pairwise_p_profile()`、`difference_analysis()` |
| 比较效应大小 | `calc_stamp()`、`plot_stamp()`、`calc_metafor()` |
| 相关分析与网络 | `calc_correlation()`、`tidy_correlation()`、`tidy_graph_from_adjacency()` |
| Mantel 检验与绘图 | `calcu_mantel()`、`plot_mantel_lower()`、`plot_mantel_upper()` |
| ROC 与特征区分能力 | `calcu_feature_auc()`、`plot_roc()`、`plot_roc_multiple()` |
| 交叉验证 | `lasso_kfold()`、`rf_kfold()`、`svm_kfold()` |
| 独立数据集验证 | `lasso_next_validate()`、`rf_next_validate()`、`svm_next_validate()` |

### 转录组、单细胞与绘图

| 想做什么 | 常用入口 |
| --- | --- |
| 标准化 read counts | `rc2tpm()`、`rc2fpkm()`、`rc2rpm()` |
| 处理批次效应 | `remove_batch_combat()`、`remove_batch_limma()` |
| RNA-seq 差异分析 | `run_deseq2_diff()`、`run_limma_diff()`、`run_voom_diff()` |
| 展示富集结果 | `plot_enrich_bar()`、`plot_enrich_circular_bar()`、`plot_gsea_barcode()` |
| 查看 marker 和模块评分 | `scrna_feature_plots()`、`scrna_violin_plot()`、`scrna_module_score()`、`scrna_module_violin_plot()` |
| 汇总与比较基因表达 | `scrna_summarise_key_genes()`、`scrna_compare_key_genes()` |
| 比较细胞组成 | `scrna_summarise_key_cells()`、`scrna_compare_key_cells()`、`scrna_cell_composition_plot()` |
| 查看空间区域与细胞通讯 | `strna_overview_plot()`、`strna_rank_roi()`、`strna_roi_plot()`、`cellchat_run()` |
| 绘制分类组成与流向 | `plot_pie()`、`plot_circlepack()`、`plot_sankey()` |
| 通用统计图与配色 | `plot_boxplot()`、`plot_heatmap()`、`plot_volcano()`、`pald()`、`palc()` |

旧脚本找不到函数时，先查 [NAMESPACE](NAMESPACE)。例如 PCA 已改用 `calc_pca()`，
Mantel 检验仍用 `calcu_mantel()`。不要全局替换前缀。

## 最小示例

### 从计数表到分组均值

多数 `profile_*` 函数约定**行是特征，列是样本**。`sample_meta` 每行对应一个样本，
`feature_meta` 每行对应一个特征。这里故意打乱元数据顺序，再按样本名核对和排列。

```r
profile_df <- data.frame(
  S1 = c(10, 30, 60), S2 = c(40, 40, 120),
  S3 = c(40, 10, 50), S4 = c(30, 30, 40),
  S5 = c(12, 48, 40), S6 = c(18, 32, 50),
  S7 = c(36, 18, 46), S8 = c(34, 28, 38),
  row.names = c("A", "B", "C"), check.names = FALSE
)
sample_meta <- data.frame(
  sample = c("S3", "S1", "S4", "S2", "S7", "S5", "S8", "S6"),
  group = rep(c("case", "control"), 4)
)

stopifnot(
  !anyDuplicated(sample_meta$sample),
  setequal(colnames(profile_df), sample_meta$sample)
)
sample_meta <- sample_meta[match(colnames(profile_df), sample_meta$sample), ]

profile_ra_df <- profile_trans_ra(profile_df, base = 1)
group_df <- profile_collapse(profile_ra_df, sample_meta, method = "mean")
group_df
```

`base = 1` 返回比例，`base = 100` 返回百分比。这里先按样本归一化，再求组内均值，
所以每个样本权重相同。特征 A 在对照组的均值为 `(0.10 + 0.20 + 0.12 + 0.18) / 4 = 0.15`。

### 提取 PCA 坐标并绘制 PCoA

沿用上面的样本级数据。示例只展示排序结果，关闭 PERMANOVA。

```r
pca_result <- calc_pca(profile_ra_df)
pca_result$point

pcoa_plot <- plot_pcoa(
  profile = profile_ra_df, sample_meta = sample_meta,
  sample_col = "sample", group_col = "group",
  permanova = FALSE
)
pcoa_plot
```

### 类别组成与配色

```r
composition_df <- data.frame(name = c("A", "B", "C", "D"), n = c(40, 30, 20, 10))
plot_pie(composition_df)
plot_circlepack(composition_df, add_percent = TRUE)

pald("Set2", n = 4)
palc("BlWhRe", n = 20)
```

## 安装与路径

当前源码版本为 `0.0.4`，要求 R ≥ 4.1.0。两台机器常用 R 4.4.3。

| 项目 | Windows 本地 | Linux 工作站 |
| --- | --- | --- |
| 源码 | `F:/R_proj/mengr` | `/data/mengjx/R_proj/mengr` |
| 个人包目录 | `E:/SoftwareData/R/win-library/4.4` | `/home/mengjx/.R/library/4.4` |
| 外部数据库 | `F:/database` | `/home/mengjx/database` |

在新 R 会话中选好包目录，再按需选择一种安装方式。

```r
lib_dir <- if (.Platform$OS.type == "windows") {
  "E:/SoftwareData/R/win-library/4.4"
} else {
  "/home/mengjx/.R/library/4.4"
}
.libPaths(c(lib_dir, .libPaths()))
```

从 [GitHub 主分支](https://github.com/mengjx855/mengr) 安装已推送的代码。

```r
remotes::install_github("mengjx855/mengr@main", lib = lib_dir, upgrade = "never")
```

从本地安装时，在项目根目录运行，先用下方构建命令生成源码包。

```r
install.packages("mengr_0.0.4.tar.gz", repos = NULL, type = "source", lib = lib_dir)
library(mengr)
find.package("mengr")
```

分析依赖按需安装，见 [DESCRIPTION](DESCRIPTION)。例如圆形打包图需要
`ggraph`、`tidygraph` 和 `withr`，桑基图需要 `ggsankey`。
`load_kegg_info()` 默认读取包内数据库，可用 `database` 指定外部文件。
查看已安装包的数据库目录可运行 `system.file("database", package = "mengr")`。

## 源码维护

在项目根目录的 PowerShell 中构建和检查源码包。

```powershell
$env:R_LIBS_USER = "E:/SoftwareData/R/win-library/4.4"
& "D:/R/R-4.4.3/bin/Rscript.exe" "tools/audit-roxygen.R"
& "D:/R/R-4.4.3/bin/R.exe" CMD build --no-manual --no-build-vignettes .
& "D:/R/R-4.4.3/bin/R.exe" CMD check --no-manual mengr_0.0.4.tar.gz
```

只更新导出列表可运行 `roxygen2::roxygenise(".", roclets = "namespace")`。
部分帮助页在 `man/` 中手工补充过，重新生成 Rd 前先把需要保留的文字同步回源码注释。

[函数分类](FUNCTION_REFERENCE.md) · [历史迁移记录](MIGRATION_NOTES.md) · [更新日志](NEWS.md) · [代码风格](STYLE_GUIDE.md) · [MIT 许可](LICENSE)
