# mengr 0.0.4

- 同步当前源码的帮助页和导出列表，更新 README 的常用函数、分析示例和安装说明。

## Development notes (2026-10-29)

- `scrna_module_score()`：修正未定义的 `marker_sets` 引用，明确调用
  `Seurat::AddModuleScore()`；重复计算覆盖同名 score 列，避免重复列名。
  少于两个匹配基因的模块仍跳过，但现在给出警告而不再误报成功。
- `scrna_module_violin_plots()`：补齐命名空间；带名称的细胞身份按细胞名对齐，
  检查 score 列；仅移除结尾的 `_score`。
- 上述两个模块函数补充英文帮助并导出；保留 `active.ident` 参数以避免接口改名。
- `scrna_reduction_plot()`：明确使用 `stats::median()`。
- `plot_boxplot()`：移除不存在的 `y_from_zero` 参数说明，说明统计比较范围。
- profile 转换保留当前算法，补充相对丰度转换的缺失值处理说明。
- 整理所改文件的日期记录、缩进和调色板空格；版本保持 `0.0.3`。

# mengr 0.0.3

## 包名与版本

- 包名由 `mengR` 改为全小写 `mengr`；加载方式相应改为 `library(mengr)`。
- GitHub 仓库名、源码目录示例、构建包文件名和包级帮助统一使用 `mengr`。
- 配置 option 由 `mengR.database` 改为 `mengr.database`；环境变量
  `MENGR_DATABASE` 保持不变。
- 版本升级为 `0.0.3`。

## API 与帮助文档

- 新增 `plot_circlepack()`，用于绘制类别组成的圆形打包图。
- 新增 `aggregate_df()`，按样本元数据分组汇总数值特征。
- 将表示样本元数据表的 `group` 参数统一改为 `sample_meta`；独立训练/验证接口中的
  `group_x` 和 `group_y` 改为 `sample_meta_x` 和 `sample_meta_y`。
- 将 feature 注释表参数统一为 `feature_meta`，包括 `profile_aggregate()`、
  `calcu_mantel()` 和 `calcu_men()`；`calcu_men()` 原来的 `sample_metadata` 改为
  `sample_meta`。
- `sample_col` 和 `group_col` 保持不变。
- Roxygen 帮助文档移除中文段落，保留英文参数、返回值和用法说明；函数体内已有的
  中文注释保持不变。

## 函数体修正

- 修正 `pairwise_cluster()` 返回距离矩阵属性时的变量名。
- 修正 `write_xlsx_with_comment()` 已存在 worksheet 报错信息中的变量名。
- 修正 `strna_rank_roi()` 计算 ROI 高度边界时的变量名。

# mengr 0.0.2

## 函数体与行为修改

- `format_stat_label()`：增加 P 值范围、`digits` 和 `scientific` 的输入检查。
- `add_strip()`：条带背景颜色改为常量映射，不再添加
  `scale_fill_identity()`，避免覆盖原图已有的 fill scale；同时增加参数检查。
- `strna_rank_roi()`：修正二维 ROI 网格到 `roi_id` 的索引顺序；边界细胞按闭区间
  纳入；修正每个细胞可能覆盖的滑动窗口数量，并补充输入与空结果检查。
- `strna_roi_plot()`：修正 `palette = NULL` 时访问调色板名称的问题，以及非反转
  y 轴时比例尺的垂直位置；补充输入检查。
- `strna_overview_plot()`：补充输入、空数据和调色板检查。
- `scrna_reduction_plot()`：将错误的 `ggplot2::unit()` 改为 `grid::unit()`，并补充
  Seurat、降维结果、抽样比例和绘图参数检查。
- `scrna_seurat_subsample()`：补充输入与抽样检查，新增 `verbose` 控制消息输出。
- `cellchat_run()`：Seurat v5 layer 操作改用实际导出这些函数的
  `SeuratObject::Layers()` 和 `SeuratObject::JoinLayers()`。
- `palc()`：把新增的 32 组连续渐变锚点整合进内部 palette 列表，按需生成颜色；
  移除脚本加载时的 `library(grDevices)` 和 32 个顶层生成器函数。
- `extract_hmdb_xrefs()`：将 `progresults` 参数改为 `progress`，并修正不存在的
  `txtProgresultsBar()` / `setTxtProgresultsBar()` 调用。
- `plot_compos_multiple()`：移除 taxonomy rank 列表末尾的缺失元素，并先捕获
  `...` 再安全转发给 `plot_compos()`。

## API 与命名修改

- 所有公开和内部函数名统一为小写 snake_case；原有大写缩写函数名不再导出。
- 主要改名包括 `mengr_config()`、`calcu_pca()`、`plot_pca()`、`calcu_ncm()`、
  `plot_ncm()`、`plot_dbrda()`、`plot_pls()`、`plot_opls()`、`calcu_men()`、
  `calcu_dbe()`、`extract_hmdb_xrefs()`、`parse_mchromatograms()`、
  `mbt_ekegg()`、`load_kegg_info()`、`profile_kegg_trans()`、`tidy_lefse()`、
  `tidy_cazyme_profile()`、`plot_go_bar()` 和 `plot_go_circular_bar()`。
- 向量转换函数统一为 `transform_log2()`、`transform_log10()` 和
  `transform_clr()`。
- data.frame、matrix、vector、list 和通用对象的局部变量分别采用
  `*_df`、`*_mat`、`*_vec`、`*_list` 和 `*_obj` 风格；保留既有公开返回组件名和
  plot attributes，避免仅因内部变量整理造成额外 API 破坏。

## 文档与包结构

- 版本升级到 0.0.2。
- README 改为个人使用手册，记录本地环境、常用入口、安装更新方式和长期未使用后的
  查找顺序。
- 49 个 R 脚本统一文件头、按时间排列的修改记录和
  `#### function_name ####` 函数章节标题。
- 逐函数补写参数与真实返回结构，并重新生成 Rd 和 NAMESPACE。
- 补齐 `data.table`、`ggrastr`、`DESeq2`、`edgeR`、`SeuratObject` 和
  `SummarizedExperiment` 等实际使用的建议依赖；`rlang` 改列为 Imports。
