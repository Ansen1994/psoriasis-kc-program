# Prior-formatting v12 四张主图可读性修订

- 日期：2026-11-27
- 范围：Fig 2C、Fig 3E、Fig 4D、Fig 6B
- 原则：只改可视化，不改统计结果、样本量、终点或结论
- 原始图已保留：artifacts/submission/prior-formatting-v12_2026-11-27/QA/pre_figure_refinement_snapshot

## 修改内容

### Fig 2C

- 浅粉高亮基因标签改为黑色斜体，并增加白色背景描边。
- 增加标签与点之间的引导线，降低与散点的重叠。
- 中间一行调整为 Fig 2C 略宽，缓解双火山图拥挤。

### Fig 3E

- 热图总高度增加，30 个基因行获得更多垂直空间。
- 基因名统一为斜体并增大字号。
- 去除热图区面板网格，增加离散行间距。

### Fig 4D

- 根据组织 spot 坐标自动裁切 capture area，组织主体显著放大。
- 保留 H&E 背景和 spot 叠加，但不再显示大面积无效空白。
- score 色带改为深蓝–白–深红，增强与 H&E 背景的区分度。

### Fig 6B

- 将四个单点分面合并为一个紧凑森林图。
- 四行分别展示 median difference、95% patient bootstrap interval 和精确数值。
- 明确保留“native cohort score scales are not pooled”的边界。

## 输出

- 修订源图脚本：
  - analysis/63_refine_figure2_marker_labels.R
  - analysis/64_refine_figure3_heatmap.R
  - analysis/65_refine_figure4_spatial_maps.R
  - analysis/66_refine_figure6_forest.R
- 修订 PDF/PNG：artifacts/figures/v12r1
- 替换后的投稿 TIFF：artifacts/submission/prior-formatting-v12_2026-11-27/Figures/Fig2.tif、Fig3.tif、Fig4.tif、Fig6.tif
- 图文审阅版已按新 TIFF 重建。

## 统计边界

- 未重新拟合任何模型。
- 未修改 182 对患者、364 个样本、AUC、效应量、置信区间或 P 值。
- Fig 6B 的单一坐标轴只用于排版；各队列仍保留自己的 native scale，未做跨队列 pooling。
