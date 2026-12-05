# v11 POSTN/ASPN 排除后 28-gene 敏感性分析

- 日期：2026-11-27
- 分析性质：marker-exclusion sensitivity analysis，不替换冻结的主分析
- 队列：GSE14905、GSE41664、GSE6710、GSE154200
- 患者：182 个完整配对
- 样本：364 个完整配对样本
- 脚本：`scripts/postn_aspn_28gene_score_sensitivity.R`
- 状态：分析完成；未修改主稿、投稿包或 `sources/raw/`

## 1. 审计问题

外部意见指出，30-gene signature 中两个下调基因 `POSTN`、`ASPN` 与成纤维细胞/ECM 相关，可能受 ambient RNA 或细胞混合影响。本分析直接检验一个可证伪问题：

> 排除 POSTN/ASPN 后，28-gene score 是否改变四个 bulk 队列中的病变判别和患者内方向？

这是一项基因排除敏感性分析，不是完整的 ambient-RNA 去污染分析。

## 2. 方法

### 2.1 28-gene score

30-gene signature 含 15 个上调、15 个下调基因。排除 `POSTN` 和 `ASPN` 后为：

- 上调：15 个
- 下调：13 个
- 总计：28 个

评分保持原规则：

```text
score = mean(z_up) - mean(z_down)
```

即每个方向内部等权，不把 15 个上调基因与 13 个下调基因的数目差异直接带入总分。

### 2.2 各队列标准化

- GSE14905、GSE41664：使用 GSE13355 冻结的基因均值和 SD；
- GSE6710、GSE154200：队列内逐基因 z-score；
- GSE154200：先对完整原始 count matrix 做 edgeR TMM normalization 和 log-CPM（`prior.count=2`），再取 176 个 D2 样本；
- GSE14905：仅保留同时具有 lesion 和 non-lesion 的 28 对；
- 所有队列：同一患者的两个样本作为不可拆分单位。

30-gene 重算的 AUC 与冻结主结果一致：

| 队列 | 30-gene AUC | 冻结值 |
|---|---:|---:|
| GSE14905 | 1.000000 | 1.000000 |
| GSE41664 | 0.997864 | 0.997864 |
| GSE6710 | 1.000000 | 1.000000 |
| GSE154200 | 0.990702 | 0.990702 |

该一致性支持本次评分实现和队列整理没有引入新的流程偏差。

### 2.3 统计比较

- AUC：30-gene 与 28-gene score 的点估计；
- 样本级 Spearman：同一队列内两个 score 的样本排序一致性；
- 患者级 Spearman：两个 score 的 lesional-minus-nonlesional Δ 一致性；
- 方向一致：患者 Δ30 与 Δ28 是否同号；
- ΔAUC = AUC28 - AUC30；
- ΔAUC 的 95% 区间：按患者成对重采样 2,000 次；同一患者的 lesional 与 non-lesional 样本始终一起进入 bootstrap；
- 同时报告每个 score 的 paired Wilcoxon 结果。

## 3. 结果

### 3.1 基因覆盖

| 队列 | 30-gene 实际使用 | 28-gene 实际使用 | POSTN | ASPN |
|---|---:|---:|---|---|
| GSE14905 | 30 | 28 | 存在 | 存在 |
| GSE41664 | 30 | 28 | 存在 | 存在 |
| GSE6710 | 26 | 24 | 存在 | 存在 |
| GSE154200 | 30 | 28 | 存在 | 存在 |

GSE6710 的 30-gene 主分析原本只覆盖 26 个基因；排除 POSTN/ASPN 后实际使用 24 个。该队列样本仅 13 对，且 AUC=1，不能承担高精度稳定性证明。

### 3.2 30-gene 与 28-gene 的判别一致性

| 队列 | 对数 | AUC30 | AUC28 | ΔAUC (95% patient bootstrap) | 样本 Spearman | 患者 Δ Spearman | 方向一致 |
|---|---:|---:|---:|---:|---:|---:|---:|
| GSE14905 | 28 | 1.000000 | 1.000000 | 0.000000 (0.000000, 0.000000) | 0.994805 | 0.990695 | 28/28 |
| GSE41664 | 53 | 0.997864 | 0.997864 | 0.000000 (0.000000, 0.000000) | 0.997592 | 0.995646 | 53/53 |
| GSE6710 | 13 | 1.000000 | 1.000000 | 0.000000 (0.000000, 0.000000) | 0.991111 | 0.928571 | 13/13 |
| GSE154200 | 88 | 0.990702 | 0.991736 | +0.001033 (-0.000387, 0.002973) | 0.994548 | 0.986105 | 88/88 |

合计：

- **182/182 个患者的 Δscore 方向一致**；
- 所有患者均为 lesional score 高于 non-lesional score；
- 三个队列的 AUC 在排除两个基因后完全不变；
- GSE154200 仅增加 0.001033，95% 患者级 bootstrap 区间跨 0；
- 最大的 ΔAUC 比项目此前用于增量判断的 0.03 小约 29 倍；0.03 仅作量级参照，不是本敏感性分析另行预设的阈值。

### 3.3 患者内效应

| 队列 | Δ30 中位数 | Δ28 中位数 | 阳性方向 | Wilcoxon P（30/28） |
|---|---:|---:|---:|---:|
| GSE14905 | 4.6470 | 4.6813 | 28/28 | 7.45×10^-09 / 7.45×10^-09 |
| GSE41664 | 4.0218 | 4.0603 | 53/53 | 2.46×10^-10 / 2.46×10^-10 |
| GSE6710 | 2.4738 | 2.3532 | 13/13 | 2.44×10^-04 / 2.44×10^-04 |
| GSE154200 | 2.8174 | 2.8610 | 88/88 | 3.80×10^-16 / 3.80×10^-16 |

排除 POSTN/ASPN 没有改变任一队列的配对检验结论。

## 4. 解释

1. **POSTN/ASPN 不是 bulk 方向或 AUC 的驱动基因。** 若二者通过污染或细胞混合主导 30-gene score，排除后应出现明显 AUC 下降、患者方向翻转或 Δscore 明显解耦；这些现象均未出现。
2. **结论对这两个 marker 的排除稳健。** 样本级和患者级排序均高度一致，182/182 对患者保持同向。
3. **该结果支持优先补充敏感性分析，而不是立即做全流程去污染。** 对“POSTN/ASPN 是否驱动结果”这一问题，28-gene 分析比泛化的去污染流程更直接、成本更低、解释更清楚。
4. **不能据此声称不存在 ambient RNA。** 本次没有直接估计污染率，也没有校正全部基因；只能排除“这两个基因足以改变当前 bulk 结论”的强解释。

## 5. 是否值得运行 DecontX/SoupX

### 当前判断

**不值得把 DecontX/SoupX 作为本轮回应 POSTN/ASPN 问题的必做项。**

理由：

- 直接排除 POSTN/ASPN 后，四队列 AUC 几乎不变，患者方向 182/182 不变；
- GSE228421 的 marker audit 显示 POSTN/ASPN 在 `KC_proliferating` 中的检出率和均值远低于 Fibroblast；
- DecontX/SoupX 会改变整个表达矩阵，通常需要重做 QC、聚类、注释、状态内 DE 和最终 score，不能作为只针对两个基因的小修；
- 当前本地 GSE228421 输入是 filtered feature-barcode matrix，没有 empty-droplet/raw-droplet 矩阵。传统 SoupX 流程需要可辩护的 ambient/soup profile；当前文件不足以直接完成标准假设下的 SoupX 分析。

### 何时应升级运行

满足任一条件时，应把 DecontX/SoupX 升级为正式敏感性分析：

1. 编辑或审稿人明确要求提供全转录组 ambient-RNA 校正结果，而不接受 marker-exclusion sensitivity；
2. 排除 POSTN/ASPN 后出现 AUC 明显下降、方向翻转或患者 Δ 解耦；
3. 发现其他细胞类型 marker 在 KC_proliferating 中系统性升高；
4. 单细胞注释本身受到质疑，或更换聚类/注释方法后 POSTN/ASPN 在 KC 中明显升高；
5. 需要在论文中报告可量化的污染比例，而不是只回答“这两个基因是否驱动 bulk score”。

### 若升级，最低可接受流程

- 优先运行 DecontX（可用于 filtered matrix）；
- 保存每个样本的污染估计和细胞级校正矩阵；
- 在不改变预设细胞标签的前提下重算 30/28-gene score，并同时报告“标签保持”和“重聚类/重注释”两种敏感性；
- 若使用 SoupX，先补齐 raw/empty-droplet 数据或建立并验证 soup profile；
- 比较校正前后 AUC、182 对患者方向、Δscore Spearman 和 clustering/annotation 稳定性；
- 不以“校正后主结论仍显著”作为唯一成功标准，必须同时报告任何标签漂移或无法评价的队列。

## 6. 建议如何写入稿件

暂不直接修改当前 v11 主稿。建议下一版增加：

- **Methods**：一句话说明 POSTN/ASPN 为成纤维细胞/ECM 相关下调基因，作为预设 marker-exclusion sensitivity 被排除；清楚写明评分仍为方向内等权。
- **Results**：报告 182 对患者方向 182/182 一致；三个队列 AUC 不变，GSE154200 的 ΔAUC 为 +0.001033（95% patient bootstrap CI -0.000387 至 0.002973）。
- **Supplementary Table**：给出四队列的 AUC、Spearman、方向一致数和 bootstrap 区间。
- **Limitations**：保留“未进行专门 ambient-RNA 去污染”，并说明 28-gene marker-exclusion analysis 未提示 POSTN/ASPN 驱动当前 bulk 对比；不得写成“已排除 ambient RNA”。

中文建议措辞：

> 由于 POSTN 和 ASPN 与成纤维细胞/ECM 程序相关，我们进行了预设的 marker-exclusion 敏感性分析。排除这两个基因后，28-gene score 在 182/182 个患者中保持与 30-gene score 相同的病变方向；三个队列的 AUC 不变，GSE154200 的 AUC 仅由 0.9907 变为 0.9917（ΔAUC=0.0010，95% patient bootstrap CI -0.0004 至 0.0030）。因此，这两个基因不驱动当前 bulk 对比。该分析不替代专门的 ambient-RNA 去污染，也不能证明污染不存在。

## 7. 复现文件

- 脚本：`scripts/postn_aspn_28gene_score_sensitivity.R`
- 汇总：`data/integrated_validation/postn_aspn_28gene_sensitivity_2026-11-27/cohort_30_vs_28_summary.csv`
- 基因覆盖：`data/integrated_validation/postn_aspn_28gene_sensitivity_2026-11-27/gene_coverage_30_vs_28.csv`
- 患者 Δ：`data/integrated_validation/postn_aspn_28gene_sensitivity_2026-11-27/patient_deltas_30_vs_28.csv`
- 完整配对样本评分：`data/integrated_validation/postn_aspn_28gene_sensitivity_2026-11-27/paired_sample_scores_30_vs_28.csv`
- 全部 D2 样本评分：`data/integrated_validation/postn_aspn_28gene_sensitivity_2026-11-27/all_sample_scores_30_vs_28.csv`
- 28-gene 列表：`KC_program_28gene_up.csv`、`KC_program_28gene_down.csv`
- 环境：`sessionInfo_28gene.txt`
- Manifest：`Manifest_28GeneSensitivity.csv`

## 8. 结论边界

- 结论仅适用于当前四个 bulk 队列和当前评分规则；
- AUC=1 的 GSE14905、GSE6710 不能提供区分度上升空间，不能解释为临床诊断准确率；
- GSE6710 仅 13 对且只覆盖 24/28 个排除后基因；
- 不证明 30-gene panel 独特、疾病特异、跨平台稳定或具有临床效用；
- 不证明 GSE228421 单细胞对象没有 ambient RNA；
- 不改变主分析中“supported 仅见 GSE14905 和 GSE41664”的既有结论。
