# Integrated KC 患者级效应量审计

- 日期：2026-11-19
- 状态：`STEP2_EFFECT_AUDIT_COMPLETED_FOR_AUTHOR_REVIEW`
- 分析脚本：`analysis/52_integrated_kc_patient_effect_audit.R`
- 输出目录：`data/integrated_validation/step2_effect_audit_2026-11-19/`
- 适用基线：Integrated KC v4 冻结的配对评分结果
- 本轮范围：患者级主终点重算；不重新选基因、不改评分方向、不修改 v4 稿件或上传包

## 1. 结论

患者内 `lesional minus nonlesional` score 差值在四个队列中均稳定为正。共 182 个完整患者对、364 个样本，182/182 对方向一致。四个队列的中位配对差值、Hodges-Lehmann 位移及其 bootstrap 95% CI 均完全位于零以上。

该结果支持：

> The locked program score provides a reproducible patient-level contrast between lesional and nonlesional skin across the evaluated cohorts.

该结果不支持：

- 将 score 写成独特的最优基因集；
- 将 score 写成临床诊断试验；
- 将 score 写成 PASI 单调替代指标；
- 将 score 写成已完成 spot-level 空间验证；
- 将配对组织差异解释为细胞内在的因果程序。

## 2. 输入与统计单位

| 队列 | 角色 | 评分口径 | 分析对数 |
|---|---|---|---:|
| GSE14905 | 锁定后留出 | GSE13355 冻结参数 | 28 |
| GSE41664 | 外部复现 | GSE13355 冻结参数 | 53 |
| GSE6710 | 外部复现 | 队列内基因 z-score | 13 |
| GSE154200 | 独立 RNA-seq 外部复现 | 队列内基因 z-score | 88 |
| 合计 | 方向汇总 | 不合并连续绝对分数 | 182 |

统计单位为患者。每个队列分别进行 10,000 次非参数 percentile bootstrap，重采样单位为患者。固定种子按队列分别设置，四种统计量使用独立偏移种子。

连续配对差值没有跨队列合并，因为冻结参数评分和队列内标准化评分不在同一绝对尺度上。182/182 只作为方向一致性汇总，不作为共同效应量的合并结果。

## 3. 主结果

| 队列 | 方向一致 | 中位配对差 (95% bootstrap CI) | Hodges-Lehmann 位移 (95% bootstrap CI) | rank-biserial | Cohen's dz | Wilcoxon P |
|---|---:|---|---|---:|---:|---:|
| GSE14905 | 28/28 | 4.647 (3.898-5.193) | 4.414 (3.815-5.036) | 1.000 | 2.820 | 4.003e-6 |
| GSE41664 | 53/53 | 4.024 (3.583-4.247) | 3.946 (3.659-4.228) | 1.000 | 3.422 | 2.456e-10 |
| GSE6710 | 13/13 | 2.464 (2.160-2.796) | 2.476 (2.215-2.764) | 1.000 | 5.051 | 1.662e-3 |
| GSE154200 | 88/88 | 2.817 (2.643-3.075) | 2.772 (2.544-2.951) | 1.000 | 2.971 | 3.797e-16 |

所有 rank-biserial bootstrap 区间均为 `1.000-1.000`。这是 182/182 完全同方向导致的退化区间，表示当前样本中的方向一致性，不应解释为对更大人群的零不确定性。

## 4. 一致性核验

1. GSE14905、GSE41664、GSE6710 和 GSE154200 的中位数分别为 `4.647004`、`4.023788`、`2.464348`、`2.817406`，与此前冻结的队列摘要一致。
2. GSE41664、GSE6710 和 GSE154200 的 Cohen's dz 分别为 `3.421647`、`5.050850`、`2.971177`，与旧脚本逐项一致。
3. 统一患者表共 182 行，`patient_id` 唯一；阳性 182、阴性 0、零 0。
4. 脚本只用已有冻结评分输出作为输入，没有重新访问留出集进行选基因或调参。
5. v4 正文、图表、Cover Letter、Upload_Package 和作者路由未修改。

## 5. 对文章的实质提升

### 已提升

- 主结果从“方向复现和 AUC”升级为“患者内配对效应量及不确定性”，统计对象更贴近文章任务。
- 审稿人无法再轻易把结果仅描述为符号一致性；四个队列的中心位移和 bootstrap 区间均支持方向复现。
- AUC 可以降为描述性指标，减少把组织对比误写成临床诊断准确率的风险。
- 主结果、摘要和边界段可以使用统一的数字与统计口径。

### 未提升

- 没有增加独立患者或新数据模态。
- 没有证明 30 个基因优于其他 KC、炎症、IFN-gamma 或增殖基线。
- 没有证明疾病特异性、临床诊断价值、PASI 替代价值或因果机制。
- 不能消除 GSE14905 与部分评分队列之间存在平台和标准化差异的限制。
- 不能消除单细胞发现集仅 3 名患者、空间 spot-level 共定位阴性和 permutation 不显著的限制。

## 6. 允许的主结果表述

> Across four paired cohorts, lesional scores exceeded nonlesional scores in all 182 patient pairs. Cohort-specific median within-patient differences ranged from 2.46 to 4.65 standardized score units, and bootstrap 95% confidence intervals excluded zero in every cohort. Because scoring scales differed across cohorts, absolute effects were not pooled.

## 7. 禁止的主结果表述

- `The score achieved diagnostic accuracy of 100%.`
- `All 182 patients were correctly diagnosed.`
- `The effect was identical across cohorts.`
- `The score is superior to existing KC signatures.`
- `The score is a validated PASI surrogate.`
- `The program is causally reversible.`

## 8. 输出文件

- `data/integrated_validation/step2_effect_audit_2026-11-19/patient_level_pairs.csv`
- `data/integrated_validation/step2_effect_audit_2026-11-19/cohort_effect_summary.csv`
- `data/integrated_validation/step2_effect_audit_2026-11-19/overall_direction_summary.csv`
- `data/integrated_validation/step2_effect_audit_2026-11-19/crosscheck_existing_effects.csv`
- `data/integrated_validation/step2_effect_audit_2026-11-19/input_hashes.csv`
- `data/integrated_validation/step2_effect_audit_2026-11-19/run_manifest.csv`
- `data/integrated_validation/step2_effect_audit_2026-11-19/session_info.txt`

## 9. 下一道审核闸门

作者确认本报告后，才将这些数字写入新版正文、主结果图和摘要。v4 继续作为历史包保留；不得直接把新数字拼入 v4 后覆盖原上传包。

