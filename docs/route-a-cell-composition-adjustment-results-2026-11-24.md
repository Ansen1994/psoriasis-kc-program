# Route A 估计细胞组成校正敏感性分析 · 正式结果报告

- 日期：2026-11-24
- 状态：`COMPLETE_FOR_AUTHOR_REVIEW`
- 分析性质：estimated cell-composition-adjusted sensitivity analysis
- 冻结规范：`docs/route-a-cell-composition-adjustment-amendment-2026-11-24.md`
- 实现修正：`docs/route-a-cell-composition-adjustment-implementation-correction-2026-11-24.md`
- 结果目录：`data/route_a_composition_adjusted_benchmark_2026-11-24/`
- 结论边界：估计组成不是真实组成；本分析不增加新的独立患者来源，也不提供机制或临床效用证据。

## 1. 核心结论

30-gene KC-proliferating program 在估计细胞组成之外的增量 **不稳健保留，呈 method-dependent**。

24 个 cohort × method × panel 模型单元中：

| 冻结状态 | 数量 |
|---|---:|
| `supported` | 4/24 |
| `uncertain` | 17/24 |
| `not_supported` | 1/24 |
| `not_evaluable_auc_ceiling` | 2/24 |

4 个 `supported` 结果全部来自 NNLS，且仅见于 GSE14905 与 GSE41664。MuSiC 的所有可评估结果均为 `uncertain`。没有任何一个 cohort × panel 在 MuSiC 和 NNLS 下同时达到 `supported`。因此不能写成“校正组成后仍有稳健增量”，也不能写成“program 的增量被否定”。

## 2. 研究问题与冻结定义

研究问题是：在 GO4 基线（KC_pathway、Inflammatory、IFN_gamma、Proliferation）之外，30-gene KC-proliferating program 在加入估计细胞组成后是否仍提供增量判别。

冻结的校正后增量为：

```text
Delta_AUC_adjusted =
AUC(GO4 + estimated composition + KC_program)
-
AUC(GO4 + estimated composition)
```

终点为同一患者的 lesional=1 vs nonlesional=0。模型使用非负 ridge logistic、`lambda = 1`、leave-one-patient-out；同一患者的两个样本始终一起留出。置信区间来自 2,000 次患者级 bootstrap，使用固定 out-of-fold 预测，不重新拟合模型。

支持规则：

- `supported`：校正后 ΔAUC 的 95% CI 下限 ≥ 0.03；
- `not_supported`：95% CI 上限 < 0.03；
- 其他为 `uncertain`；
- `GO4 + composition` 的点估计 AUC ≥ 0.999999 时为 `not_evaluable_auc_ceiling`。

## 3. 队列与组成估计 QC

| 队列 | 平台 | 样本 | 患者对 | 共同基因 | 基因门槛 |
|---|---|---:|---:|---:|---|
| GSE14905 | GPL570 | 56 | 28 | 16,415 | 通过 |
| GSE41664 | GPL570 | 106 | 53 | 16,396 | 通过 |
| GSE6710 | GPL96 | 26 | 13 | 11,263 | 通过 |
| GSE154200 | RNA-seq | 176 | 88 | 16,404 | 通过 |
| GSE121212 | RNA-seq | 54 | 27 | 17,023 | 通过 |
| GSE201827 | GPL570 | 130 | 65 | 16,415 | 通过 |
| 合计 | — | 548 | 274 | — | — |

组成估计 QC：

- 24/24 个 cohort × method × panel 单元均无缺失值；
- 每个样本的 10 类或 9 类估计比例和均为 1；
- 参考细胞经冻结下采样后为 13,999 个；
- 参考仍只有 3 名供者、6 个样本，不能视为人群代表性参考；
- 统计单位始终是 bulk 患者，细胞或样本不作为独立患者。

## 4. 校正后增量结果

数值为 ΔAUC（95% patient-level bootstrap CI）。S = supported；U = uncertain；NS = not supported；C = AUC ceiling。

| 队列 | 面板 | 患者对 | MuSiC ΔAUC | 状态 | NNLS ΔAUC | 状态 |
|---|---|---:|---:|---|---:|---|
| GSE14905 | strict | 28 | 0.0217 (0–0.0561) | U | 0.1378 (0.0485–0.2500) | S |
| GSE14905 | broad | 28 | 0.0293 (0.0026–0.0753) | U | 0.1633 (0.0651–0.2730) | S |
| GSE41664 | strict | 53 | 0.0224 (0.0053–0.0449) | U | 0.1531 (0.0922–0.2154) | S |
| GSE41664 | broad | 53 | 0.0228 (0.0053–0.0438) | U | 0.1531 (0.0947–0.2133) | S |
| GSE6710 | strict | 13 | 0 (0–0) | C | 0.0178 (0–0.0592) | U |
| GSE6710 | broad | 13 | 0 (0–0) | C | 0.0059 (0–0.0296) | NS |
| GSE154200 | strict | 88 | 0.0204 (0.0079–0.0373) | U | 0.0203 (0.0088–0.0341) | U |
| GSE154200 | broad | 88 | 0.0200 (0.0072–0.0359) | U | 0.0190 (0.0074–0.0327) | U |
| GSE121212 | strict | 27 | 0.0123 (0–0.0343) | U | 0.0535 (0–0.1235) | U |
| GSE121212 | broad | 27 | 0.0165 (0.0014–0.0384) | U | 0.0535 (0–0.1207) | U |
| GSE201827 | strict | 65 | 0.0258 (−0.000006–0.0580) | U | 0.0346 (−0.0019–0.0798) | U |
| GSE201827 | broad | 65 | 0.0251 (0.0002–0.0556) | U | 0.0346 (−0.0014–0.0788) | U |

GSE6710 的 GO4 基线 AUC 已为 1.00，因此 MuSiC 组成模型的 ceiling 状态表示该队列不可用于评估校正后增量，不是“校正后程序失去作用”。该队列仅 13 对患者。

## 5. MuSiC 与 NNLS 的一致性

12 个 cohort × panel 比较中：

- 状态一致：6 个；
- `method-dependent`：6 个；
- 增量方向相同：11 个；
- 方向不一致：1 个，来自 GSE6710 strict，且 MuSiC 为不可评价 ceiling。

方法依赖主要来自 GSE14905、GSE41664 和 GSE6710。GSE14905/GSE41664 的 NNLS 点估计约为 0.14–0.16，而 MuSiC 约为 0.02；同一队列内出现数量级差异。由于方法使用同一参考细胞子集，这种差异不能简单归因于参考样本不同，提示组成估计方法和其模型假设对结果有实质影响。

估计组成本身的方法一致性也有限：

| 队列 | 类别数 | MuSiC vs NNLS Spearman ρ 中位数 | 最小 ρ |
|---|---:|---:|---:|
| GSE14905 | 10 | 0.536 | −0.115 |
| GSE41664 | 10 | 0.763 | 0.197 |
| GSE6710 | 10 | 0.520 | −0.253 |
| GSE154200 | 10 | 0.339 | −0.129 |
| GSE121212 | 10 | 0.208 | 0.176 |
| GSE201827 | 10 | 0.790 | 0.657 |

因此，NNLS 的 4 个支持结果不能被当作 MuSiC 结果的独立重复；两者应报告为方法学敏感性分析。

## 6. 患者配对预测方向

在 strict 面板中，lesional 预测值高于 nonlesional 的患者数：

- MuSiC：组成模型 267/274，完整模型 271/274；
- NNLS：组成模型 260/274，完整模型 269/274。

加入 program 后，配对方向计数略有改善，但这不能替代冻结的 ΔAUC 判定。方向计数只描述患者内排序，不能解释为诊断准确率、临床效用或模型确认。

## 7. 共线性与模型执行

| 项目 | 结果 |
|---|---:|
| 收敛失败 | 0 |
| bootstrap 有效重复 | 24/24 单元均为 2,000 |
| 至少一个 VIF >10 的模型 | 24/24 |
| 条件数 >30 的模型 | 16/24 |
| 出现 VIF = ∞ 的模型 | 10/24，全部为 NNLS |
| 最大条件数 | 440.42 |

所有模型均存在较强共线性；10 个 NNLS 面板出现精确共线。虽然总体 AUC 比较仍按冻结模型完成，但单个 ALR 系数不可解释，也不能从中推断某一细胞类型的独立效应。模型采用 ridge 正则化；不得把系数大小或符号作为生物学结论。

## 8. 组成变化与程序分数相关性

在 MuSiC strict 面板中，多个估计组成类别与 lesional status 及 program score 高度相关：

- `KC_proliferating`：6/6 队列的 LS−NL 中位差为正；5/6 队列为全部或近乎全部患者同方向；
- `Fibroblast`：6/6 队列的 LS−NL 中位差为负；
- `KC_proliferating` 与 program score 的 Spearman ρ 在 6 个队列中为 0.642–0.863；
- `Fibroblast` 与 program score 的 ρ 为 −0.356 至 −0.720（GSE6710 为 −0.720，GSE14905 为 −0.446）；
- `Myeloid` 与 program score 的 ρ 为 0.704–0.832。

这些结果说明组成与 program 共享大量信息。加入组成可能校正掉一部分 program 自身相关的组织状态差异，因此存在 over-adjustment；校正后信号减弱不能证明 program “只是组成”，校正后信号保留也不能证明独立机制。

## 9. 对当前文章定位的影响

### 可以写

- 进行了预先冻结的 estimated cell-composition-adjusted sensitivity analysis；
- program 的估计组成独立增量不稳健，且依赖去卷积方法；
- MuSiC 与 NNLS 仅部分一致；
- 当前结果支持把文章定位为 task-boundary / discriminative benchmark，而不是细胞组成独立的机制论文；
- 估计组成校正应作为限定性敏感性分析，而不是全文主结论。

### 不能写

- “校正了真实细胞组成”；
- “证明 program 独立于细胞组成”；
- “具有诊断或临床效用”；
- “机制得到验证”；
- “单细胞或空间数据提供了独立患者验证”；
- 把 NNLS 的 4 个支持单元写成跨方法稳健复现。

## 10. 解释与局限

1. 参考仅 3 名供者、6 个样本，来自单一数据集；估计组成不能外推为真实人群组成。
2. MuSiC 与 NNLS 对组成的估计并不高度一致，方法选择会改变校正后增量及状态。
3. 组成与 lesional status 高度相关，存在 over-adjustment。
4. 所有模型均有共线性；不能解释单个 ALR 系数。
5. GSE6710 基线模型已达到 AUC ceiling，不能提供有信息量的增量比较。
6. 274 名患者是统计单位；样本、细胞和 spot 不是独立患者。
7. 本分析没有增加新的独立患者队列或实验证据，不能替代真正的外部验证。
8. 6 个队列在此前分析中的角色不同；GSE14905、GSE41664、GSE6710、GSE154200 已用于基准开发，不能称为独立确认。

## 11. 最终判断

**当前 30-gene program 的估计细胞组成独立增量不能稳健保留。** 最准确的表述是：校正后增量较小、置信区间跨过有意义的 0.03 阈值，且 MuSiC 与 NNLS 在关键队列中产生方法依赖性结果。

下一步若继续当前文章，应锁定 task-boundary 故事并收紧“independent of composition”表述；若仍要主张独立机制、细胞级效应或临床价值，需要真正的外部患者来源或细胞级/空间级正交证据，不能仅通过增加更多去卷积方法解决。

## 12. 结果文件

- `data/route_a_composition_adjusted_benchmark_2026-11-24/route_a_composition_adjusted_metrics.csv`
- `data/route_a_composition_adjusted_benchmark_2026-11-24/route_a_composition_adjusted_patient_predictions.csv`
- `data/route_a_composition_adjusted_benchmark_2026-11-24/route_a_composition_method_comparison.csv`
- `data/route_a_composition_adjusted_benchmark_2026-11-24/route_a_composition_direction_concordance.csv`
- `data/route_a_composition_adjusted_benchmark_2026-11-24/route_a_collinearity_summary.csv`
- `data/route_a_composition_adjusted_benchmark_2026-11-24/route_a_composition_adjusted_run_summary.json`

结果图：

![Route A estimated cell-composition-adjusted sensitivity analysis](../../artifacts/validation/route_a_composition_adjustment_2026-11-24/Figure_RouteA_composition_adjustment.png)

PDF：[Figure_RouteA_composition_adjustment.pdf](../../artifacts/validation/route_a_composition_adjustment_2026-11-24/Figure_RouteA_composition_adjustment.pdf)