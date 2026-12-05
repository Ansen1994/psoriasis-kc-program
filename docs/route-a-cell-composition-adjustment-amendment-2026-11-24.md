# Route A 估计细胞组成校正敏感性分析 · 冻结规范

- 日期：2026-11-24
- 状态：`FROZEN_BEFORE_BULK_OUTCOME_VIEW`
- 分析脚本：`analysis/57_route_a_cell_composition_adjustment.R` 与 `analysis/58_route_a_composition_adjusted_benchmark.mjs`
- 结论边界：本分析只能称为 **estimated cell-composition-adjusted sensitivity analysis**，不得写成“校正了真实细胞组成”。

## 1. 研究问题

在估计皮肤组织细胞组成后，冻结的 30-gene KC-proliferating program 是否仍在 GO4（KC_pathway、Inflammatory、IFN_gamma、Proliferation）之外提供增量判别？

组成校正的增量必须定义为：

```text
Delta_AUC_adjusted =
AUC(GO4 + estimated composition + KC_program)
-
AUC(GO4 + estimated composition)
```

不得用 `AUC(GO4 + composition + program) - AUC(GO4)` 冒充校正后增量。

## 2. 队列与角色

主分析：

- GSE14905（28 对）
- GSE41664（53 对）
- GSE6710（13 对；如组成基线达到 AUC ceiling，按冻结规则判定）
- GSE154200（88 对）
- GSE121212（27 对；条件性外部留出）

预先指定的独立 bulk 敏感性分析：

- GSE201827（65 个基线 D2 患者对）

所有样本身份、终点和 score 均使用现有冻结文件。样本级 score 来源：

- A1 四个队列：`data/integrated_validation/increment_stage_2026-11-19/sample_level_scores.csv`
- GSE121212：`data/route_a_gse121212_external_2026-11-23/GSE121212_sample_scores.csv`
- GSE201827：`data/route_a_gse201827_external_2026-11-24/GSE201827_sample_scores.csv`

## 3. 单细胞参考与组成定义

参考：`data/derived/GSE228421_P1P3_final.rds`

- 仅使用 `major_final != "LowQuality_lowFeature_highMT"` 的 QC-passing 细胞。
- 参考仅 3 名供者、6 个样本；参考代表性有限，必须在结果中突出。
- 统计单位仍为 bulk 患者；细胞、spot 或 FOV 不作为独立患者。

预先指定两套组成面板：

### 3.1 主分析：严格 KC 状态面板（10 类）

由 `celltype_final` 固定映射：

| 组成类别 | 映射 |
|---|---|
| `KC_proliferating` | `KC_proliferating` |
| `Keratinocyte_other` | 其余所有 `KC_*` |
| `Fibroblast` | `Fibroblast` |
| `Endothelial` | `Endothelial` + `Lymphatic_endothelial` |
| `Pericyte_SMC` | `Pericyte_SMC` |
| `Myeloid` | `Myeloid` + `Myeloid_DC_mixed` |
| `DC` | `cDC` + `Langerhans` |
| `T_NK` | `T_NK` |
| `Melanocyte` | `Melanocyte` |
| `Sweat_gland` | `Sweat_gland` |

### 3.2 支持性分析：宽泛皮肤区室面板（9 类）

所有 KC 状态合并为 `Keratinocyte_all`，其余类别同主分析。该分析用于区分“KC 状态比例”与“更广泛皮肤区室组成”。

### 3.3 参考下采样

- 每个 `composition class × reference sample` 最多随机抽取 300 个细胞；不足 300 全保留。
- 随机种子：`20261124`。
- MuSiC 与 NNLS 使用完全相同的参考细胞子集。

## 4. Bulk 表达预处理

### 微阵列

- GSE14905、GSE41664：GPL570；GSE6710：GPL96；GSE201827：GPL570。
- 探针到基因：对每个基因，在所选样本中有限值覆盖率 ≥95% 的探针中选平均表达最高者；若无合格探针，则在可用探针中按同规则回退。
- series matrix 最大值 >50 视为线性强度，否则视为 log2 并转换 `2^x`。
- MuSiC 直接使用线性 bulk 表达；NNLS 先对 bulk 做 quantile normalization，再按列归一化为相对丰度。

### RNA-seq

- GSE154200、GSE121212：按 gene symbol 合并重复行（原始 count 求和），移除全零基因。
- 使用 edgeR TMM 归一化后的线性 CPM（`log = FALSE`）。
- MuSiC 使用线性 CPM；NNLS 再做 quantile normalization 并按列归一化。

每个队列必须至少有 8,000 个参考-bulk 共同基因；否则该队列标记 `not_evaluable_gene_overlap`，不降低门槛。

## 5. 去卷积方法

### MuSiC 1.0.0（主方法）

- 调用包内 `music_prop`。
- `clusters = composition_class`
- `samples = reference_sample`
- `normalize = TRUE`
- `iter.max = 1000`
- `nu = 1e-4`
- `eps = 0.01`
- `centered = FALSE`
- 估计值为 `Est.prop.weighted`。

环境说明：系统 `MuSiC` 包 namespace 因 TOAST 要求 `rlang >= 1.1.7` 而无法常规加载。冻结方案为使用 `lazyLoad()` 从已安装 `MuSiC 1.0.0` 的 lazy-load 数据库直接载入其函数对象，并显式加载其运行依赖；不替换为其他方法，不修改 MuSiC 函数。结果必须记录该执行方式。

### NNLS（一致性方法）

- 使用同一参考细胞子集和同一共同基因。
- 参考：每个组成类别的 pseudobulk 表达谱，按基因归一化。
- Bulk：quantile normalization + 相对丰度。
- 使用 `nnls::nnls` 做非负最小二乘，再归一化估计权重。

## 6. 组成协变量编码

为避免“比例总和为 1”造成的结构性共线，使用 additive log-ratio（ALR）：

```text
ALR_i = log((p_i + 1e-4) / (p_Fibroblast + 1e-4))
```

- 参考类别预先固定为 `Fibroblast`。
- 严格面板产生 9 个 ALR 协变量；宽泛面板产生 8 个。
- 不根据结局删除、合并或替换类别。

## 7. 模型与验证

模型均沿用 A1 冻结架构：

- 终点：lesional=1 vs patient-matched nonlesional=0。
- 估计器：nonnegative ridge logistic regression。
- 惩罚：`lambda = 1.0`，intercept 不惩罚。
- 标准化：每折训练集内重新拟合均值和标准差。
- 验证：leave-one-patient-out；同一患者两个样本一起留出。

每个队列、每种组成方法、每套组成面板拟合：

1. `GO4`
2. `GO4 + KC_program`
3. `GO4 + estimated composition`
4. `GO4 + estimated composition + KC_program`

报告：

- 未校正增量 `AUC(GO4+program) - AUC(GO4)`；
- 组成本身增量 `AUC(GO4+composition) - AUC(GO4)`；
- 校正后增量 `AUC(GO4+composition+program) - AUC(GO4+composition)`。

## 8. 不确定性、判定与共线性

- 患者级 bootstrap：2,000 次；按患者整对重采样，使用固定 out-of-fold 预测。
- 95% percentile CI。
- `supported`：校正后 Delta AUC 的 95% CI 下限 ≥0.03。
- `not_supported`：95% CI 上限 <0.03。
- 其他：`uncertain`。
- `not_evaluable_auc_ceiling`：`GO4 + composition` 的点估计 AUC ≥0.999999。
- 固定随机种子：`2026112400 + cohort_index*100 + panel_index*20 + method_index*10`。
- 必须报告 bootstrap 有效重复数；不得因结果修改阈值、种子、λ、模型或面板。

共线性：

- 对完整标准化设计矩阵（不含 intercept）计算 pairwise Spearman/Pearson 相关、OLS VIF 和条件数。
- VIF >10 或条件数 >30 明确标记；不因 VIF 结果删除协变量。

## 9. 必须报告的结果

1. LS/NL 的估计组成变化（患者配对差、方向计数、描述性 P 值）。
2. 组成与 KC program score 的相关。
3. 校正前后患者配对方向。
4. 未校正、组成主效应、校正后 Delta AUC 及 95% CI 和状态。
5. MuSiC 与 NNLS 的样本级一致性及方向一致性。
6. VIF、条件数和收敛失败。
7. 每个队列的共同基因数、缺失/平台限制。
8. 结果是否保留 program 的独立增量。

## 10. 解释边界

- 校正后信号减弱：说明 score 部分反映估计组成变化；不能证明 score“只是组成”。
- 校正后信号保留：不能升级为诊断效用、临床价值或机制证据。
- MuSiC/NNLS 不一致：必须写 `method-dependent`。
- 组成与 lesion status 高度相关，存在 over-adjustment 风险。
- 参考仅 3 名供者且来自单一数据集，不能外推为真实人群组成。
- 本分析不增加新的独立患者来源，不能替代真正独立的外部证据。

## 11. 输入哈希与版本

| 输入 | SHA256 |
|---|---|
| `data/derived/GSE228421_P1P3_final.rds` | `590179926D3CB52EE859AAECB770671B465B0FA2BAD4625D337E314E8803DD10` |
| `data/integrated_validation/increment_stage_2026-11-19/sample_level_scores.csv` | `47F6DA0345BB9972BE70E579643F1B1EDD1E23E5A40ADA578C8FE821D18AF5C7` |
| `data/signature/KC_proliferating_signature.csv` | `EB4AF778144E53F510A5474C2FF59C104BCD739A38B0A601F3377248B76CFFF2` |
| `data/route_a_gse121212_external_2026-11-23/GSE121212_sample_scores.csv` | `1C19D67246343302764AD49E60FAFBFCA9DDD6A6377135E36DCD4A053752A345` |
| `data/route_a_gse201827_external_2026-11-24/GSE201827_sample_scores.csv` | `EA57BEAC1A6589E13D472319566BA4FF830E5F43B5232EE3A2A3A635ABCE4F62` |
| `sources/raw/GSE14905/GSE14905_series_matrix.txt.gz` | `72A61FB743B5BB5CEBD7951DAC379A50BAD0AA9E4D9C0544AEA4A72B7547DCB5` |
| `sources/raw/GSE41664/GSE41664_series_matrix.txt.gz` | `7D018599BE5EEE4145BDB278134893E9C28B8CE706BD78ACDD39C81F74ED7201` |
| `sources/raw/GSE6710/GSE6710_series_matrix.txt.gz` | `63BB236A3BFF35DEDE8B9DF5DBACE9EEB5A83119A04B6A4AE295C25EA616AC79` |
| `sources/raw/GSE154200/GSE154200_countMat.txt.gz` | `265F511F19DF250757DE1F54AF4830A0498C7954311C55B043A474A0793DF0CE` |
| `sources/raw/GSE121212/GSE121212_readcount.txt.gz` | `BDCFD8FB24858B4D11A5BED16F8383BA5B9D1203F6855104FC38CE4F1A3E6CA6` |
| `sources/raw/GSE201827/GSE201827_series_matrix.txt.gz` | `A724C3BBD2655E01E36D1F18B0F8DD17370EC4BE044D09E5CB117BD65133A971` |
| `sources/raw/GPL570/GPL570.annot.gz` | `D7CD44352127B1E34F3A720EBEA86093EF255A38F1612A85A2962B71BDE8F394` |
| `sources/raw/GPL96/GPL96_full.txt` | `34E01F9A175DC3927F8BD0F8301B164DCB6540BA26FFA360540AE597A360752C` |

软件版本：R 4.4.2；MuSiC 1.0.0；TOAST 1.20.0；SingleCellExperiment 1.28.1；nnls 1.6；limma 3.62.2；edgeR 4.4.2；MCMCpack 1.7-1；data.table 1.16.4。

## 12. 冻结后变更规则

在此文件生成后，不得根据 bulk 组成或结局更换：

- 细胞类别映射；
- 参考下采样规则；
- 去卷积方法或参数；
- ALR 参考类别；
- 队列、模型、λ、bootstrap、阈值或 seed。

任何偏离必须另建 amendment，并明确是否在看到相应结局后作出。
