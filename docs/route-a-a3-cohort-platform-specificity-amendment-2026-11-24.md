# Route A A3：队列、平台与疾病情境稳健性审计冻结案

- 日期：2026-11-24
- 版本：`v1.0.0`
- 状态：`FROZEN_BEFORE_A3_OUTCOME_CALCULATION`
- 上游协议：`docs/route-a-protocol-v1-2026-11-23.md`
- 上游 A1：`data/a1_task_by_cohort_benchmark_2026-11-23/`
- 上游外部队列：GSE121212 与 GSE201827
- 本文件用途：冻结第 2 项“留一队列/平台稳健性与疾病特异性审计”的分析和解释边界

## 1. 目的和核心问题

本审计回答四项问题：

1. 当前 30-gene KC-proliferating program 相对 GO4 的增量支持状态，是否由单一队列或单一平台驱动？
2. 在不同平台分组中，点估计方向与支持状态是否一致；是否只能保留“方向可重复”，而不能保留“效应量可重复”？
3. 移除某一队列后，其余队列的状态分布和当前 program 的支持描述是否发生实质变化？
4. 在同一 GSE121212 数据集中，AD lesional vs nonlesional 是否呈现与银屑病不同的疾病情境模式；该结果能否评价，边界是什么？

## 2. 数据角色

| 数据集 | 平台 | 本审计角色 |
|---|---|---|
| GSE14905 | GPL570 | A1 开发/边界发现；非独立确认 |
| GSE41664 | GPL570 | A1 开发/边界发现；其中 IMscore/Ferroptosis8 另有子系列来源重叠 |
| GSE6710 | GPL96 | A1 开发；GO4 基线达到 AUC ceiling，不能当阴性 |
| GSE154200 | RNA-seq | A1 开发；非独立确认 |
| GSE121212 PSO | RNA-seq | 条件性外部留出；非 literature-unseen |
| GSE201827 | GPL570 | 独立患者来源的 bulk E1；与 A1 同证据类别 |
| GSE121212 AD | RNA-seq | **同一数据集内的疾病情境审计**；不是新的独立患者来源 |

- 所有分析单位均为患者；配对样本必须同时保留或同时排除。
- 不把样本、细胞或 spot 计为独立患者。
- 不把 AD、银屑病和健康对照合并为一个“泛皮肤病”分类器。

## 3. 冻结的分析规则

### 3.1 当前 program 与基线

- 当前 program：`data/signature/KC_proliferating_signature.csv` 的 30 个基因、方向和等权权重。
- 基线：GO4 = `KC_pathway` + `Inflammatory` + `IFN_gamma` + `Proliferation`。
- 增量：`Delta AUC = AUC(program + GO4) - AUC(GO4)`。
- 模型：非负 ridge logistic，`lambda = 1.0`，leave-one-patient-out；同一患者的两个样本同时留出。
- 标准化：每折只用训练患者估计 mean/SD。
- 不重新选基因、不改权重、不改方向、不改 0.03 阈值。

### 3.2 留一队列审计

- 使用现有冻结的 patient-level out-of-fold predictions，不重新拟合、不重新 bootstrap。
- 每次移除一个完整队列，汇总剩余队列的患者级预测计算 AUC；同时保留每个队列单独的结果。
- 该汇总只用于描述“单队列影响力”，不是跨队列联合训练，也不是新的外部验证。
- 计算：
  - 全队列汇总的 program 增益描述；
  - 移除每一队列后的汇总 `Delta AUC`；
  - 每个 leave-one-out 版本的 supported / uncertain / not_supported / not_evaluable 计数；
  - 每个移除队列对汇总点估计和状态分布的绝对变化。
- 因为各队列预测尺度不同、且模型独立拟合，不将 pooled AUC 解释为跨平台可移植模型的表现；只作为对现有 frozen predictions 的描述性影响力审计。

### 3.3 平台敏感性

平台分组固定为：

- `GPL570`：GSE14905、GSE41664、GSE201827；
- `GPL96`：GSE6710；
- `RNA-seq`：GSE154200、GSE121212。

报告：

- 当前 program 的每个队列点估计、95% CI 和冻结状态；
- 每个平台内的状态计数和点估计范围；
- 是否存在支持仅来自 GPL570；
- 跨平台是否仅方向一致而效应量/支持状态不一致；
- GSE6710 的 ceiling 单独列出，绝不并入阴性；
- 不计算跨平台绝对分值的均值、合并 AUC 或统一 z-score。

### 3.4 单队列驱动检查

- 对 GSE14905、GSE41664、GSE154200、GSE121212、GSE201827 分别做 leave-one-cohort-out。
- 报告全部分析及移除后的当前 program 状态与汇总描述。
- 明确 GSE14905 和 GSE41664 是否承担主要支持；这不是用结果换队列。
- 不以“移除后仍 support”作为新增外部验证；它是影响力审计。

### 3.5 AD 疾病情境矩阵

#### 样本与配对

- 从 GSE121212 manifest 中仅提取 `disease = atopic_dermatitis`。
- 患者 ID 从 title 前缀解析：`AD_<id>_...`。
- 主分析纳入同时具有一个 `lesional` 和一个 `nonlesional` 样本的 AD 供者，共 27 对。
- 6 名 `chronic_lesion` 供者与 21 名 `lesional` 供者在主分析中合并为“皮肤病变 vs 非病变”；`chronic_lesion` 编码为 1。
- 预设敏感性分析：仅 `lesional`（21 对）。
- 不把只有 nonlesional 的 AD_032 纳入配对分析。
- 不把 healthy control 当作其他皮肤病对照。

#### 表达预处理

- 使用 GSE121212 `readcount.txt.gz`，只提取 AD 主分析 54 个样本列。
- 基因符号为空的行删除；重复符号按原始计数求和；保留至少一个纳入样本计数 > 0 的基因。
- 使用 R `edgeR` 的 TMM 和 `logCPM(prior.count=2)`；仅在这 54 个 AD 样本上估计归一化。
- 在 AD 队列内逐基因 z-score；不跨疾病或平台拼接绝对表达。
- 当前 program、GO4、基因覆盖和评分实现与 GSE121212 PSO 冻结实现一致。
- 覆盖不足 80%：`not_evaluable_coverage`。

#### 模型和判定

- AD 单独拟合：GO4 基线模型；GO4 + program 合并模型。
- leave-one-patient-out、非负 ridge logistic、`lambda = 1`，不共享 PSO 模型参数。
- 2,000 次患者级 bootstrap；固定种子：AD 主分析 `2026112441`，AD 急性皮损敏感性分析 `2026112442`。
- 状态：
  - `supported`：Delta AUC 95% CI 下限 >= 0.03；
  - `not_supported`：95% CI 上限 < 0.03；
  - `uncertain`：其余；
  - `not_evaluable_auc_ceiling`：GO4 基线 AUC >= 0.999999；
  - `not_evaluable_coverage`：覆盖 < 80%。
- AD 结果只能称“疾病情境特异性审计”，不能称独立队列确认、诊断准确性或临床效用。

## 4. 预设输出

输出目录：

`data/route_a_a3_cohort_platform_specificity_2026-11-24/`

至少生成：

- `A3_program_cohort_metrics.csv`
- `A3_leave_one_cohort_out.csv`
- `A3_platform_summary.csv`
- `A3_single_cohort_influence.csv`
- `A3_AD_pairing_and_coverage.csv`
- `A3_AD_disease_context_metrics.csv`
- `A3_AD_patient_predictions_long.csv`
- `A3_run_summary.json`
- `A3_input_manifest.csv`

图输出目录：

`artifacts/validation/route_a_a3_cohort_platform_specificity_2026-11-24/`

至少生成：

- `Figure_A3_cohort_platform_specificity.png`
- `Figure_A3_cohort_platform_specificity.pdf`
- 图源数据 CSV

## 5. 判定与解释边界

### 可以支持

- 结果是否集中在单一队列或单一平台；
- 跨平台方向与效应量的差异；
- 留一队列后的描述性影响；
- AD 疾病情境是否可评价，以及其与 PSO 的模式差异/相似；
- 文章定位为 task-boundary / reproducibility benchmark。

### 不得支持

- 诊断准确性、临床效用或决策价值；
- 独特、最优或已验证 biomarker；
- 跨平台稳定复现的效应量；
- AD 结果作为独立患者来源或新队列确认；
- 细胞组成独立、因果机制或治疗可逆；
- 因结果不理想而改阈值、换队列、删比较器或改终点。

## 6. 止损规则

- 若 AD 配对或覆盖 gate 不通过：AD 结果写 `not_evaluable`，不得临时换数据。
- 若基线 AUC ceiling：写 `not_evaluable_auc_ceiling`。
- 若留一队列后支持完全消失：只能写“支持依赖开发队列”，不能写“program 无效”。
- 若跨平台仅方向一致：保留方向描述，不升级为效应量稳健。
- 若所有支持仍来自 GPL570：文章保持平台/任务受限定位，不追求独特 signature。
- 任何实现偏离写入 `docs/route-a-a3-deviations.md`，并记录是否在看到结果前决定。

## 7. 本冻结案不构成投稿授权

本审计完成后，仍需作者单独决定是否修改稿件、是否补充独立证据、是否锁定目标期刊或创建投稿包。上传、付款和提交均需另行明确授权。
