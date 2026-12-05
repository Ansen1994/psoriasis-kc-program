# Route A 估计细胞组成校正分析 · 实现修正说明

- 日期：2026-11-24
- 状态：`EXECUTION_CORRECTION_COMPLETE`
- 适用范围：`docs/route-a-cell-composition-adjustment-amendment-2026-11-24.md` 冻结的 estimated cell-composition-adjusted sensitivity analysis
- 结论边界：本说明只记录实现层修正，不改变研究问题、队列、细胞类别、去卷积方法、模型、结局、阈值、seed 或解释边界。

## 1. 修正原则

冻结规范哈希：

```text
D54C00C3939683ECB3B9F42316B749ECBACFA72C021096B6AA154FB43F2AE458
```

实现中发现的错误均属于数据读取、样本对齐、质控汇总或结果缓存问题。修正后，6 个队列、24 个模型单元全部从头重跑；由错误实现产生的中间结果均已丢弃，未用于结果报告、图表或稿件。没有在看到最终结局后修改统计设计。

## 2. 已发现并修复的实现问题

### 2.1 Seurat v5 counts layer 的 dimnames 缺失

冻结单细胞对象 `data/derived/GSE228421_P1P3_final.rds` 的稀疏 counts layer 在 Seurat v5 环境下未保留 `dimnames`。若直接使用，细胞与基因可能无法稳定对齐。

修正：

- 从冻结对象读取基因名与细胞条形码；
- 按 feature × cell 顺序恢复 counts 的 `dimnames`；
- 强制检查 counts 列顺序与 `obj@meta.data` 行顺序完全一致；
- 检查通过后再使用 `celltype_final` 和 `major_final`。

该修正不改变参考细胞筛选规则或组成类别映射。

### 2.2 微阵列平台注释未完整读取

GPL570 与 GPL96 的平台注释此前存在只读取文件前部分的实现风险，可能漏掉探针到 gene symbol 的映射。

修正：

- 定位完整的 `!platform_table_begin`；
- 读取完整注释表；
- 只保留唯一、非空且非 `---` 的 gene symbol；
- 再执行冻结的探针筛选与基因合并规则。

该项修正提高了基因覆盖的完整性；最终每个队列的共同基因数均通过预设的 8,000 基因门槛。

### 2.3 data.table 变量遮蔽

在队列循环中，`cohort` 名称与过滤变量发生遮蔽，存在过滤对象错误的风险。

修正：

- 显式设置 `current_cohort <- cohort`；
- 所有队列内过滤统一使用 `current_cohort`。

该修正只影响代码执行正确性，不改变队列构成。

### 2.4 组成比例 QC 的聚合层级错误

早期 QC 汇总在尚未按样本求和前就对全部行取最小值/最大值，不能验证“每个样本的组成比例和为 1”。

修正：

1. 先按 `cohort × method × panel × gsm` 对 10 类或 9 类比例求和；
2. 再汇总每个队列内的最小和、最大和、最小比例、最大比例和缺失数。

最终 QC 显示 24/24 个 method × panel × cohort 单元均满足：每样本比例和为 1、无缺失值。

### 2.5 模型缓存 key 遗漏 method 与 panel

结果缓存最初仅使用“队列 + 特征集合”作为 key，未包含去卷积方法和组成面板。由于不同 method/panel 可能使用同名特征，部分模型结果会被错误复用。

修正：

```text
cohort | method | panel | features
```

缓存 key 改为同时包含队列、去卷积方法、组成面板和特征集合。修复后：

- 删除全部受影响中间结果；
- 24 个 cohort × method × panel 单元全部重新拟合；
- 每个单元独立执行 leave-one-patient-out；
- 固定 out-of-fold 预测重新生成，并重新执行 2,000 次患者级 bootstrap。

这是实现错误，不是结局驱动的统计设计变更。报告中的 24 个结果均来自修复后的全量重跑。

## 3. 未改变的事项

以下内容与冻结单完全一致：

- 6 个队列及 274 对患者；
- MuSiC 主方法与 NNLS 一致性方法；
- 严格 10 类与宽泛 9 类面板；
- ALR 参考类别 `Fibroblast` 与 `epsilon = 1e-4`；
- 非负 ridge logistic、`lambda = 1`；
- leave-one-patient-out；
- 2,000 次患者级 bootstrap、固定 out-of-fold 预测；
- 校正后增量定义；
- 0.03 判定阈值；
- AUC ceiling 规则；
- bootstrap 随机种子规则；
- 所有解释边界。

## 4. 最终执行核查

| 核查项 | 结果 |
|---|---:|
| 队列 | 6 |
| 样本 | 548 |
| 患者对 | 274 |
| 模型单元 | 24 |
| 每样本组成比例和 | 1.000000 |
| 缺失组成值 | 0 |
| 共同基因范围 | 11,263–17,023 |
| 模型收敛失败 | 0 |
| bootstrap 有效重复 | 每个单元 2,000 |

## 5. 最终文件哈希

| 文件 | SHA256 |
|---|---|
| 冻结 amendment | `D54C00C3939683ECB3B9F42316B749ECBACFA72C021096B6AA154FB43F2AE458` |
| `analysis/57_route_a_cell_composition_adjustment.R` | `F125D01CB7F6BBE1467FF161BBF47C3E1A8A5C859CCB8DBBD1D762548127E13B` |
| `analysis/58_route_a_composition_adjusted_benchmark.mjs` | `6A9D171D57838857BD3579DBC27A4E89EED929AF40C7FA004FFC91815ABF5456` |

## 6. 解释限制

本分析中的组成是 **estimated composition**，不是实测细胞组成。单细胞参考仅含 3 名供者和 6 个样本；MuSiC 与 NNLS 的结果存在方法差异；组成与 lesional status 高度相关，存在 over-adjustment。校正结果不能升级为独立机制证据、真实组成校正、临床效用或外来患者验证。