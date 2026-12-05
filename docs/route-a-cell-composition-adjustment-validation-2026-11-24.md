# Route A 估计细胞组成校正分析 · 验证报告

- 日期：2026-11-24
- 状态：`PASS`
- 结果报告：`docs/route-a-cell-composition-adjustment-results-2026-11-24.md`
- 实现修正：`docs/route-a-cell-composition-adjustment-implementation-correction-2026-11-24.md`
- 机器可读验证：`artifacts/validation/route_a_composition_adjustment_2026-11-24/Validation_RouteA_composition_adjustment.json`

## 1. 数值一致性

| 核查项 | 结果 | 判定 |
|---|---:|---|
| 模型单元 | 24 | 通过 |
| cohort × panel 比较组 | 12，每组 2 种方法 | 通过 |
| 状态计数 | supported 4；uncertain 17；not_supported 1；ceiling 2 | 通过 |
| ΔAUC 与冻结结果差异 | 0 | 通过 |
| ΔAUC 位于其 95% CI 内 | 24/24 | 通过 |
| 模型收敛失败 | 0 | 通过 |
| bootstrap 有效重复 | 24/24 单元均为 2,000 | 通过 |

## 2. 组成估计 QC

- 每样本组成比例和均为 1；
- 24/24 个 cohort × method × panel 单元无缺失值；
- 6 个队列样本数和患者对数与冻结表一致；
- 共同基因数 11,263–17,023，均超过 8,000 门槛。

## 3. 方法与共线性一致性

- MuSiC/NNLS：6 个 cohort × panel 状态一致，6 个为 `method-dependent`；
- 24/24 模型至少一个 VIF >10；
- 16/24 模型条件数 >30；
- 10/24 NNLS 模型出现精确共线，VIF = ∞；
- 所有结果按冻结模型完成，不解释单个 ALR 系数。

## 4. 图表验证

- `Figure_RouteA_composition_adjustment.png`：2,880 × 2,160 px，300 dpi；
- `Figure_RouteA_composition_adjustment.pdf`：1 页；
- PDF 独立渲染后与 PNG 均完成目视检查；
- 未发现标题、坐标轴、置信区间、图例或脚注截断；
- 0 与 0.03 判定线、四种状态和两种方法均清晰可辨。

## 5. 范围与投稿状态

- 未修改冻结 amendment 的任何统计参数；
- 未改写 v8 稿件、Results v3 或 Figure 2–5；
- 未创建投稿包；
- 未发送期刊预询；
- 未上传、付款或提交。

## 6. 结论

本敏感性分析执行与文件完整性检查通过。科学结论为：program 的估计组成独立增量不稳健，且依赖去卷积方法。最终定位与下一步需作者决定。