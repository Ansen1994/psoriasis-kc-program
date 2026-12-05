# Route A A3 验证报告

- 日期：2026-11-24
- 状态：`VALIDATED_WITH_IMPLEMENTATION_DEVIATION_CORRECTED`
- 结果报告：`docs/route-a-a3-cohort-platform-specificity-results-2026-11-24.md`
- 结果报告 SHA256：`4A8DA4CDF453BD123F8E1C1AC2E8F909CDFC8F82BF929DA3A3F6B7029B72646F`

## 1. 验证结论

A3 的银屑病队列/平台结果、留一队列描述性影响、AD 疾病情境结果、图件和源数据已完成核对。独立复算通过；发现并修正了一处 AD 评分的实现偏离，修正后已重跑，最终结论只使用修正后输出。

## 2. 输入与冻结边界

| 项目 | 值 |
|---|---|
| A3 冻结案 SHA256 | `1A2319B073E0B744E060F7E3877A8493A0EF8343B6A888EB7CAD09833644A825` |
| 实施冻结 SHA256 | `AFC4804152483FE31AE2C3B127A23A8E0E57EAB4221BA98720550565909C04AE` |
| 主分析脚本 SHA256 | `0F5EBE60856CF0DD8B4196F4B2198362476F5198E5A1F1A7D47CF9A61305E48F` |
| 图脚本 SHA256 | `8502F5D4D581A004AA0FF46E51935C15DDC9ADEDC9E27979298041ABA6F81760` |
| KC program SHA256 | `EB4AF778144E53F510A5474C2FF59C104BCD739A38B0A601F3377248B76CFFF2` |
| A1 patient predictions SHA256 | `87A3AC61A96F40CB9DAA5F6B7A589F61A12855856DE55DBDAD45BDC100AA1BCA` |
| GSE121212 raw counts SHA256 | `BDCFD8FB24858B4D11A5BED16F8383BA5B9D1203F6855104FC38CE4F1A3E6CA6` |
| signature registry SHA256 | `638ABF2F0B6457F6D6CA407DAEAF313B96A7F4246283532BECA61926C7998184` |

上游 PSO 预测未重新拟合；A3 只汇总冻结的 patient-level out-of-fold predictions。AD 在 GSE121212 内单独拟合，未与 PSO 合并。

## 3. 实现偏离及修复

### 3.1 AD 评分偏离

冻结案要求 AD 在队列内逐基因 z-score 后计算 up−down 方向分。初次实现直接对 logCPM 基因均值作差。该实现不等价，已在查看最终结果后识别并修正为：

1. 仅在 54 个 AD 样本上逐基因估计均值和样本标准差；
2. 零或非有限标准差按 1 处理；
3. 逐基因 z-score；
4. up 基因均值减去 down 基因均值。

原始错误输出已归档至：

`data/route_a_a3_cohort_platform_specificity_2026-11-24/superseded_pre_zscore_correction_2026-11-24/`

该目录不用于最终结果或结论。

### 3.2 AD 预测表标识偏离

初次输出将主分析与急性敏感性预测直接拼接，缺少分析集列。已加入 `analysis_set` 并重跑。最终预测表：

- 主分析：54 行，54 个唯一 `analysis_set + patient_id + gsm`；
- 急性敏感性：42 行，42 个唯一 `analysis_set + patient_id + gsm`。

### 3.3 偏离对结论的影响

修正后 AD 主分析 Delta AUC = `0.053497942386831254`，95% CI `-0.002743484224965731` 至 `0.10699588477366262`，状态仍为 `uncertain`；急性敏感性 Delta AUC = `0.024943310657596363`，95% CI `-0.013605442176870763` 至 `0.07482993197278909`，状态仍为 `uncertain`。2000/2000 次 bootstrap 有效，模型收敛失败均为 0。核心路线判断不因修正而改变。

## 4. 数值核验

| 项目 | 报告值 | 独立复算/状态 | 结论 |
|---|---:|---|---|
| GSE14905 Delta AUC | 0.317602 | 冻结值一致 | 通过 |
| GSE41664 Delta AUC | 0.206479 | 冻结值一致 | 通过 |
| GSE201827 Delta AUC | 0.030769 | 冻结值一致 | 通过 |
| GSE154200 Delta AUC | 0.019370 | 冻结值一致 | 通过 |
| GSE121212 PSO Delta AUC | 0.053498 | 冻结值一致 | 通过 |
| GSE6710 | 0.000000 | AUC ceiling | 通过，不按阴性处理 |
| AD 主分析 Delta AUC | 0.053498 | 从预测表复算完全一致 | 通过 |
| AD 急性敏感性 Delta AUC | 0.024943 | 从预测表复算完全一致 | 通过 |

AD 主分析从 54 行预测独立计算 AUC(program+GO4) − AUC(GO4) = `0.053497942386831254`，与报告值绝对差 `0`；急性敏感性从 42 行预测独立计算 = `0.024943310657596363`，与报告值绝对差 `0`。

## 5. 图件验证

- `Figure_A3_cohort_platform_specificity.png`：3360 × 2460 px，300 dpi，258,869 bytes；
- `Figure_A3_cohort_platform_specificity.pdf`：单页，806 × 590 pt，45,745 bytes；
- source data：`Figure_A3_source_data.csv`，1,522 bytes；
- manifest：`Manifest_A3.csv`，18 个输出文件的路径、字节数和 SHA256；
- 三面板均完整显示；A 面板六队列、B 面板七行（含 reference）、C 面板三项均无裁切；
- GSE6710 使用 AUC ceiling 形状，未显示为阴性；
- AD 与 PSO 分开呈现，未合并；
- 图注明确“LOO-patient nonnegative ridge logistic models (lambda = 1); 2,000 patient bootstrap replicates; support requires lower 95% CI >= 0.03”；
- 由 PDF 与 PNG 两种输出目视核对，无标签遮挡、图例缺失或面板错位。

## 6. 一致性检查

- 6 个银屑病队列、274 对患者、548 个样本与冻结设计一致；
- 平台状态计数：GPL570 为 2 supported / 1 uncertain；RNA-seq 为 0 supported / 2 uncertain；GPL96 为 1 ceiling；
- leave-one-cohort-out 共 7 行（含 reference），移除 GSE14905 或 GSE41664 后各剩 1 个 supported；
- AD 主分析 27 对、急性敏感性 21 对，均为完整配对；
- AD 覆盖 29/30 = 96.67%，高于 80% 门槛，缺失 CCL27 未插补；
- AD 与 PSO 来自同一 GSE121212，不作为独立患者来源；
- 未修改 v8 稿件，未锁期刊，未创建投稿包，未发预询，未上传/付款/提交。

## 7. 最终状态

A3 分析、图件、源数据、结果报告和验证报告已完成。最终路线建议为保留“方向可重复但平台/任务边界明显的计算 benchmark”定位，不追求独特 signature。该建议需作者审阅后再决定是否修改稿件或进入任何投稿动作。
