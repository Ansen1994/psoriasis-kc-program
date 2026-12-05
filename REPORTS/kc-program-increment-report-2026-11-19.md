# 30 基因 KC-proliferating 程序增量评估报告

- 日期：2026-11-19
- 状态：已整合到主稿 v3、补充材料 v2、Cover Letter v3 和独立 v3 上传包；当前停在作者人工复核闸门，未上传、未付款、未提交
- 分析脚本：`scripts/benchmark_kc_program_increment.mjs`
- 绘图脚本：`scripts/plot_kc_program_increment.R`
- 结果目录：`data/integrated_validation/increment_stage_2026-11-19/`

## 1. 本次分析回答的问题

本次分析不以“重新寻找标志物”为目标，而是在冻结 30 基因程序、方向和评分口径后，检验它是否能在一组预设的简单生物学基线之上提供额外区分能力。

可回答的问题是：

> 在皮损与非皮损配对任务中，30 基因 KC-proliferating 程序相对于 KRT16、炎症、IFN-gamma 和增殖基线，是否有一致的增量？

本次分析不能回答：

- 该程序是否是独特的基因级诊断标志物；
- 该程序是否具有临床诊断或治疗决策价值；
- 该增量是否在健康对照、不同严重度或前瞻性临床队列中成立；
- 单细胞状态、空间定位或治疗可逆性是否由本次增量分析直接验证。

## 2. 数据与任务边界

### 2.1 队列与样本

| 队列 | 患者对 | 样本数 | 原始程序单独 AUC |
|---|---:|---:|---:|
| GSE14905 | 28 | 56 | 1.000000 |
| GSE41664 | 53 | 106 | 0.997864 |
| GSE6710 | 13 | 26 | 1.000000 |
| GSE154200 | 88 | 176 | 0.990702 |
| 合计 | 182 | 364 | 不合并报告 |

终点 D2 定义为：同一患者的皮损样本记为 1，配对非皮损样本记为 0。该终点不是健康对照诊断，也不是严重度或治疗反应预测。

### 2.2 30 基因程序覆盖

| 队列 | 平台可映射 | 冻结评分实际使用 | 说明 |
|---|---:|---:|---|
| GSE14905 | 30/30 | 30/30 | 完整覆盖 |
| GSE41664 | 30/30 | 30/30 | 完整覆盖 |
| GSE6710 | 27/30 | 26/30 | 冻结评分实际缺 `SAA2`、`ST6GALNAC1`、`ANKRD33B`、`PKIB` |
| GSE154200 | 30/30 | 30/30 | 完整覆盖 |

GSE154200 的覆盖率来自冻结评分审计，不使用仅包含 3 个程序基因的基线评分矩阵来推断程序覆盖率。

## 3. 冻结方法

1. 30 基因集合和分析方向在本次增量分析前已冻结；不重新挑基因，不反转评分方向。
2. Core4 基线由 `KRT16 + HALLMARK_INFLAMMATORY_RESPONSE + HALLMARK_INTERFERON_GAMMA_RESPONSE + HALLMARK_E2F_TARGETS` 构成。
3. GO4 敏感性基线使用 `GOBP_KERATINOCYTE_DIFFERENTIATION` 替换 `KRT16`，其余三个特征不变。
4. 模型为非负 ridge logistic regression，截距不惩罚，`lambda=1`。
5. 验证采用患者级留一法；同一患者的皮损和非皮损样本同时从训练集中留出。
6. 不确定性采用患者级 bootstrap 2000 次和百分位 95% CI。
7. 预设最小有意义增量为 `Delta AUC=0.03`：
   - 95% CI 下限 `>=0.03`：`supported`；
   - 95% CI 上限 `<0.03`：`not_supported`；
   - 其余情况：`uncertain`。
8. 本次 8 个增量比较模型收敛失败数为 0。

## 4. 主要结果

| 队列 | 基线 | 基线 AUC | 联合模型 AUC | Delta AUC (95% CI) | 判定 |
|---|---|---:|---:|---:|---|
| GSE14905 | Core4 | 0.609694 | 0.996173 | 0.386480 (0.198948-0.574011) | supported |
| GSE14905 | GO4 | 0.678571 | 0.996173 | 0.317602 (0.161958-0.478316) | supported |
| GSE41664 | Core4 | 0.831613 | 0.995728 | 0.164115 (0.073683-0.265584) | supported |
| GSE41664 | GO4 | 0.789249 | 0.995728 | 0.206479 (0.134567-0.279824) | supported |
| GSE6710 | Core4 | 1.000000 | 1.000000 | 0.000000 (0.000000-0.000000) | not_supported |
| GSE6710 | GO4 | 1.000000 | 1.000000 | 0.000000 (0.000000-0.000000) | not_supported |
| GSE154200 | Core4 | 0.986312 | 0.989282 | 0.002970 (-0.000129-0.007619) | not_supported |
| GSE154200 | GO4 | 0.965522 | 0.984892 | 0.019370 (0.007619-0.033578) | uncertain |

## 5. 结果解释

### 5.1 GSE14905 与 GSE41664

两个队列均显示，在冻结方向和模型规则不变的情况下，30 基因程序相对于 Core4 和 GO4 两个简单生物学基线具有超过预设阈值的增量。该结果支持程序捕捉到了基线尚未完全覆盖的 KC/增殖相关信息。

但这两个队列的基线本身并不弱：GSE41664 的 Core4 基线 AUC 已达到 0.831613。增量应解释为“高于该预设复合基线的额外区分”，不能解释为程序独立创造了一个新的诊断任务。

### 5.2 GSE6710

两个基线在该队列均达到 AUC 1.000000，已经没有可测量的提升空间。因此，`Delta AUC=0` 只说明该队列无法区分增量，不能据此宣称程序无效，也不能据此宣称程序有效。

### 5.3 GSE154200

Core4 基线 AUC 为 0.986312，程序加基线后仅为 0.989282，Delta AUC 的 95% CI 上限低于 0.03，判定为无支持增量。GO4 基线较弱，Delta AUC 为 0.019370，CI 跨过或用上界接近预设阈值，因此只能判为不确定。

### 5.4 总体结论

本次结果为混合证据：

- GSE14905 和 GSE41664 支持相对预设简单生物学基线的增量；
- GSE6710 因 AUC 天花板无法评价增量；
- GSE154200 对 Core4 不支持增量，对 GO4 仅为不确定；
- 不能写成“四队列一致优于基线”；
- 不能写成“30 基因程序是独特诊断标志物”；
- 不能据此单独主张临床诊断用途。

## 6. 可安全写入稿件的英文措辞

### 6.1 Results

> In the paired lesional-versus-nonlesional task, the fixed 30-gene KC-proliferating program showed cohort-dependent incremental discrimination beyond two prespecified simple biological baselines. The increment was supported in GSE14905 and GSE41664 for both the Core4 and GO4 baselines. In GSE6710, both baselines achieved complete separation, so incremental value could not be distinguished. In GSE154200, the increment was not supported against Core4 and remained uncertain against GO4.

### 6.2 Interpretation

> These findings support a context-dependent incremental signal rather than a unique diagnostic biomarker. They do not establish clinical utility or biological redundancy, and the high discrimination in some cohorts limits the ability to quantify further gain.

### 6.3 Limitations

> The benchmark used paired lesional and nonlesional skin, and the results are therefore specific to this task. Cohort composition, platform coverage, and baseline discrimination varied across datasets. In particular, GSE6710 showed complete separation for both baselines, leaving no measurable headroom for incremental improvement. The analysis does not directly evaluate treatment response, spatial localization, or prospective clinical decision-making.

## 7. 图件与质量检查

- 主图：`data/integrated_validation/increment_stage_2026-11-19/figure_kc_program_increment.png`
- 矢量图：`data/integrated_validation/increment_stage_2026-11-19/figure_kc_program_increment.pdf`
- 图数据：`data/integrated_validation/increment_stage_2026-11-19/figure_kc_program_increment_data.csv`
- PNG 尺寸：3300 x 2220，300 dpi；
- 图中所有标签已改为 ASCII，避免 `Delta`、分隔符和状态名出现字体缺字；
- PDF 已独立渲染复核，PNG 与 PDF 内容一致；
- PDF 复核图：`data/integrated_validation/increment_stage_2026-11-19/checks/figure_kc_program_increment_pdf_render_check.png`；
- 模型指标行数：20；
- 患者预测长表行数：1820；
- 样本评分行数：364；
- 模型收敛失败：0。

## 8. 复现与冻结校验

```powershell
node scripts/benchmark_kc_program_increment.mjs
Rscript scripts/plot_kc_program_increment.R
```

本次运行约 5.4 秒，bootstrap 为 2000 次。

关键 SHA256：

- `scripts/benchmark_kc_program_increment.mjs`：`2ABF89D59872E2B1634E02545EEF9E5BE5C5C109701477D68CF4EF0680FC233B`
- `scripts/plot_kc_program_increment.R`：`E4388EF5B07236C6B1612164A4B80B3A87EBA648938E40C9D529C26898351282`
- `increment_model_metrics.csv`：`E7E1BC9305E2C4EC2252C7D3D83E29EAC8A2EF0A8A659D3E02AA27F24E1674FE`
- `figure_kc_program_increment.png`：`90F2A8D20090DEBD1ED9D9D66F7B490522968ECB17813A17A9638672F3DF4B12`
- `figure_kc_program_increment.pdf`：`31955F0D06D9CF7829AF50C2023529AD6B657BA2ACE39D0BDAA9C4855841A518`

## 9. 当前处置建议

本报告的增量结果已作为“相对简单生物学基线的混合增量证据”整合到综合 KC 主稿 v3 和补充材料 v2，并已进入作者逐页复核阶段。正文、图注、摘要、讨论和局限性均已按四队列边界核对，保留 GSE6710 的 AUC 天花板以及 GSE154200 的不支持或不确定结果，且不得表述为“独特标志物”“四队列一致阳性”或“临床诊断可用”。

