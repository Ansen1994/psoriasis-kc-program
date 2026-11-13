# 长任务运行守则（Runbook for Long Jobs）

- 版本：v1（2026-11-13）
- 适用范围：单细胞、空间、bulk 批量计算等预计运行 >5 分钟或峰值内存 >2 GB 的脚本
- 由来：`analysis/37_gse173706_kc_reannotation.R` 首次运行 10 分钟后 `std::bad_alloc`，零产出，事后重跑仅 8 分钟

## 1. 一条铁律

> 长脚本必须能随时回答三个问题：**现在跑到哪一步、用掉多少内存、失败了能从哪一步接着跑。**

做不到这三点的脚本不允许直接全量运行。

## 2. 开跑前检查（Pre-flight）

### 2.1 内存闸门

本机基准（2026-11-13）：物理内存 31.8 GB，提交上限 39.8 GB。

判定用**双条件**，任一条不满足即不开跑：

| 条件 | 阈值 | 说明 |
|---|---|---|
| 可用提交内存 | ≥ 2 × 预估峰值 | 主判据，绝对量优先 |
| 可用提交内存 | ≥ 4 GB | 兜底下限，防止小任务也被拖死 |
| 提交占用率 | < 70% 才允许跑中型任务 | 软告警线 |
| 提交占用率 | < 60% 才允许跑重型任务（Seurat/空间） | 硬闸门 |

**为什么不用"85% 就提醒"：** 百分比阈值只在任务规模与机器规模相称时成立。本机 85% 意味着只剩约 6 GB，而一次 60k 细胞的 Seurat 重注释峰值约 7.5 GB——85% 才报警时已经来不及。反过来，跑一个 200 MB 的表格脚本，85% 也只是虚警。所以：**先看绝对余量，再看百分比**；百分比只用于分级告警（70% 提醒、60% 拦重型任务）。

### 2.2 预估峰值（3 分钟能做完）

1. 取 3 个代表性样本跑通全流程，记录 `gc()` 输出的 `max used` 列；
2. 峰值 ≈ 单样本峰值 × 样本数 × 0.6（稀疏累积不会线性叠加）+ 1.5 GB（Seurat 对象与缩放矩阵）；
3. 该估算值 × 2 与可用提交内存比较。

### 2.3 数据侧检查

- 数据是否已在 `sources/raw/` 落盘且未被修改；
- 是否会产生重复下载（本项目禁止重复下载 GSE13355/GSE30999/GSE14905）；
- 输出目录是否可写、磁盘剩余空间是否 > 峰值 × 2。

## 3. 脚本契约（Script Contract）

所有长脚本必须包含以下四件套：

```r
step <- function(msg) {
  cat(sprintf('[%s] %s | heap %.1f GB\n', format(Sys.time(), '%H:%M:%S'), msg,
              sum(gc()[, 2]) / 1024), flush = TRUE)
}
```

1. **分步心跳**：每个主要步骤前后各一行 `step()`，含时间戳与堆占用；`flush = TRUE` 必须有，否则日志会被缓冲吞掉。
2. **循环内逐样本进度**：`sample 07/33  KC 2070  heap 0.7 GB`，一行一个样本。
3. **中间产物落盘**：每完成一个样本/一个阶段就写 `rds` 或 `csv.gz`，失败可从断点续跑。缓存命名 `cache/<脚本号>/<样本>.rds`。
4. **末行哨兵**：正常结束打印 `DONE <脚本号> <用途>`；日志里没有这一行就视为未完成，不得引用其输出。

内存纪律：

- 禁止 `as.matrix(fread(...))` 直接取全基因矩阵；先算 QC 列和，再子集细胞与基因；
- 稀疏优先（`Matrix(..., sparse = TRUE)`），`do.call(cbind, ...)` 前后各 `gc()`，并及时 `rm()`；
- 只对 `VariableFeatures` 做 `ScaleData`，不要全基因缩放；
- 单次 `gc()` 后堆占用不下降，说明还有大对象被引用，先 `rm()` 再继续。

## 4. 运行与监控

1. 后台运行，日志重定向到 `logs/<脚本号>_<用途>.log`；
2. 每 30–60 秒 `tail` 一次日志；
3. **90 秒无新行 = 疑似卡死**，立即执行第 5 节三连查，不干等；
4. 设置超时预算（单细胞重注释 25 分钟、bulk 分析 10 分钟），超时主动中断并保留缓存；
5. 中断用正常终止（`Stop-Process`），不直接拔电源式强杀，避免 `rds` 写坏。

## 5. 失败三连查（30 秒）

```powershell
Get-Content logs\<脚本>.log -Tail 15
Get-Process -Name Rscript,R -ErrorAction SilentlyContinue |
  Select-Object Id,@{n='RAM_MB';e={[math]::Round($_.WorkingSet64/1MB,0)}},CPU
Get-CimInstance Win32_OperatingSystem |
  Select-Object @{n='FreeCommit_GB';e={[math]::Round($_.FreeVirtualMemory/1MB,1)}}
```

判定表：

| 现象 | 结论 | 处理 |
|---|---|---|
| `std::bad_alloc` | 内存不足，C++ 层无调用栈 | 按第 6 节降内存，不要原样重跑 |
| `Execution halted` 无错误行 | 多为被系统终止 | 查事件日志/内存，降规模重跑 |
| 进程仍在但日志 90 秒不动 | 疑似死循环或垃圾回收抖动 | 抓 `gc()` 前最后一步，改分块 |
| 日志停在某样本 | 该样本数据异常 | 单独跑该样本，检查列名与维度 |

## 6. 内存超限的降级顺序

按代价从低到高，逐级尝试，不要一次全改：

1. 关掉后台程序（浏览器、AI 客户端），腾出提交内存；
2. 逐样本处理，处理完立即 `rm()` + `gc()`，只保留结果矩阵；
3. 基因过滤（检出细胞数 ≥10）后再合并；
4. 只保留分析所需基因（marker/signature/panel），放弃全基因聚类；
5. 降低 `npcs`、`nfeatures`；
6. 聚类阶段抽样（如 30k 细胞建图，再按最近邻投影全量细胞），须在方法与日志中写明；
7. 最后才考虑换 HDF5/`bigmemory` 或换机器。

## 7. 收尾

- 日志末行必须是 `DONE ...`；
- 更新 `docs/resume-card.md` 的停点与产出清单；
- 在 `docs/decision-log.md` 记录本次失败原因与改动（若影响结果口径）；
- 若改动了算法或缩放参数，重跑下游所有依赖该输出的图。

## 8. 本次事故复盘（作为案例）

| 项 | 事实 |
|---|---|
| 崩溃时间 | 02:28:24，`std::bad_alloc` |
| 白烧时间 | 约 10 分钟（02:18 起跑，零产出） |
| 根因 | 33 个样本全基因稠密读取 + 23,866 × 65,756 全基因稀疏对象；同时后台占用 26.2/39.8 GB |
| 诊断耗时 | 约 1 分钟（日志尾行 + 进程 + 内存） |
| 修复耗时 | 3 分钟改脚本 + 8 分 13 秒重跑 |
| 关键缺陷 | 脚本无进度输出、无中间落盘，崩溃前无法定位；`bad_alloc` 无调用栈可查 |
| 修复后 | 逐样本稀疏、基因 ≥10 细胞过滤、每步 `gc()` 与心跳；峰值 7.5 GB，8 分钟完成 |

### 8.2 案例二：DOCX 转换（2026-11-13）

| 项 | 事实 |
|---|---|
| 目标 | 把 CCID 手稿 Markdown 转成投稿用 DOCX（双倍行距、连续行号、页码） |
| 方案一 | Word COM 逐段 `TypeText` + 每段 `TypeParagraph`，行号一开始就开 → **>6 分钟无产出**，中止 |
| 方案二 | COM + 关屏幕刷新 + 行号延后 → 30 秒写完 151 段，但开启行号 + 保存时 **>150 秒**无响应，中止 |
| 方案三 | 直接生成 OOXML（`document.xml` + `styles.xml` + `footer1.xml`），**4 秒**完成三个文件 |
| 根因 | 用进程间 COM 做本可纯文本完成的事；Word 每插一段触发全文重排，成本随文档增长近似 O(n²) |
| 次因 | 未做小样本计时；未遵守“90 秒无进展即中止”；脚本编码、zip 条目名、`[Content_Types].xml` 三处低级错误 |
| 正确耗时 | 生成 4 秒 + Word 验收 15 秒 |

## 9. 文档转换类任务专项规则（DOCX / XLSX / PPTX）

> 适用范围：Markdown → DOCX、模板填充、批量报告生成。

### 9.1 选择实现路径

1. **默认直接生成 OOXML**：DOCX/XLSX/PPTX 本质是 zip + XML，纯文本变换不需要 Office。
2. **禁止逐段调用 Office COM**（`TypeText` / `TypeParagraph` / 单元格逐个赋值）。COM 只允许用于**一次性**操作，例如 `Document.Open` 验收、`ExportAsFixedFormat` 导出 PDF。
3. 若确实必须用 COM（如套用复杂模板），必须：关闭 `ScreenUpdating`、最后再启用行号/分节、整篇文本一次 `InsertFile` 而非逐段写入。

### 9.2 先计时再全量

- 先取 20 段做 smoke test 并计时；
- 单段 >50 ms 或整体预估 >30 秒 → 立即换方案，不要“再等等看”；
- 时间预算：单文档 ≤60 秒；超预算即中止并复盘。

### 9.3 编码与路径

- 生成脚本只写 **ASCII**（注释也用英文），或写成 UTF-8 **带 BOM**；
- 路径优先用相对路径，避免 PowerShell 5.1 按 ANSI 解析中文目录（典型症状：`工作台` 变 `宸ヤ綔鍙`）；
- 处理含 `[ ]` 的路径（如 `[Content_Types].xml`）一律用 `-LiteralPath`。

### 9.4 OOXML 打包校验（生成后立即执行）

| 检查项 | 要求 |
|---|---|
| 部件名分隔符 | 必须是 `/`，不能出现 `\` |
| 必需部件 | `[Content_Types].xml`、`_rels/.rels`、`word/document.xml`、`word/styles.xml` |
| 关系文件 | `word/_rels/document.xml.rels` 中的 rId 必须与正文引用一致 |
| 样式生效 | 打开后 `Paragraphs(i).Style.NameLocal` 应为“标题 1/2/3”，不能全是“正文” |
| 行号 | `PageSetup.LineNumbering.Active = -1` |

### 9.5 验收（唯一标准）

用 Office 打开且**不弹修复对话框**，然后读取四项统计：页数、词数、段落数、行号开关。四项与预期一致才算完成；打不开或提示修复即视为失败，不得交付。

### 9.6 本次踩过的坑（禁止重犯）

1. zip 条目名用 `\`：Word 能打开但样式与关系全部失效；
2. 忘记写 `styles.xml`：标题全部退化为正文；
3. `Test-Path` 对 `[Content_Types].xml` 返回 false（通配符），导致核心部件漏打包；
4. 脚本编码不一致导致中文路径乱码；
5. 遗留不可见的 Word 进程：自动化失败后必须终止自己启动的实例，且不得影响用户已打开的文档。

### 9.7 现成工具（优先复用，不要重写）

`scripts/md_to_docx.ps1` 已封装上述规则，纯 OOXML 生成，不依赖 Office：

```powershell
# 双倍行距 + 连续行号（投稿正文）
powershell -NoProfile -ExecutionPolicy Bypass -File scripts\md_to_docx.ps1 `
  -InputPath draft.md -OutputPath draft.docx -LineNumbers

# 单倍行距、无行号（Title Page / Cover Letter）
powershell -NoProfile -ExecutionPolicy Bypass -File scripts\md_to_docx.ps1 `
  -InputPath title.md -OutputPath title.docx -SingleSpacing
```

约定：Markdown 中单独一行 `[[PAGEBREAK]]` 表示分页；`#`/`##`/`###` 映射为标题 1/2/3；
`**粗体**`、`*斜体*`、`<sup>上标</sup>`、`` `代码` `` 均按行内格式转换。

实测：CCID 正文（6,849 词、159 段、27 页）生成耗时 **1.5 秒**（含 PowerShell 启动）。
