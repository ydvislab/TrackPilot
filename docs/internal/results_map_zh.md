# 结果去向表（v3 论文）

本文件说明论文用到的每一项结果：用的是哪个模型、哪些数据、目前状态，以及放在正文、补充材料还是只作内部记录。
写进论文之前，正文和表格的具体写法逐项与 Yu Dong 确认。

## 名词

- **TrackPilot**：冻结的 v3 方法（`trackpilot.core.V3`，软件包默认设置）。论文中所有 “TrackPilot” 都指它。
- **基础模型（base model）**：去掉三个组件的 TrackPilot（`trackpilot.core.BASE`，即原来的 v2）。三个组件是 asinh 变换、
  以正值为中心的斜率先验和共享残差。
- **测试单元**：开发时没有用到的单元。Siraj 63 个位点（每个两种细胞类型）、Kircher 11 个区域（17 个实验）、
  神经元 80 个区域。另有从未进入开发的数据：全部 Enformer 和 AlphaGenome 2 预测，以及 5 个小鼠细胞区域。
- **开发单元**：Siraj 62 个位点、神经元 79 个区域、Kircher 5 个开发实验。只用来做选择（v3 的组件、CODA 风格基线的
  κ、交叉位点先验的 λ），不用来报告精度结论。

## 三条规则

1. 正文和补充材料 S4 及以后的所有精度数字，都来自 TrackPilot（v3）在测试单元上的运行（20 次重复，每次随机取一半变异
   作为候选池，在另一半上计算 Spearman 相关）。对照方法使用同样的候选池和留出变异。
2. 基础模型早先的运行（v2 时期，`results/a1`，例如 200 次重复、全部 125 个位点）只出现在补充表 S1，用来交代方法是
   怎样定下来的，不与 v3 的数字放在同一张表里。基础模型在 Table 2、Fig. 3 中的数字来自 v3 的运行（测试单元、
   20 次重复），两处单元和重复次数不同，图注中写明。
3. 需要选参数的对照方法（CODA 风格基线的 κ、交叉位点先验的 λ），只在开发单元上按事先写进代码的规则选择；测试单元
   只报告选定后的结果。

## 每项结果的去向

状态：✔ 已完成。第 12–23 项于 2026-12-13 写入论文（`pilot/scripts/run_v3_extra.sh` 的补跑结果），“正文”一栏写的是实际写入
的位置；正文的具体措辞仍待你确认，中文对照见 `manuscript_zh.md`。正文仍为 8 页。

### 已在论文中的结果

| # | 结果 | 模型 | 单元 | 状态 | 正文 | 补充材料 |
|---|---|---|---|---|---|---|
| 1 | 相对默认预测的精度，k = 1–16 | v3 | Siraj、Kircher、神经元测试单元 | ✔ | Table 1、Fig. 3、摘要、3.2–3.3 | Table S5 |
| 2 | 事先规定的四个检验 V1–V4 | v3（V1 对照基础模型） | 测试单元 | ✔ | Methods、3.2–3.3 | Table S4 |
| 3 | 示例：*IRF4* 增强子 | v3 | Kircher 测试单元 | ✔ | Fig. 2、3.1 | — |
| 4 | 1,018 条轨道与实测效应的相关 | 不涉及模型（数据本身） | *IRF4* | ✔ | Fig. 1a | — |
| 5 | 其他选点：随机、预测效应最大、一轮选点 | v3 推断 | 测试单元 | ✔ | Table 2、3.4 | Table S6 |
| 6 | 少标签回归：岭回归、LASSO、重新拟合默认预测 | 不涉及 TrackPilot | 测试单元 | ✔ | Table 2、3.5 | Table S6 |
| 7 | 消融：基础模型、分别去掉三个组件 | v3 及其消融 | 测试单元 | ✔ | Table 2、3.5、Fig. 3 | Table S5、S6 |
| 8 | 留出 fold 检查点、Enformer、小鼠细胞 | v3 | 测试单元，或从未进入开发的数据 | ✔（Enformer 的 Siraj 于 2026-12-14 补齐为全部 63 个测试位点；表 S8、S9 的描述性分析于 2026-12-18 补跑） | 3.6 | Table S5、S7 |
| 9 | 逐位点差异 | v3 | Siraj 测试单元 | ✔ | — | Fig. S1 |
| 10 | 开发记录：35 种配置 | 候选配置 | 开发单元 | ✔ | Methods “Model development” | Table S2、S3 |
| 11 | 基础模型早先的检验 | 基础模型（早先的运行） | 全部单元 | ✔ | Methods “Model development” 一句 | Table S1 |
| 24 | AlphaGenome 2：事先规定的检验 A1–A4，全部成立；描述性对比 AlphaGenome 1 | v3（冻结，不改参数） | Siraj 63 个测试位点，22 个条件，47 条实测轨道 | ✔（2026-12-13） | 摘要、引言、Methods “Predictions”和“Held-out data and tests”、Table 1 最后三行、3.6 第一段、讨论（新模型一段）、局限、Data availability | 第 S3 节，Table S14–S17（`paper/supp_ag2.tex`，由 `make_supplement.py` 从 `results/ag2/` 生成；2026-12-13 S2 加入补跑的 Table S8–S13 后，由 S8–S11 后移） |
| 25 | AlphaGenome 2 扩展：Kircher、小鼠细胞、神经元，事先规定的检验 B1（同 V4）成立；三个来源在四项实验上并列 | v3（冻结，不改参数） | Kircher 11 个区域、小鼠细胞 5 个区域、神经元 80 个区域；每个数据集一个 20–25 个条件的面板，32–49 条实测轨道 | ✔（2026-12-18） | Methods “Predictions”和“Held-out data and tests”、3.6 第三段、讨论、局限、Data availability | 第 S3.2 节，Table S18–S22（`paper/ag2_extension_results.py` → `results/ag2/extension_*`、`three_models.tsv`、`neuron_api_change.tsv`；轨道规则表因此由 S18 变为 S23） |

### 补跑的结果（均为 v3；2026-12-13 写入论文）

| # | 结果 | 单元 | 状态 | 正文 | 补充材料 |
|---|---|---|---|---|---|
| 12 | 主动模型选择：CODA 风格（单条轨道、后验平均）、MODEL SELECTOR 风格 | κ 在开发单元上选；测试单元报告 | ✔（2026-12-13） | Table 2 加 2 行（CODA 风格：单条轨道、后验平均）；Methods “Comparisons”；3.5 一句（MODEL SELECTOR 风格只写“相近”，数字在 Table S6） | Table S6 |
| 13 | 按期望信息增益选点 | 测试单元 | ✔（2026-12-13） | Table 2 加 1 行；Methods “Comparisons”；3.4 一句 | Table S6；收敛检查见 Table S12 |
| 14 | 一轮选点的两种简单准则：先验加权分歧、无加权分歧 | 测试单元 | ✔（2026-12-13） | — | Table S6 |
| 15 | 残差岭回归（先校准默认预测，再对残差做岭回归） | 测试单元 | ✔（2026-12-13） | Table 2 加 1 行（无图谱情景没有锚点、k = 2 未运行，记为 “--”，图注说明）；Methods “Comparisons”；3.5 半句 | Table S6 |
| 16 | 均匀先验消融（不用元数据先验） | 测试单元 | ✔（2026-12-13） | Table 2 加 1 行；Methods “Comparisons”；3.5 一句 | Table S6 |
| 17 | 轨道族改为隐藏轨道之后再聚类 | 测试单元 | ✔（2026-12-13） | 差别不超过 0.001：Methods “Evaluation”（Scenarios）一句 | Table S6 |
| 18 | 适用性检查（置换检验后回退到默认预测） | 10 个测试数据集 | ✔（2026-12-13） | Implementation 一句；3.2（神经元一段末）一句 | Table S9 |
| 19 | 效应方向准确率 | Siraj、Kircher（神经元数据没有显著性标注） | ✔（2026-12-13） | 3.3 一句 | Table S8 |
| 20 | 按“默认预测与最佳轨道的差距”分四组的增益 | Siraj 测试单元 | ✔（2026-12-13 写入） | 3.3 一句 | Table S10 |
| 21 | 没有自身轨道的人类细胞系（5 个区域） | Kircher 测试单元 | ✔（2026-12-13 写入） | 3.6 一句 | Table S11 |
| 22 | 交叉位点先验 | λ 在开发位点上选；63 个测试位点报告 | ✔（2026-12-13） | 讨论一句 | Table S13 |
| 23 | 单个位点的最大损失 | 测试单元 | ✔ | 不另写：3.2 已有“无匹配轨道时 k = 8 有 1 个位点下降超过 0.05”，与 `worst_units.tsv` 一致 | — |
| 26 | 面板测量噪声的稳健性：按自报标准误重抽交给方法的测量值（0/0.5/1/2 倍），评估标签不动；逐次、单轮、随机三种面板 | v3（冻结，不改参数） | Siraj 63 个测试位点（唯一有可用标准误的数据集） | ✔（2026-12-21；单轮面板 2026-12-23 补齐，事后描述性） | 局限一段 | 第 S2.2 节、Fig. S2（`results/v3/noise.tsv`） |
| 27 | 选点与整条流程的计算开销；分歧准则与期望信息增益的配对计时 | v3（冻结） | 5 个 Siraj 检验位点、2 种细胞、5 次划分计时；准确度用全部 63 个位点的既有结果 | ✔（2026-12-22 重跑，源文件哈希与本分支一致） | Methods “Pilot panels and software”两句 | 第 S2.1 节（`results/efficiency/siraj_k8`；与待办 07 的 `results/benchmark` 的分工见下节末尾） |

### 只作内部记录，不写进论文

- κ 和 λ 在开发单元上的比较结果：论文只在图注中给出选定的值和选择规则（`results/v3/coda_choice.txt`、
  `results/v3/cross_locus/choice.txt`）。
- 旧 v2 时期的 CODA、期望信息增益、适用性检查、效应方向等结果（`results/a1`）：已由 v3 的结果取代，不再报告；
  基础模型的检验结论仍留在 Table S1。
- 软件运行开销（待办 07，`pilot/scripts/benchmark.py` → `results/benchmark/`，记录见
  `docs/internal/benchmark_zh.md`）：面向软件使用者，不写进论文。

**两份开销评估的分工。** 仓库里有两份，问题有重叠，结论不矛盾，但口径不同，引用时不要混用：

| | 第 27 行 `results/efficiency/siraj_k8` | 待办 07 `results/benchmark` |
|---|---|---|
| 面向 | 论文（第 S2.1 节、Methods） | 软件使用者（内部记录） |
| 测什么 | 同一进程内的阶段耗时；分歧准则与 EIG 的**配对**计时 | 同上，另加整条 CLI 命令的墙钟等待时间与峰值 RSS |
| 范围 | Siraj，k = 8，5 个计时位点 | Kircher、神经元等，k = 2/4/8/16，17 个元件、51 次运行 |
| EIG-100 相对分歧准则 | 8.6 倍（Siraj，k = 8） | 11.5 倍（Kircher，k = 2） |

倍数不同是因为数据集、k 和计时口径不同，不是两次测量相互矛盾：EIG 的开销随候选假设数增长，而分歧准则的开销随 k
增长，所以两者的比值本来就随 k 变化。论文只引用第 27 行那份，因为它与正文报告的 Siraj 结果同一批位点、同一个 k。
若日后要把正文改引覆盖面更广的待办 07 那份，需要同时改 Methods、第 S2.1 节、中文稿与双语稿并重新编译。

## 计算检查（2026-12-11）

- 期望信息增益选点用到的每个假设的预测均值和方差，与直接按高斯条件分布计算的结果一致（差异小于 1e-15）。
- 补跑中重新计算的 TrackPilot 选点，与原评估（`v3_paper.py`）结果逐一相同（抽查 Siraj 一个元件，3 种情景 × 3 次
  重复，k = 8 的相关完全一致）。
- 新方法与原评估使用相同的随机候选池、留出变异和随机选点的种子，所以每一行都能与原结果逐对比较。
- κ 和 λ 的选择规则在看到结果之前已写进代码（`paper/v3_extra_results.py`、`pilot/scripts/cross_locus_v3.py`），
  沿用基础模型时期的同一规则。

## 来源文件

- 原评估：`pilot/scripts/v3_paper.py` → `results/v3/summary.tsv`、`by_unit.tsv`（`paper/v3_results.py`）
- 补跑：`pilot/scripts/v3_extra.py`、`cross_locus_v3.py`（`run_v3_extra.sh`）→ `paper/v3_extra_results.py`
  → `results/v3/*.tsv`
- 测量噪声（第 S2.2 节）：`pilot/scripts/v3_noise.py run siraj` → `paper/v3_noise_results.py` → `results/v3/noise.tsv` → `paper/make_figures.py` 的 `noise_curves()`
- 计算开销（第 S2.1 节）：`paper/benchmark_efficiency.py --out results/efficiency/siraj_k8` → `paper/efficiency_table.py results/efficiency/siraj_k8` → 同目录的 `comparison.tsv`、`stages.tsv`、`README.md`
- AlphaGenome 2 扩展：`pilot/scripts/alphagenome2_extend.py`、`v3_paper.py run kircher_ag2/mouse_ag2/neuron_ag2`（及 `_all`）、`pilot/scripts/ag2_neuron_mixed.py` → `paper/ag2_extension_results.py` → `results/ag2/`
- 表格：`paper/make_supplement.py` → `paper/table1.tex`、`table2.tex`、`supp_tables.tex`（表中数字都由脚本生成，
  不手工输入）
