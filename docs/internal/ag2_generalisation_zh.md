# 泛化检验：换成 AlphaGenome 2（规格，运行前冻结，2026-12-12）

**状态：已冻结。** 本文件与下列文件在同一个 commit 中提交：
- 打分脚本 `pilot/scripts/alphagenome2_score.py`；
- 分析入口 `pilot/scripts/v3_paper.py` 中的 `siraj_ag2` 和 `siraj_ag2_all`；
- 检验脚本 `paper/ag2_results.py`；
- 离线测试 `tests/test_ag2_pipeline.py`。

提交时还没有调用过 AlphaGenome 2 的 API，没有任何 AlphaGenome 2 预测。

冻结之后：
- 不再修改方法、参数、条件面板的规则、假设、界值或判定规则；
- 如果发现代码错误必须修正，修正内容和理由记在第 9 节，原判定照样报告。

第 3.2 节的条件面板要先由规则生成，再在打分前单独提交（`docs/internal/ag2_conditions.tsv`）。规则在本文件中，生成只用元数据。

## 1. 这次检验回答什么

AlphaGenome 2（客户端 2.0.0 于 2026-11-11 发布，本检验用 2.1.0）在本文的 AlphaGenome 预测之后发布。本文所有 AlphaGenome 结果都来自 AlphaGenome 1（`alphagenome.models.v1`，客户端 0.10.0，ALL_FOLDS）。

问题：**换成 AlphaGenome 2，冻结的方法 v3 一个参数都不改，Siraj 检验半的结论是否依然成立？**

- 方法 v3：`trackpilot.core.V3`，2026-12-10 冻结，见 `method_v3_zh.md` 第 7 节。
- 冻结之后软件包只改过两处，都不改变排序：
  - c83383e 把 V3 设为默认；
  - d918686 把预测换回标签尺度。

这次检验不回答"AlphaGenome 2 和 1 哪个更好"，两者的绝对水平只作描述性报告（第 6 节）。

## 2. 模型与打分

- **实现**：`alphagenome` 2.1.0，`alphagenome.models.v2.dna_client`，默认 checkpoint（ALL_FOLDS），人类。
- **序列与打分**：与 AlphaGenome 1 相同（`alphagenome_score.py`）。
  - 以 200 bp 元件为中心取 1 Mb 窗口（`SEQUENCE_LENGTH_1MB`）。
  - 对元件做 ISM：200 个位置 × 3 个替换 = 600 个 SNV。
  - 打分器用 `RECOMMENDED_VARIANT_SCORERS` 中的 CAGE、DNASE、ATAC，即 CenterMaskScorer，宽度 501，DIFF_LOG2_SUM。
  - 取 `raw_score`。不用 ChIP，不用 RNA-seq。
- **与 AlphaGenome 1 的差别**：AlphaGenome 2 每次请求只针对一个"条件"（组织或细胞类型，用复合本体 CURIE 表示），返回这个条件的轨道。每条轨道都带一个插补模式：
  - `observed`：该条件下有实测数据；
  - `imputed_supported`：插补，有支持；
  - `imputed_exploratory`：插补，探索性。

  因此候选轨道是一个条件面板（第 3.2 节）里各条件的轨道。为了区分不同条件下同名的轨道，轨道名前加了条件。
- **主分析的轨道集**：面板中 `imputation_mode == observed` 的轨道（版本名 `AG2`），对应 AlphaGenome 1 的实测轨道。
- **次要分析的轨道集**：面板中的全部轨道，包括插补轨道（版本名 `AG2_ALL`）。只报告，不参与判定。
- **检查**：脚本对每次调用检查三件事，不满足就报错：
  - 每个变异在每个打分器下的轨道集合相同；
  - 打分器与输出一一对应；
  - 变异数等于 3 × 区域宽度。

## 3. 数据与条件面板

### 3.1 数据

- Siraj 检验半的 63 个位点（`v3_split.tsv`），每个位点含 K562 和 HepG2 两个元件。
- 标签相对参考寡核苷酸（`siraj_ref`），与方法 v3 的主检验相同。
- 本检验不含 Kircher、神经元和小鼠数据，原因是 API 用量。以后要加，需另写规格。

### 3.2 条件面板（只用元数据，由 `alphagenome2_score.py select N` 生成）

1. **可用条件**：`supported_conditions()` 返回的人类条件中，CAGE、DNASE、ATAC 至少一种为 `observed` 的条件。
2. **匹配条件**：生物样本名（不分大小写）含 "K562" 或 "HepG2" 的全部可用条件。
   - 如果 K562 或 HepG2 没有可用条件，就停止，不打分，先报告。这时主问题已经变了。
3. **相关条件**：关键词与 Enformer 检验相同（`enformer_generalisation_zh.md` 第 3 节），在生物样本名中做子串匹配，并排除匹配条件。
   - HepG2：liver、hepatocyte、HuH-7；
   - K562：CD34、common myeloid progenitor、hematopoietic multipotent progenitor、HL-60、myelocyte、bone marrow。
   - 每个细胞系最多 6 个。超过时，从按条件字符串排序后的列表中用 `numpy.random.default_rng(0)` 抽取。
4. **其他条件**：从剩下的可用条件中（按条件字符串排序）用 `default_rng(1)` 抽取。个数为 max(8, N − 匹配数 − 相关数)。
5. **N 的确定**：由速度测试（`alphagenome2_score.py speed`）决定。
   - 测试用开发集的第一个位点（排序后），打两个条件：第一个 K562 条件，以及用 `default_rng(1)` 抽出的一个其他条件。
   - 设 t 为每个"位点 × 条件"的平均秒数。
   - N = min(48, max(16, ⌊24 h / (63 t)⌋))，即按一次只跑一个调用估算约 24 小时的 API 用量。
   - 速度测试只记录时间和轨道数，预测不用于任何分析，也不涉及检验位点。
6. 变异表（`pilot/data/ag2/siraj_ref_proxy_variants.tsv`）的 `related_biosamples` 列换成面板中相关条件的 AlphaGenome 2 生物样本名。匹配关键词（K562、HepG2）不变。
7. TrackPilot 的匹配轨道和相关轨道与 AlphaGenome 1 的定义一致（`match_tracks`）：
   - 匹配：生物样本名或轨道名含关键词；
   - 相关：生物样本名精确等于列表中的名字，并排除匹配轨道。

## 4. 冻结的方法与运行

和方法 v3 的检验完全相同，只换预测目录和版本名：

```
python pilot/scripts/v3_paper.py run siraj_ag2          # 主分析
python pilot/scripts/v3_paper.py run siraj_ag2_all      # 次要分析
python paper/ag2_results.py                             # -> results/ag2/
```

- 参数：V3 = 斜率先验 c = 1、标准差 0.5，asinh 变换，结构化残差 τ² = 0.05。
- 三种情形：
  - 有图谱（all）；
  - 仅相关（hide_exact）；
  - 无图谱（hide_matched）。
- 可测变异池为随机一半，seed [0, rep]，重复 0–19；k ∈ {1, 2, 3, 4, 6, 8, 12, 16}。
- 方法集为精简集，与 Enformer 和小鼠数据相同：default、best_track、pilot、random、topeffect。
- 单位为位点：两个细胞系、20 次重复取平均。

## 5. 假设与判定（主分析：observed 轨道，63 个位点）

前两条对应方法 v3 的 V2、V3，后两条对应 Enformer 检验的 G3、G4。"默认"是 v3 的无标签先验预测；有匹配轨道时，它就是匹配轨道的组合。

- **A1**（同 V2）：有图谱，k = 8，TrackPilot − 默认。
  - 单侧 95% bootstrap 下界 > −0.02；
  - 且差值 < −0.05 的位点比例的 Clopper–Pearson 单侧 95% 上界 ≤ 15%。
- **A2**（同 V3）：k = 2，三种情形中每种可用的情形都满足 TrackPilot − 默认的单侧 95% 下界 > −0.02。
- **A3**（同 G3）：无图谱，k = 8，TrackPilot − 默认的均值 ≥ 0.03，且单侧 Wilcoxon P < 0.05。
- **A4**（同 G4）：仅相关，k = 16，TrackPilot − 默认的均值 > 0，且单侧 Wilcoxon P < 0.05。
  - 如果面板中没有相关轨道，A4 记为不成立。
- Bootstrap 重抽 10,000 次，种子由行的键经 crc32 得到，与 `paper/v3_results.py` 相同。

**判定**：A1、A2 成立，且 A3 或 A4 成立，即判为"在 AlphaGenome 2 上成立"。否则如实报告哪一条没有成立，论文中不写"适用于 AlphaGenome 2"。

**次要分析**（全部轨道，含插补）：用同样的检验报告，不参与判定。

## 6. 描述性报告（不做检验）

`results/ag2/vs_ag1.tsv`：在同样 63 个位点、每种情形下，对比 AlphaGenome 1（`results/v3/by_unit.tsv`）与 AlphaGenome 2 的：
- 默认；
- TrackPilot k = 8；
- 事后最佳单轨；
- 增益。

另外报告每个元件的候选轨道数，以及面板中各插补模式的轨道数。

## 7. 局限（预先写明）

- **候选轨道集合不同**：AlphaGenome 2 的候选轨道来自 N 个条件，远少于 AlphaGenome 1 的约 1,000 条。两个模型的绝对水平因此不能直接比较，只作描述。
- **N 取决于 API 速度**：取值规则已经固定。
- **训练数据**：AlphaGenome 2 和 1 一样，用 ENCODE 等数据训练，K562 和 HepG2 都在训练数据中。这次检验只回答"换模型"的问题。
- **不做训练暴露检验**：AlphaGenome 2 只有一个交叉验证 checkpoint（FOLD_1，留出 Borzoi 第 3、4 折）。
- **插补轨道**：插补轨道是模型对没有实测数据的条件的预测，只放在次要分析中。
- **样本量**：只用 Siraj 检验半，63 个位点。

## 8. 运行步骤与 API key

- **key 的来源**：只从环境变量 `ALPHAGENOME_API_KEY`，或仓库外的文件 `~/.alphagenome_api_key`（可用 `ALPHAGENOME_API_KEY_FILE` 指定其他路径）读取。
  - 脚本不打印、不保存 key；
  - key 不进入仓库，也不写进日志。
- **步骤**（仓库根目录，Python ≥ 3.11 的 `.venv-ag2`）：
  1. `alphagenome2_score.py conditions`：取得可用条件表。检查 K562 和 HepG2 是否有可用条件（第 3.2 节第 2 点）。
  2. `alphagenome2_score.py speed`：速度测试，得到 N。
  3. `alphagenome2_score.py select N`：生成面板。提交 `docs/internal/ag2_conditions.tsv` 和速度记录，之后才打分。
  4. `alphagenome2_score.py run`：给 63 个位点逐个条件打分。可以断点续跑，每个"位点 × 条件"保存一个文件。
  5. 运行第 4 节的分析命令。
- **离线测试**：`tests/test_ag2_pipeline.py` 用模拟客户端在一个开发集位点上跑通第 1–4 步，并检查 TrackPilot 读入的矩阵、匹配轨道和相关轨道。测试不比较任何标签与预测。

## 9. 变更记录

（尚无）

## 10. 结果（2026-12-13）

**打分**：2026-12-12 22:02 开始，2026-12-13 11:06 结束，共 63 个位点 × 22 个条件 = 1,386 次调用。
- 3 次 DEADLINE_EXCEEDED，均重试成功；没有失败调用。
- 63 个位点全部组装成功。
- 每个位点有 176 条候选轨道，其中 observed 47 条：
  - HepG2 匹配 4 条，K562 匹配 5 条；
  - HepG2 相关 11 条，K562 相关 14 条；
  - 其他 13 条。
- 各位点的轨道集合相同（`results/ag2/tracks.tsv`）。

**分析**：按第 4 节的冻结命令运行：
- `v3_paper.py run siraj_ag2` 和 `run siraj_ag2_all`，各 126 个元件、63 个单位；
- 然后运行 `paper/ag2_results.py`。

运行前没有改任何代码，第 9 节变更记录为空。

**主分析**（observed 轨道，63 个位点，TrackPilot − 默认）：

| 检验 | 结果 | 判定 |
|---|---|---|
| A1 有图谱，k = 8 | +0.039，单侧下界 +0.027；变差超过 0.05 的位点 0/63，上界 4.6% | 成立 |
| A2 k = 2，有图谱 / 仅相关 / 无图谱 | +0.019 / +0.016 / +0.013，下界 +0.011 / +0.011 / +0.002 | 成立 |
| A3 无图谱，k = 8 | +0.043，P = 3.2e-7 | 成立 |
| A4 仅相关，k = 16 | +0.056，P = 6.1e-12 | 成立 |

**判定：A1–A4 全部成立。按第 5 节，结论"在 AlphaGenome 2 上成立"。**
- 判定表：`results/ag2/decision.txt`；
- 各 k 的明细：`results/ag2/summary.tsv`。

**主分析的其他结果**：
- k = 8 的 95% 区间：有图谱 0.025–0.055，仅相关 0.029–0.053，无图谱 0.027–0.062。
- k = 8 时三种情形都没有位点比默认差 0.05 以上。
- 每个 k、每种情形下均值都高于默认，最小的是无图谱、k = 1：+0.005（区间含 0）。

**次要分析**（全部 176 条轨道，含插补；不参与判定）：
- A1–A4 同样全部成立。
- k = 8 的增益为 +0.040 / +0.034 / +0.044，与主分析相差不超过 0.006。
- 无图谱、k = 1 时为 −0.006，k = 2 起为正。

**描述性对比**（同样 63 个位点，`results/ag2/vs_ag1.tsv`）：

| | 默认（有图谱 / 仅相关 / 无图谱） | TrackPilot k = 8 | 事后最佳单轨 | k = 8 增益 |
|---|---|---|---|---|
| AlphaGenome 1（约 1,018 条） | 0.464 / 0.402 / 0.376 | 0.495 / 0.451 / 0.450 | 0.540 / 0.527 / 0.524 | 0.031 / 0.049 / 0.074 |
| AlphaGenome 2 observed（47 条） | 0.460 / 0.405 / 0.374 | 0.499 / 0.445 / 0.417 | 0.533 / 0.493 / 0.468 | 0.039 / 0.040 / 0.043 |
| AlphaGenome 2 全部（176 条） | 0.457 / 0.416 / 0.381 | 0.498 / 0.450 / 0.424 | 0.540 / 0.508 / 0.484 | 0.040 / 0.034 / 0.044 |

- 两个模型的默认几乎一样。
- 没有匹配轨道时，AlphaGenome 2 的增益较小，事后最佳单轨也较低。这与面板只有 47 条轨道一致（第 7 节），不作检验。

**论文**：2026-12-13 写入 `paper/main.tex`：
- 摘要；
- 引言；
- 方法："预测"和"留出数据与检验"；
- 结果 §3.6 末段；
- 讨论和局限。

同日又改写为：
- Table 1 加入 AlphaGenome 2 的三行；
- 结果 §3.6 以 AlphaGenome 2 开头；
- 讨论加了一段“更新的模型并不能省去这一步”；
- Data availability 提到条件面板。

补充材料新增第 S3 节（当时为 Table S8–S11；2026-12-13 第 S2 节加入补跑的 Table S8–S13 后，为 Table S14–S17），包括条件面板、A1–A4、与 AlphaGenome 的对比、各 k 的准确度。这些表由 `paper/make_supplement.py` 从 `results/ag2/` 生成，CI 检查它们与已提交的结果一致。
