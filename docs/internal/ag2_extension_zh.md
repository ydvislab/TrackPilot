# 对齐检验：AlphaGenome 2 用于 Kircher、神经元和小鼠细胞（规格，2026-12-14）

**状态：已批准（2026-12-14），冻结。** 本文件与下列文件在同一个 commit 中提交：
- 打分脚本 `pilot/scripts/alphagenome2_extend.py`（新文件；Siraj 的 `alphagenome2_score.py` 已冻结，不改，只导入它的函数）；
- 分析入口 `pilot/scripts/v3_paper.py` 中的 `kircher_ag2`、`mouse_ag2`、`neuron_ag2` 及其 `_all` 版本；
- 检验脚本 `paper/ag2_extension_results.py`（第 6 节的 B1 和第 7 节的描述性表；Siraj 的 `paper/ag2_results.py` 不改）；
- 离线测试 `tests/test_ag2_extend.py`（模拟客户端：面板规则、无匹配时停止、ISM、逐变异打分及其与 ISM 的核对、可续跑）。

冻结前不对这三个数据集调用 AlphaGenome 2 的 API，没有任何预测。冻结后的规则与 `ag2_generalisation_zh.md` 相同：不再修改方法、参数、面板规则、假设、界值或判定；必须修正的代码错误记在第 10 节，原判定照样报告。

## 1. 目的

论文中三个模型的覆盖范围不一致：AlphaGenome 1 有四个数据集，Enformer 有四个数据集（Siraj 只有 20 个检验位点，另见 `enformer_siraj63_zh.md`），AlphaGenome 2 只有 Siraj。本检验把 AlphaGenome 2 补到另外三个数据集，**用与 AlphaGenome 1 和 Enformer 完全相同的检验单元**，使三个模型在四个数据集上都有结果。

- 方法 v3 一个参数都不改。
- 已有的 Siraj 检验（A1–A4）及其判定不变，不重做。
- 本检验在 Siraj 的 AlphaGenome 2 结果已知之后决定。它回答的是"其他数据集上是否一致"，不改变 Siraj 的结论。

## 2. 模型与打分

与 `ag2_generalisation_zh.md` 第 2 节相同：`alphagenome` 2.1.0，`alphagenome.models.v2.dna_client`，默认 checkpoint，人类，1 Mb 窗口；CAGE、DNASE、ATAC 的推荐打分器（CenterMaskScorer，宽度 501，DIFF_LOG2_SUM），取 `raw_score`。主分析用面板中 `observed` 的轨道（版本名 `AG2`），次要分析用全部轨道（`AG2_ALL`）。轨道名前加条件。

打分方式按数据的测量设计：
- **Kircher 和小鼠细胞**：饱和诱变，与 Siraj 一样用 ISM 覆盖整个区域。区域为该区域实测 SNV 的最小到最大位置；同一区域的实验只打分一次。ISM 变异数：Kircher 14,184（实测不重复 SNV 14,175），小鼠细胞 8,562（8,519）。
- **神经元**：实测变异是分散的（80 个检验区域，11,016 个 SNV，位于 10,975 个位置）；用 ISM 覆盖这些区域需 103,563 个变异，约为实测的 9 倍。因此**逐个变异打分**（`score_variants`），只打实测的 SNV。窗口与 ISM 相同：以区域（实测位置的最小到最大）为中心的 1 Mb，同一区域的变异共用一个窗口。打分器相同，所以得分的定义与 ISM 相同。
- **检查**（不满足就报错）：每个变异在每个打分器下的轨道集合相同；打分器与输出一一对应；ISM 的变异数等于 3 × 区域宽度，逐变异打分的结果数等于请求数。

## 3. 数据

检验单元取自 `docs/internal/v3_split.tsv`，与 AlphaGenome 1 和 Enformer 相同；标签和变异表也相同。

- **Kircher**：17 个检验实验，11 个区域（分析单位为区域，实验先取平均），人类细胞；`pilot/data/variants_grch38.tsv`。
- **小鼠细胞**：6 个实验，5 个区域（RET、UC88、TCF7L2、ZFAND3、ZRSh-13 与 ZRSh-13h2）。与 AlphaGenome 1 相同，打分用人类序列和人类代理条件；`pilot/data/kircher_mouse/proxy_variants_alphagenome.tsv`。
- **神经元**：80 个检验区域；`pilot/data/kosicki/proxy_variants_alphagenome.tsv`。

## 4. 条件面板（每个数据集一个，只用元数据，由 `alphagenome2_extend.py select D` 生成）

1. **可用条件**：与 Siraj 相同，CAGE、DNASE、ATAC 至少一种为 `observed` 的人类条件（2,799 个中 635 个），按条件字符串排序。
2. **匹配条件**：生物样本名或条件字符串（不分大小写）含该实验关键词的全部可用条件。关键词就是 AlphaGenome 1 变异表中的关键词（补充表 S18）：
   - Kircher：HeLa；K562（HEL 92.1.7 的代理）；melanocyte、SK-MEL（SK-MEL-28 的代理）；HepG2；HEK293；LNCaP；SK-N-SH、astrocyte（胶质母细胞瘤的代理）。
   - 小鼠细胞：BE2C、SK-N-DZ、SK-N-SH（Neuro-2a）；islet precursor cell、progenitor cell of endocrine pancreas（MIN6）；fibroblast（NIH/3T3）。
   - 神经元：CL:0000540、glutamatergic neuron、motor neuron。
   - 每个实验的关键词组最多 6 个条件，超过时用 `numpy.random.default_rng(0)` 抽取（按元数据计数，只影响 NIH/3T3 的 25 个 fibroblast 条件）。
   - 如果某个实验没有任何匹配条件，就停止，不打分，先报告。
3. **相关条件**（只有神经元；Kircher 和小鼠细胞与 AlphaGenome 1 一样没有相关列表）：AlphaGenome 1 神经元相关列表中的 17 个名字（补充表 S18）在 AlphaGenome 2 生物样本名中做子串匹配，排除匹配条件；最多 6 个，用 `default_rng(0)` 抽取。
4. **其他条件**：从剩下的可用条件中用 `default_rng(1)` 抽取，个数为 max(8, N − 匹配数 − 相关数)。
5. **N = 20**，与 Siraj 面板由速度规则得到的 N 相同，使各数据集的面板大小可比。按元数据预计：Kircher 约 25 个条件（约 17 个匹配 + 8 个其他），小鼠细胞约 20 个，神经元 20 个（3 + 6 + 11）。
6. 面板写入 `docs/internal/ag2_conditions_{kircher,mouse,neuron}.tsv`，**在打分前单独提交**。神经元变异表复制到 `pilot/data/ag2/neuron_proxy_variants.tsv`，其中 `related_biosamples` 列换成面板中相关条件的 AlphaGenome 2 生物样本名；匹配关键词不变。一个条件若命中某个关键词或相关名字但没有被抽中，就不再作为其他条件。
7. TrackPilot 的匹配轨道和相关轨道定义不变（`match_tracks`）。

## 5. 冻结的方法与运行

与 `ag2_generalisation_zh.md` 第 4 节相同，只换数据集：
- 参数 V3；可测变异池为随机一半，seed [0, rep]，重复 0–19；k ∈ {1, 2, 3, 4, 6, 8, 12, 16}。
- 情形与 AlphaGenome 1 相同：Kircher 和小鼠细胞为有图谱、无图谱；神经元为有图谱、仅相关、无图谱。
- 方法集为精简集：default、best_track、pilot、random、topeffect（与 Enformer 和 Siraj 的 AlphaGenome 2 相同）。

## 6. 检验与判定

与 AlphaGenome 1 对齐：在这三个数据集上，方法 v3 的留出检验只有神经元的 V4，Kircher 和小鼠细胞只作描述。因此：

- **B1**（同 V4）：神经元，无图谱，k = 8，TrackPilot − 默认，80 个区域上的单侧 95% bootstrap 下界 > −0.02。主分析（observed 轨道）。
- Bootstrap 重抽 10,000 次，种子由行的键经 crc32 得到，与 `paper/v3_results.py` 相同。
- B1 成立时，论文写"V4 在 AlphaGenome 2 上也成立"；不成立时如实报告。
- 次要分析（全部轨道）用同样的检验报告，不参与判定。
- Kircher 和小鼠细胞：只报告描述性结果，不做检验。

## 7. 描述性报告（不做检验）

- 每个数据集、每种情形：默认、TrackPilot（k = 8）、事后最佳单轨、增益，与同一批单元上的 AlphaGenome 1 和 Enformer 并列（三个模型一张表）。
- 准确度随 k 的变化（与补充表 S17 同格式）。
- 每个数据集面板中各插补模式的轨道数。

## 8. 速度测试与 API 用量

- **冻结后、打分前**，Kircher 和神经元各在开发集的第一个区域（排序后）上打两个条件（面板中排序后的第一个匹配条件，和用 `default_rng(1)` 从面板外的可用条件中抽出的一个），记录时间和轨道数。预测不用于任何分析，不涉及检验单元。小鼠细胞没有开发单元，打分方式与 Kircher 相同，按 Kircher 的速度估计。
- 神经元的速度测试同时检查一致性：在同一开发区域从第一个实测位置起的 10 个位置（ISM，30 个变异）上，逐变异打分与 ISM 的 `raw_score` 之差的最大绝对值应 < 1e-3。不满足就停止并报告。
- 按 Siraj 实际运行的速度（每个"变异 × 条件"约 0.057 秒，5 个并行）估计：Kircher 约 5.6 小时，小鼠细胞约 2.7 小时，神经元若逐变异速度与 ISM 相当约 3.5 小时，合计约 12 小时。
- 如果速度测试估计的总时间超过 36 小时，停止并报告，不改面板规则。

## 9. 局限（预先写明）

- **面板按数据集分别选**：每个数据集约 20–25 个条件，远少于 AlphaGenome 1 的约 1,000 条轨道；模型之间的绝对水平只作描述。
- **事后决定**：本检验在 Siraj 的 AlphaGenome 2 结果已知后决定，但三个数据集的 AlphaGenome 2 预测在冻结前都不存在。
- **小鼠细胞**：人类序列和人类代理条件，与 AlphaGenome 1 相同。
- **神经元的打分方式**：逐变异而不是 ISM；得分定义相同，并在速度测试中核对。
- **样本量**：Kircher 11 个区域、小鼠细胞 5 个区域，只作描述。
- **不做训练暴露检验**：与 Siraj 的 AlphaGenome 2 检验相同。

## 10. 冻结后的修正

冻结（31eb126）和面板提交（0929538）之后，代码没有修改。以下是速度测试、一项未通过的检查及其处理，以及运行中断的记录。

**速度测试（2026-12-14）**
- Kircher：开发区域 BCL11A（1,800 个 ISM 变异），条件 EFO:0001182（HEK293，第一个匹配条件）211 秒，UBERON:0000178_CL:0000907（面板外）223 秒，平均每个"变异 × 条件"0.120 秒。检验集 354,600 个"变异 × 条件"，`--parallel 2` 约 5.9 小时。
- 小鼠细胞：没有开发单元，按 Kircher 的速度估计：8,562 × 20 个"变异 × 条件"，约 2.9 小时。
- 神经元：开发区域 KOSR004（72 个实测 SNV），条件 CL:0000100（motor neuron）20 秒，UBERON:0000178_CL:0000907 19 秒，平均 0.267 秒。检验集 220,320 个"变异 × 条件"，约 8.2 小时。
- 三个数据集合计约 17 小时，低于第 8 节的 36 小时上限。

**神经元一致性检查未通过**
- 在 KOSR004 的 52,662,897–52,662,906 共 10 个位置（30 个变异 × 8 条轨道 = 240 个得分，条件 CL:0000100）上，逐变异打分与 ISM 的 `raw_score` 最大绝对差为 0.00247，超过第 8 节的 1e-3。按规格停止神经元打分，报告作者。Kircher 和小鼠细胞用 ISM，不受影响，照常运行。
- 诊断（不属于冻结流程，脚本未提交，结果在本地 `pilot/results/ag2_speed/neuron_check_detail.*`）：在同样的 240 个得分上，ISM 重复两次差为 0，逐变异重复两次差为 0，两种方式各自完全确定。两者之间平均绝对差 0.000695，Pearson r = 0.99994，Spearman ρ = 0.99969；逐轨道 Spearman 0.998–0.9996，Pearson ≥ 0.9988。各轨道得分的标准差为 0.014–0.10，差值不是固定偏移（逐轨道差值的标准差 0.0005–0.0010）。即两种请求方式之间有很小的系统性数值差，界值 1e-3 是在不知道这一差别时定的。
- 可选做法：（a）按冻结的第 2 节继续逐变异打分，约 8 小时；（b）改用 ISM，神经元约 103,563 × 20 个"变异 × 条件"，约 35 小时，加上另两个数据集超过 36 小时上限，并且改变了第 2 节的打分方式。
- **决定（作者，2026-12-14）：采用（a），按冻结规格逐变异打分。** 理由：每个神经元变异的打分方式相同，TrackPilot 的比较都在同一模型、同一数据集之内，两种方式的微小差别不进入任何比较；Enformer 在神经元上也是逐变异打分。B1 及其界值不变。论文中如实报告检查结果（逐轨道 Spearman ≥ 0.998）。

**面板的一处说明**：相关条件按子串匹配（第 4 节第 3 条），名字 "brain" 因此匹配到 "smooth muscle cell of the brain vasculature" 和 "brain pericyte"，二者进入神经元面板的相关条件。按冻结规则保留，作为局限报告。

**运行中断**：Kircher 的打分中断过两次（13:10 Windows 快速启动关机注销了会话；13:28 为修复显卡驱动重启），都从已保存的分段文件续跑。分段文件先写临时文件再改名，中断不会留下不完整的结果。
