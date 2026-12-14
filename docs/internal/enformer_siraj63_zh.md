# Enformer 补齐 63 个 Siraj 检验位点（2026-12-14）

## 1. 为什么

第一次 Enformer 分析（`enformer_generalisation_zh.md`）因为算力只随机抽了 125 个 Siraj 位点中的 40 个（Mac MPS 上约 2.4 秒/序列，40 个位点约 16 小时），其中 20 个落在检验半。论文因此在 Siraj 上只能用 20 个位点报告 Enformer，而 AlphaGenome 和 AlphaGenome 2 用的是全部 63 个。

这里补打其余 43 个检验位点（25,800 个 SNV），使三个模型在 Siraj 上用同一批 63 个位点。这是描述性分析的扩展，不新增检验；G1–G4（40 个位点上的预注册检验）及其判定不变。

## 2. 方法（与第一次分析相同）

- 模型、权重、打分方式不变：`enformer_score.py`（未改动），`enformer-pytorch` 0.8.12，`EleutherAI/enformer-official-rough`，human head，CAGE、DNase、ATAC 轨道，501 bp 内 128 bp bin 的 log2(1 + 和) 之差。
- 变异表：`pilot/data/enformer/siraj63_ref_proxy_variants.tsv`，由 `enformer_siraj63.py table` 按第一次的规则生成（Siraj 变异表，相关生物样本换成 `related_biosamples.tsv` 中 Enformer 的名字）。在两次共有的 20 个位点上，生成的表与第一次的表逐行相同（脚本中有断言）。
- 分析：`v3_paper.py` 中 `siraj_enf` 的单位集从 `siraj40` 改为全部 63 个检验位点，变异表换成上面的表；方法集仍为精简集。

## 3. 设备与核对

第一次分析在 Mac 上运行（MPS，批量 1；CPU 与 MPS 最大差 0.005）。在同一台 Mac 上用 MPS、批量 1 运行时，设备与第一次相同，不需要核对。在其他机器上运行时，设备不同，打分前先核对（`enformer_siraj63.py check`）：
- 取第一个已打分的检验位点，用本机设备重打前 64 个变异，与 Mac 的结果比较：最大绝对差 ≤ 0.01。
- 批量 > 1 时，与批量 1 的最大绝对差 ≤ 1e-3（MPS 上批量 > 1 曾给出错误结果）。
- 不满足就不运行。核对结果记在第 4 节。

## 4. 记录

- 2026-12-14，Windows 工作站 CPU（i9-14900K，torch 2.11.0+cu128，批量 1，`--limit 64`）：与 Mac 结果最大绝对差 6.03e-5，r = 1.00000000，核对通过。CPU 约 8.7 秒/序列，补齐需两天以上，所以不在 CPU 上运行。
- 本机的 RTX 5070 Ti 因驱动问题暂不可用（设备管理器代码 31）。
- （正式运行的设备、批量、耗时，运行后填写。）
