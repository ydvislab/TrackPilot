"""Validate paired raw timing records and generate the accuracy/cost table.

python paper/efficiency_table.py results/efficiency/siraj_k8
Only run.json, timings.tsv and the published v3 tables are needed to rebuild.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
NAMES = {"oneround": "分歧，一次选完", "pilot": "分歧，逐次",
         "eig": "EIG 100，逐次", "eig300": "EIG 300，逐次"}
SCENARIOS = {"all": "有图谱", "hide_exact": "仅相关", "hide_matched": "无图谱"}
STAGES = {"read": "读表与矩阵转换", "prepare": "预处理与模型初始化", "select": "选点",
          "predict": "拟合与后验预测", "report": "权重表和 HTML 报告"}
PAIR = ["unit", "cell", "scenario", "repeat"]


def validate(d, config):
    grid = pd.MultiIndex.from_product([config["loci"], ["HEPG2", "K562"], SCENARIOS,
                                       range(config["repeats"]), NAMES], names=PAIR + ["method"])
    actual = pd.MultiIndex.from_frame(d[PAIR + ["method"]])
    if not actual.is_unique or len(grid) != len(actual) or len(grid.difference(actual)):
        raise ValueError("Missing, unexpected or duplicated runs")
    if (not d.k.eq(config["k"]).all() or (d.pool_size < d.k).any()
            or not d.rounds.eq(np.where(d.method.eq("oneround"), 1, d.k)).all()):
        raise ValueError("Measurement budget or number of rounds changed")
    if d.pool_hash.isna().any() or (d.groupby(PAIR)[["pool_hash", "variants", "tracks", "pool_size"]]
                                    .nunique() != 1).any().any():
        raise ValueError("Mismatched pools or track sets")
    if not d[["default", "rho"]].abs().le(1).all().all():
        raise ValueError("Invalid held-out accuracy")
    bounds = d.groupby(PAIR)["default"].agg(["min", "max"])
    if (bounds["max"] - bounds["min"]).abs().max() > 1e-9:
        raise ValueError("Unpaired defaults")
    for stage in STAGES:
        cols = [stage + x for x in ("_ms", "_peak_mib", "_samples", "_start_mib")]
        if not np.isfinite(d[cols]).all().all() or not d[cols].gt(0).all().all():
            raise ValueError("Invalid timing or memory record")
        if stage in ("read", "prepare"):
            key = ["unit", "method"] + (["cell", "scenario"] if stage == "prepare" else [])
            if d.groupby(key)[cols].nunique().gt(1).any().any():
                raise ValueError("Inconsistent shared setup record")


def stats(series, prefix):
    vals = series.quantile([0.25, 0.50, 0.75])
    return {prefix + suffix: v for suffix, v in zip(("_q1", "_median", "_q3"), vals)}


def main_stats(d, full):
    """Never substitute timing-subsample accuracy for the 63-locus estimates."""
    k = int(d.k.iloc[0])
    ref = full[(full.dataset == "siraj") & (full.k == k)].set_index(["scenario", "method"])
    rows, stages = [], []
    for method in NAMES:
        sub = d[d.method == method]
        for stage in STAGES:
            t = sub
            if stage == "read":
                t = sub.drop_duplicates(["unit"])
            if stage == "prepare":
                t = sub.drop_duplicates(["unit", "cell", "scenario"])
            stages.append(dict(method=method, stage=stage, n=len(t),
                               **stats(t[stage + "_ms"], "ms"),
                               **stats(t[stage + "_peak_mib"], "rss_mib"),
                               max_rss_mib=t[stage + "_peak_mib"].max(),
                               median_samples=t[stage + "_samples"].median()))
    for scenario in SCENARIOS:
        sub = d[d.scenario == scenario]
        pairs = sub.pivot(index=PAIR, columns="method", values="select_ms")
        for method in NAMES:
            t = sub[sub.method == method]
            acc = ref.loc[(scenario, method)]
            if acc.units != 63:
                raise ValueError("Expected the 63-locus Siraj reference")
            per_unit = t.groupby("unit")[["rho", "default"]].mean()
            times = t[[s + "_ms" for s in STAGES]].sum(axis=1)
            rows.append(dict(scenario=scenario, method=method, k=k, rounds=t.rounds.iloc[0],
                             units=int(acc.units), default=acc.default, rho=acc.rho, delta=acc.vs_default,
                             delta_lo=acc.vs_default_lo, delta_hi=acc.vs_default_hi, losses=int(acc.harm005),
                             timed_loci=len(per_unit), timed_panels=len(t),
                             timed_rho=per_unit.rho.mean(), timed_default=per_unit.default.mean(),
                             timed_losses=int(((per_unit.rho - per_unit.default) < -0.05).sum()),
                             **stats(t.select_ms, "select_ms"), **stats(times, "stage_sum_ms"),
                             **stats(pairs[method] / pairs["pilot"], "selection_time_ratio")))
    return pd.DataFrame(rows), pd.DataFrame(stages)


def display(r, name):
    return (f"{r[name + '_median']:.1f} "
            f"({r[name + '_q1']:.1f}–{r[name + '_q3']:.1f})")


def render(d, cfg, acc, stages):
    n, k, r = len(cfg["loci"]), cfg["k"], cfg["repeats"]
    lines = [
        "# TrackPilot 测量效率与计算开销",
        "",
        f"Siraj · AlphaGenome · 每个位点每种细胞测 {k} 个变异 · 预计算矩阵 · 单线程数值计算",
        "",
        "## 准确性和开销",
        "",
        f"**准确性**采用全部 63 个测试位点、2 种细胞、20 次划分的[既有结果](../../v3/summary.tsv)。"
        f"**计时**固定抽取 {n} 个测试位点，2 种细胞，{r} 次划分，每个场景每种方法 {n*2*r} 个面板。"
        "同一划分共用候选池与评估集。括号为第 25 和第 75 百分位数，中心为中位数。",
        "",
        "| 场景 | 选点 | 轮次 | 基线 ρ | 适配后 ρ | Δρ | 明显下降 | 选点 ms | 五阶段合计 ms |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, v in acc.iterrows():
        lines.append(f"| {SCENARIOS[v.scenario]} | {NAMES[v.method]} | {v.rounds} | "
                     f"{v.default:.3f} | {v.rho:.3f} | {v.delta:+.3f} | {v.losses}/63 | "
                     f"{display(v, 'select_ms')} | {display(v, 'stage_sum_ms')} |")
    lines += ["", "明显下降指位点内跨重复、跨细胞平均后的 Δρ < −0.05。ρ 为留出变异带符号效应的 Spearman 相关。"
              "Δρ 用未舍入值计算。一次选完指一次测量整组变异，逐次指每测一个就更新。"
              "EIG 采用论文原有逐次实现，按当前后验质量取前 100 或 300 个假设，积分网格为 96 点。"
              "选点后各方法均对全部可用候选假设做相同的后验推断。",
              "", "## 同一划分内的配对计时", ""]
    pivot = d.pivot(index=PAIR, columns="method", values="select_ms")
    for m in ("eig", "eig300"):
        ratio = pivot[m] / pivot.pilot
        diff = acc[acc.method == "pilot"].delta.to_numpy() - acc[acc.method == m].delta.to_numpy()
        lines.append(f"- {NAMES[m]}的选点耗时为逐次分歧选点的 {ratio.median():.1f} 倍"
                     f"（四分位范围 {ratio.quantile(.25):.1f}–{ratio.quantile(.75):.1f} 倍，"
                     f"{len(ratio)} 对面板）。全部 63 个位点上，两种方法在三个场景的平均 ρ 最大绝对差为 "
                     f"{np.abs(diff).max():.4f}。")
    lines += ["", "这里比较具体实现的选点时间。读表、预处理及报告都需要时间，不能把这个倍数用于整条流程。"
              "没有做准确性等效检验。", "", "## 分阶段耗时和内存", "",
              "| 方法 | 阶段 | 独立计时次数 | 耗时 ms | 采样峰值 RSS 中位数 MiB | 最高采样 RSS MiB |",
              "|---|---|---:|---:|---:|---:|"]
    for _, v in stages.iterrows():
        lines.append(f"| {NAMES[v.method]} | {STAGES[v.stage]} | {v.n} | {display(v, 'ms')} | "
                     f"{v.rss_mib_median:.1f} | {v.max_rss_mib:.1f} |")
    lines += ["", "## 复现与解释", "",
              f"- 设备为 {cfg['cpu']}，{cfg['os']}，Python {cfg['python']}，NumPy {cfg['numpy']}，"
              f"SciPy {cfg['scipy']}，pandas {cfg['pandas']}。BLAS 和 OpenMP 线程数为 1。"
              f"按种子 {cfg['seed']} 从排序后的位点清单无放回抽样，每个位点随机化方法顺序，串行运行。",
              f"- 每个方法与位点组合启用独立进程。矩阵含 {d.variants.min()}–{d.variants.max()} 个变异，"
              f"掩蔽前 {d.input_tracks.iloc[0]} 条轨道。每次从压缩长表读取并转为矩阵，每个细胞和场景初始化一次。"
              f"复用论文的随机种子 [0, repeat]，repeat 取 0 至 {r-1}。"
              "五阶段合计为每个面板分摊一次完整读表和一次初始化后加上选点、拟合预测及报告的耗时。"
              "共享的读表和初始化记录在阶段表中先去重。",
              "- 计时包括后验权重表构建和本地 HTML 写入，排除进程启动、上游模型推理、网络、等待实验、"
              "验证集评分、可选置换检查及额外命令行文件输出。合计为单次载入的阶段之和，不能代表两个独立 CLI 进程的墙钟时间。",
              "- 内存为整个进程的常驻集，含解释器、依赖及已加载数据。每个阶段记录起止点并请求每 1 ms 采样，"
              "实际间隔受调度影响，短阶段可能只有起止点，可能漏掉瞬时峰值。不同阶段的数值不可相加。",
              "- [运行配置](run.json) · [逐面板记录](timings.tsv) · [汇总与计时子集准确性](comparison.tsv) · "
              "[分阶段明细](stages.tsv) · [计时脚本](../../../paper/benchmark_efficiency.py) · "
              "[制表脚本](../../../paper/efficiency_table.py)",
              "", "在仓库根目录执行以下命令。计时需要本地已有的 Siraj 标签和预测矩阵，重建汇总可以直接使用保存的记录。",
              "", "~~~powershell",
              f"python paper/benchmark_efficiency.py --loci {n} --repeats {r} -k {k} --out pilot/results/efficiency_new",
              "python paper/efficiency_table.py pilot/results/efficiency_new",
              "python paper/efficiency_table.py results/efficiency/siraj_k8", "~~~", ""]
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    path = p.parse_args().directory
    config = json.loads((path / "run.json").read_text(encoding="utf8"))
    d = pd.read_csv(path / "timings.tsv", sep="\t", dtype={"pool_hash": str})
    validate(d, config)
    acc, stages = main_stats(d, pd.read_csv(ROOT / "results/v3/summary.tsv", sep="\t"))
    acc.to_csv(path / "comparison.tsv", index=False, sep="\t", float_format="%.8g")
    stages.to_csv(path / "stages.tsv", index=False, sep="\t", float_format="%.8g")
    out = path / "README.md"
    out.write_text(render(d, config, acc, stages), encoding="utf8")
    print(out)


if __name__ == "__main__":
    main()
