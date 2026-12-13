"""Chinese versions of the two main-text tables for the Chinese translation (paper/main_zh.tex).

Run from the repository root after paper/make_supplement.py:
    python paper/make_tables_zh.py
Reads paper/table1.tex and paper/table2.tex and writes paper/table1_zh.tex and paper/table2_zh.tex with the labels
translated; the numbers are copied unchanged.
"""
import re

T1 = [
    (r"\tp{} $-$ default, $k$ measured", r"\tp{} $-$ 默认预测（测量 $k$ 个）"),
    (r"95\% interval", r"95\% 区间"), ("& better &", "& 改善 &"), ("large losses", "大幅损失"),
    ("Data & Scenario & $\\rho$", "数据 & 情景 & $\\rho$"), (" & & Default & ", " & & 默认 & "),
    ("Siraj, 63 loci", "Siraj，63 个位点"), ("Siraj, one round", "Siraj，单轮"),
    ("Kircher, 11 regions", "Kircher，11 个区域"), ("Neurons, 80 regions", "神经元，80 个区域"),
    ("AlphaGenome 2: Siraj, 63 loci", "AlphaGenome 2：Siraj，63 个位点"),
    ("& profiled &", "& 有图谱 &"), ("& related-only &", "& 仅相关细胞 &"), ("& unprofiled &", "& 无图谱 &"),
    (" to ", " 到 "),
]
T2 = [
    (r"\tp{} minus & profiled, $k=8$ & related-only, $k=8$ & unprofiled, $k=8$ & unprofiled, $k=2$",
     r"\tp{} 减去 & 有图谱，$k=8$ & 仅相关细胞，$k=8$ & 无图谱，$k=8$ & 无图谱，$k=2$"),
    ("Other panels, same inference", "其他面板，相同推断"), ("Active model selection, own panel", "主动模型选择，自选面板"),
    ("Few-label regression, same panel", "少标签回归，相同面板"), ("Ablations, own panel", "消融，自选面板"),
    ("random panel", "随机面板"), ("largest predicted effects", "预测效应最大"),
    ("expected information gain", "期望信息增益"), ("CODA style, single track", "CODA 式，单条轨道"),
    ("CODA style, posterior average", "CODA 式，后验平均"), ("ridge over all tracks", "全部轨道上的岭回归"),
    ("LASSO over all tracks", "全部轨道上的 LASSO"), ("ridge on residuals of the default", "默认预测残差上的岭回归"),
    ("default re-fitted", "重新拟合的默认预测"), ("base model", "基础模型"),
    ("base single-track slope prior", "基础模型的单轨道斜率先验"), ("without the transform", "去掉变换"),
    ("without the shared residual", "去掉共享残差"), ("uniform prior over tracks", "轨道上的均匀先验"),
    (r"\tp{} (mean $\rho$)", r"\tp{}（平均 $\rho$）"),
    ("Best single track, evaluation labels (reference)", "最佳单条轨道，评估标签选出（参照）"),
]


def translate(src, dst, pairs):
    s = open(src, encoding="utf8").read()
    for a, b in pairs:
        s = s.replace(a, b)
    left = re.findall(r"[A-Za-z]{4,}", re.sub(r"\\[A-Za-z]+|\{[^{}]*\}", "", s))
    unknown = sorted(w for w in set(left) - {"Siraj", "Kircher", "AlphaGenome", "CODA", "LASSO", "TrackPilot"}
                     if not re.fullmatch(r"[lrc]+", w))
    if unknown:
        print(f"{dst}: untranslated words {unknown}")
    open(dst, "w", encoding="utf8").write(s)


if __name__ == "__main__":
    translate("paper/table1.tex", "paper/table1_zh.tex", T1)
    translate("paper/table2.tex", "paper/table2_zh.tex", T2)
    print("wrote paper/table1_zh.tex, paper/table2_zh.tex")
