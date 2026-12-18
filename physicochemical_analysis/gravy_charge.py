# -*- coding: utf-8 -*-
"""
Figure 6: HC5五个构象类别的CDR3疏水性(GRAVY)和电荷密度对比

方法：
    GRAVY: Kyte-Doolittle疏水指数的逐残基平均值，本身已经是
           length-normalized(除以了长度)，不需要额外归一化。
    charge per residue: 净电荷(pH 7.0) / CDR3长度，
           显式做长度归一化，避免长CDR3因为残基数多而净电荷
           绝对值天然偏大这个混杂因素。

输出：
    figure6_physicochem/
        6_physicochem_by_cluster.csv     每个结构的GRAVY和charge_per_residue
        6_physicochem_summary.csv        每个cluster的均值/中位数汇总
        6_physicochem_anova.csv          ANOVA/KW/eta_sq统计表
        fig_6_gravy_charge_boxplots.png  箱线图
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scipy.stats as stats
from statsmodels.stats.multitest import multipletests
from Bio.SeqUtils.ProtParam import ProteinAnalysis

CSV_PATH = "geometry_features_v8c_with_clusters.csv"
OUT_DIR = "./figure6_physicochem"
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(CSV_PATH)
if "CDR3" not in df.columns:
    raise ValueError(f"CSV里没有CDR3序列列，当前列名: {list(df.columns)}")
if "HC5" not in df.columns:
    raise ValueError("CSV里没有HC5列")

# ============================================================
# 1. 计算GRAVY和charge per residue
# ============================================================
def compute_physicochem(seq):
    seq = str(seq).strip().upper()
    if not seq or any(aa not in "ACDEFGHIKLMNPQRSTVWY" for aa in seq):
        return np.nan, np.nan
    pa = ProteinAnalysis(seq)
    gravy = pa.gravy()
    net_charge = pa.charge_at_pH(7.0)
    charge_per_residue = net_charge / len(seq)
    return gravy, charge_per_residue

results = df["CDR3"].apply(compute_physicochem)
df["GRAVY"] = [r[0] for r in results]
df["charge_per_residue"] = [r[1] for r in results]

out_cols = ["ID", "HC5", "CDR3", "GRAVY", "charge_per_residue"]
out_cols = [c for c in out_cols if c in df.columns]
df[out_cols].to_csv(os.path.join(OUT_DIR, "6_physicochem_by_cluster.csv"), index=False)

n_valid = df["GRAVY"].notna().sum()
print(f"成功计算理化性质的结构数: {n_valid} / {len(df)}")

# ============================================================
# 2. 按cluster汇总
# ============================================================
clusters = sorted(df["HC5"].dropna().unique())
summary_records = []
for feat in ["GRAVY", "charge_per_residue"]:
    for c in clusters:
        vals = df[df["HC5"] == c][feat].dropna()
        summary_records.append({
            "Feature": feat, "Cluster": c, "n": len(vals),
            "mean": vals.mean(), "median": vals.median(), "std": vals.std()
        })
summary_df = pd.DataFrame(summary_records)
summary_df.to_csv(os.path.join(OUT_DIR, "6_physicochem_summary.csv"), index=False)
print("\n=== 按cluster汇总 ===")
print(summary_df.to_string(index=False))

# ============================================================
# 3. ANOVA + Kruskal-Wallis + eta_sq
# ============================================================
anova_records = []
for feat in ["GRAVY", "charge_per_residue"]:
    groups = [df[df["HC5"] == c][feat].dropna().values for c in clusters]
    f_stat, p_anova = stats.f_oneway(*groups)
    h_stat, p_kw = stats.kruskal(*groups)
    all_vals = np.concatenate(groups)
    grand_mean = all_vals.mean()
    ss_between = sum(len(g) * (g.mean() - grand_mean) ** 2 for g in groups)
    ss_total = sum(((g - grand_mean) ** 2).sum() for g in groups)
    eta_sq = ss_between / ss_total if ss_total > 0 else np.nan
    anova_records.append({
        "Feature": feat, "ANOVA_F": f_stat, "ANOVA_p": p_anova, "eta_sq": eta_sq,
        "KW_H": h_stat, "KW_p": p_kw
    })
anova_df = pd.DataFrame(anova_records)
_, anova_df["ANOVA_p_adj"], _, _ = multipletests(anova_df["ANOVA_p"], method="fdr_bh")
_, anova_df["KW_p_adj"], _, _ = multipletests(anova_df["KW_p"], method="fdr_bh")
anova_df.to_csv(os.path.join(OUT_DIR, "6_physicochem_anova.csv"), index=False)
print("\n=== 统计检验结果 ===")
print(anova_df.to_string(index=False))

# ============================================================
# 3.5 Dunn's post-hoc test (仅对Kruskal-Wallis显著的feature做两两比较)
# ============================================================
import scikit_posthocs as sp

dunn_records = []
for feat in ["GRAVY", "charge_per_residue"]:
    kw_p_adj = anova_df.loc[anova_df["Feature"] == feat, "KW_p_adj"].values[0]
    if kw_p_adj >= 0.05:
        print(f"\n{feat}: Kruskal-Wallis 未显著 (p_adj={kw_p_adj:.4f})，跳过post-hoc")
        continue

    sub = df[["HC5", feat]].dropna()
    dunn_result = sp.posthoc_dunn(sub, val_col=feat, group_col="HC5", p_adjust="fdr_bh")
    dunn_long = dunn_result.reset_index().melt(id_vars="index", var_name="group2", value_name="p_adj")
    dunn_long = dunn_long.rename(columns={"index": "group1"})
    dunn_long = dunn_long[dunn_long["group1"] < dunn_long["group2"]]  # 去重
    dunn_long["feature"] = feat
    dunn_records.append(dunn_long)

    print(f"\n=== {feat}: Dunn's post-hoc (FDR校正) 显著组对 ===")
    print(dunn_long[dunn_long["p_adj"] < 0.05].to_string(index=False))

if dunn_records:
    dunn_df = pd.concat(dunn_records, ignore_index=True)
    dunn_df.to_csv(os.path.join(OUT_DIR, "6_physicochem_dunn_posthoc.csv"), index=False)
    print(f"\nDunn's post-hoc 完整结果已保存至: {OUT_DIR}/6_physicochem_dunn_posthoc.csv")
# ============================================================
# 4. 箱线图
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
palette = ["#E74C3C", "#3498DB", "#2ECC71", "#F39C12", "#9B59B6"]

for ax, feat, ylabel in zip(axes, ["GRAVY", "charge_per_residue"],
                             ["GRAVY (hydrophobicity)", "Net charge per residue"]):
    data_by_cluster = [df[df["HC5"] == c][feat].dropna().values for c in clusters]
    bp = ax.boxplot(data_by_cluster, tick_labels=clusters, patch_artist=True, widths=0.6)
    for patch, color in zip(bp["boxes"], palette):
        patch.set_facecolor(color)
        patch.set_alpha(0.6)
    ax.axhline(0, color="gray", linestyle="--", alpha=0.4)
    ax.set_ylabel(ylabel)
    ax.set_title(feat, fontsize=12)
    ax.tick_params(axis="x", rotation=0)

fig.suptitle("CDR3 Hydrophobicity and Charge by HC5 Cluster",
             fontsize=14, weight="bold", y=1.02)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "fig_6_gravy_charge_boxplots.png"), dpi=300, bbox_inches="tight")
plt.close()

print(f"\n全部完成，结果保存在 {OUT_DIR}")
