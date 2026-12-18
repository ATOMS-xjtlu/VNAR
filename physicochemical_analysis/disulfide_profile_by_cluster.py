# -*- coding: utf-8 -*-


import os
import glob
import re
import warnings
import itertools

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import kruskal, norm

from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1


warnings.filterwarnings(
    "ignore",
    category=UserWarning
)


# ============================================================
# 1. 路径与配置
# ============================================================

PDB_DIR = os.path.dirname(
    os.path.abspath(__file__)
)

OUTPUT_DIR = os.path.join(
    PDB_DIR,
    "figure6_disulfide_output"
)

os.makedirs(
    OUTPUT_DIR,
    exist_ok=True
)


XLSX_PATH = os.path.join(
    PDB_DIR,
    "cdr_regions.xlsx"
)

EXCEL_SHEET = "native"


CSV_PATH = os.path.join(
    PDB_DIR,
    "geometry_features_v8c_with_clusters.csv"
)


OUT_CSV = os.path.join(
    OUTPUT_DIR,
    "fig6_disulfide_by_cluster_summary.csv"
)

PLOT_A = os.path.join(
    OUTPUT_DIR,
    "fig6_panelA_cys_count.png"
)

PLOT_B = os.path.join(
    OUTPUT_DIR,
    "fig6_panelB_bonding_rate.png"
)

PLOT_C = os.path.join(
    OUTPUT_DIR,
    "fig6_panelC_topological_dist.png"
)


# ============================================================
# 二硫键距离阈值
# ============================================================

CB_CB_THRESHOLD = 4.5
CA_CA_THRESHOLD = 6.5


# ============================================================
# HC1-HC5 配色
# ============================================================

PALETTE = {
    "HC1": "#F3C489",
    "HC2": "#FE9D6F",
    "HC3": "#FAB5BC",
    "HC4": "#92CDA1",
    "HC5": "#7F8A39"
}


# ============================================================
# HC1-HC5 排序
# ============================================================

CLUSTER_ORDER = [
    "HC1",
    "HC2",
    "HC3",
    "HC4",
    "HC5"
]


# ============================================================
# 2. ID 提取器
# ============================================================

def extract_root_id(raw_id):
    s = str(raw_id).strip().lower()
    s = re.sub(r'\.pdb$', '', s)

    if 'pdb|' in s:
        parts = s.split('|')
        if len(parts) >= 3:
            return f"{parts[1]}_{parts[2]}"

    if 'tr|' in s or 'sp|' in s:
        parts = s.split('|')
        if len(parts) >= 2:
            return parts[1]

    s = s.replace('-', '_')
    return s


# ============================================================
# 3. 将各种 Cluster 写法统一转换成 HC1-HC5
# ============================================================

def normalize_cluster_name(cluster_value):
    value = str(cluster_value).strip()
    if not value or value.lower() == "nan":
        return None

    digits = re.findall(r"\d+", value)
    if digits:
        cluster_number = int(digits[0])
        if 1 <= cluster_number <= 5:
            return f"HC{cluster_number}"

    return value


# ============================================================
# 4. 读取 Cluster Mapping
# ============================================================

def load_cluster_mapping(xlsx_path, excel_sheet, csv_path):
    if not os.path.exists(xlsx_path):
        raise FileNotFoundError(f"[-] 未找到 Excel 文件: {xlsx_path}")

    df_excel = pd.read_excel(xlsx_path, sheet_name=excel_sheet)
    df_excel.columns = [c.strip() for c in df_excel.columns]

    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"[-] 未找到 CSV 文件: {csv_path}")

    df_csv = pd.read_csv(csv_path)
    df_csv.columns = [c.strip() for c in df_csv.columns]

    csv_mapping = {}
    for _, row in df_csv.iterrows():
        raw_csv_id = str(row["ID"]).strip()
        root_csv_id = extract_root_id(raw_csv_id)
        cluster_val = normalize_cluster_name(row["HC5"])

        if cluster_val is None:
            continue
        csv_mapping[root_csv_id] = cluster_val

    mapping = {}
    match_count = 0
    missed_ids = []
    has_cdr1_col = "CDR1" in df_excel.columns

    if not has_cdr1_col:
        print("[!] 警告: Excel里没有CDR1列，将无法检测CDR1-CDR3跨区域配对，仍会用全链搜索Cys。")

    for _, row in df_excel.iterrows():
        raw_excel_id = str(row["ID"]).strip()
        root_excel_id = extract_root_id(raw_excel_id)
        cdr3_seq = str(row["CDR3"]).strip()
        cdr1_seq = str(row["CDR1"]).strip() if has_cdr1_col else ""

        if root_excel_id in csv_mapping:
            mapping[raw_excel_id] = {
                "HC5": csv_mapping[root_excel_id],
                "CDR3": cdr3_seq,
                "CDR1": cdr1_seq
            }
            match_count += 1
        else:
            found = False
            for root_csv_id, cluster_name in csv_mapping.items():
                if root_excel_id in root_csv_id or root_csv_id in root_excel_id:
                    mapping[raw_excel_id] = {
                        "HC5": cluster_name,
                        "CDR3": cdr3_seq,
                        "CDR1": cdr1_seq
                    }
                    match_count += 1
                    found = True
                    break
            if not found:
                missed_ids.append(raw_excel_id)

    print("\n[+] 【智能清洗匹配完成】")
    print(f" -> Excel 总行数: {len(df_excel)}")
    print(f" -> 精准对齐集群的行数: {match_count}")

    if missed_ids:
        print(f" -> 仍未成功匹配的样本数: {len(missed_ids)}")

    return mapping


# ============================================================
# 5. 获取链残基
# ============================================================

def get_chain_residues_in_order(structure):
    for model in structure:
        for chain in model:
            seq_chars = []
            residues = []
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                resname = residue.get_resname()
                try:
                    aa = protein_letters_3to1[resname]
                except KeyError:
                    continue
                seq_chars.append(aa)
                residues.append(residue)
            if seq_chars:
                return "".join(seq_chars), residues
        break
    return "", []


# ============================================================
# 6. Wilson Score CI
# ============================================================

def wilson_score_interval(successes, n, confidence=0.95):
    if n == 0:
        return np.nan, np.nan
    z = norm.ppf(1 - (1 - confidence) / 2)
    p_hat = successes / n
    denom = 1 + z**2 / n
    center = (p_hat + z**2 / (2 * n)) / denom
    half_width = (z / denom) * np.sqrt(p_hat * (1 - p_hat) / n + z**2 / (4 * n**2))
    return max(0, center - half_width), min(1, center + half_width)


# ============================================================
# 7. 子序列定位
# ============================================================

def find_subseq_indices(full_seq, sub_seq):
    if not sub_seq or sub_seq == "nan":
        return None
    pos = full_seq.find(sub_seq)
    if pos < 0:
        return None
    return list(range(pos, pos + len(sub_seq)))


# ============================================================
# 8. 全链 Cys + 二硫键分析
# ============================================================

def analyze_disulfide_full_chain(full_residues, full_seq, cdr3_seq, cdr1_seq):
    cdr3_idx = find_subseq_indices(full_seq, cdr3_seq)
    if cdr3_idx is None:
        return None, False, False

    cdr3_set = set(cdr3_idx)
    all_cys_idx = [i for i, aa in enumerate(full_seq) if aa == "C"]
    n_cys_cdr3 = sum(1 for i in all_cys_idx if i in cdr3_set)

    candidate_pairs = [
        (i, j) for i, j in itertools.combinations(all_cys_idx, 2)
        if i in cdr3_set or j in cdr3_set
    ]
    has_opportunity = len(candidate_pairs) > 0
    spatially_formed = False

    for i, j in candidate_pairs:
        if i >= len(full_residues) or j >= len(full_residues):
            continue
        res_i, res_j = full_residues[i], full_residues[j]
        if "CA" not in res_i or "CA" not in res_j:
            continue
        ca_dist = np.linalg.norm(res_i["CA"].get_coord() - res_j["CA"].get_coord())
        if "CB" not in res_i or "CB" not in res_j:
            continue
        cb_dist = np.linalg.norm(res_i["CB"].get_coord() - res_j["CB"].get_coord())

        if cb_dist < CB_CB_THRESHOLD and ca_dist < CA_CA_THRESHOLD:
            spatially_formed = True
            break

    return n_cys_cdr3, has_opportunity, spatially_formed


# ============================================================
# 9. 主流程
# ============================================================

def main():
    pdb_files = sorted(glob.glob(os.path.join(PDB_DIR, "*.pdb")))
    if not pdb_files:
        print("[-] 错误：未在当前路径下找到 .pdb 文件。")
        return

    cluster_map = load_cluster_mapping(XLSX_PATH, EXCEL_SHEET, CSV_PATH)
    if not cluster_map:
        return

    parser = PDBParser(QUIET=True)
    dataset = []
    cys_position_data = []
    processed_files = set()

    for pdb_path in pdb_files:
        file_base = os.path.splitext(os.path.basename(pdb_path))[0]
        root_file_id = extract_root_id(file_base)
        matched_meta = None

        if file_base in cluster_map:
            matched_meta = cluster_map[file_base]
        else:
            for ex_key, meta in cluster_map.items():
                if extract_root_id(ex_key) == root_file_id:
                    matched_meta = meta
                    break

        if not matched_meta:
            continue

        cluster_name = matched_meta["HC5"]
        if file_base in processed_files:
            continue
        processed_files.add(file_base)

        cdr3_seq = matched_meta["CDR3"]
        cdr1_seq = matched_meta.get("CDR1", "")
        cdr3_len = len(cdr3_seq)

        try:
            struct = parser.get_structure(file_base, pdb_path)
            full_seq, full_residues = get_chain_residues_in_order(struct)
        except Exception:
            continue

        if not full_seq:
            continue

        n_cys_cdr3, has_opportunity, spatially_formed = analyze_disulfide_full_chain(
            full_residues, full_seq, cdr3_seq, cdr1_seq
        )

        if n_cys_cdr3 is None:
            continue

        for m in re.finditer("C", cdr3_seq):
            idx = m.start()
            relative_pos = (idx / (cdr3_len - 1)) * 100 if cdr3_len > 1 else 0.0
            cys_position_data.append({
                "ID": file_base,
                "Cluster": cluster_name,
                "Relative_Position": relative_pos
            })

        dataset.append({
            "ID": file_base,
            "Cluster": cluster_name,
            "n_cys": n_cys_cdr3,
            "has_opportunity": has_opportunity,
            "spatially_formed": spatially_formed
        })

    df_main = pd.DataFrame(dataset)
    df_cys_pos = pd.DataFrame(cys_position_data)

    if df_main.empty:
        print("[-] 未扫描到匹配的实际 .pdb 文件。")
        return

    # ========================================================
    # 统一坐标轴通用美化函数 (加粗、深灰网格)
    # ========================================================
    def polish_ax(ax):
        ax.grid(color="#EAEDED", linestyle="--", linewidth=0.5, axis="y")
        for spine in ax.spines.values():
            spine.set_linewidth(2)
            spine.set_color("black")

    # ========================================================
    # Panel A: CDR3 Cys Count Profile
    # ========================================================
    fig, ax = plt.subplots(figsize=(8, 6), dpi=300)

    sns.boxplot(
        data=df_main,
        x="Cluster",
        y="n_cys",
        order=CLUSTER_ORDER,
        hue="Cluster",
        palette=PALETTE,
        width=0.45,
        linewidth=1.2,
        fliersize=4,
        ax=ax,
        legend=False
    )

    sns.stripplot(
        data=df_main,
        x="Cluster",
        y="n_cys",
        order=CLUSTER_ORDER,
        color="#2C3E50",
        alpha=0.3,
        size=4,
        ax=ax,
        jitter=0.15
    )

    # 统计检验
    groups_cys = [
        df_main[df_main["Cluster"] == c]["n_cys"]
        for c in CLUSTER_ORDER if (df_main["Cluster"] == c).sum() > 0
    ]

    if len(groups_cys) >= 2:
        _, p_kw = kruskal(*groups_cys)
        p_text = "Kruskal-Wallis p < 0.0001" if p_kw < 0.0001 else f"Kruskal-Wallis p = {p_kw:.2e}"
    else:
        p_text = ""

    # --- 统一 Panel A 字体设置 (全部设为与 Y 轴一致的字号 18、纯黑、加粗) ---
    ax.set_title(
        f"CDR3 Cys Count Profile\n{p_text}",
        fontsize=18,
        weight="bold",
        color="black",
        pad=12
    )

    ax.set_xlabel(
        "Cluster",
        fontsize=18,
        weight="bold",
        color="black",
        labelpad=10
    )

    ax.set_ylabel(
        "Number of Cys in CDR3",
        fontsize=18,
        weight="bold",
        color="black"
    )

    ax.tick_params(
        axis="x",
        colors="black",
        labelsize=18
    )
    for label in ax.get_xticklabels():
        label.set_fontweight("bold")
        label.set_color("black")

    ax.tick_params(
        axis="y",
        colors="black",
        labelsize=18
    )
    for label in ax.get_yticklabels():
        label.set_fontweight("bold")
        label.set_color("black")

    ax.set_ylim(0, 8)
    polish_ax(ax)

    plt.tight_layout()
    fig.savefig(PLOT_A, dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ========================================================
    # Panel B: Spatial Disulfide Bonding Rate
    # ========================================================
    fig, ax = plt.subplots(figsize=(8, 6), dpi=300)

    eligible = df_main[df_main["has_opportunity"]]
    rate_summary = []

    for c in CLUSTER_ORDER:
        sub = eligible[eligible["Cluster"] == c]
        n_opp = len(sub)
        n_form = sub["spatially_formed"].sum() if n_opp > 0 else 0
        rate = (n_form / n_opp) * 100 if n_opp > 0 else 0.0

        ci_low, ci_high = wilson_score_interval(n_form, n_opp)
        err_low = rate - ci_low * 100 if n_opp > 0 else 0.0
        err_high = ci_high * 100 - rate if n_opp > 0 else 0.0

        rate_summary.append({
            "Cluster": c,
            "Rate": rate,
            "n_opp": n_opp,
            "err_low": err_low,
            "err_high": err_high
        })

    df_rate = pd.DataFrame(rate_summary)

    ax.bar(
        df_rate["Cluster"],
        df_rate["Rate"],
        color=[PALETTE[c] for c in df_rate["Cluster"]],
        edgecolor="#34495E",
        linewidth=0.8,
        width=0.45
    )

    ax.errorbar(
        df_rate["Cluster"],
        df_rate["Rate"],
        yerr=[df_rate["err_low"], df_rate["err_high"]],
        fmt="none",
        ecolor="black",
        capsize=4,
        linewidth=1.2
    )

    for idx, row in df_rate.iterrows():
        label_y = row["Rate"] + (row["err_high"] if not np.isnan(row["err_high"]) else 0) + 3
        label_y = min(label_y, 108)
        ax.text(
            idx, label_y, f"n={row['n_opp']}",
            ha="center", fontsize=12, weight="bold", color="grey"
        )

    ax.set_title(
        "Spatial Disulfide Bonding Rate\n(Whole-chain candidate pairs, dual criterion)",
        fontsize=18, weight="bold", color="black", pad=10
    )
    ax.set_xlabel("Cluster", fontsize=18, weight="bold", color="black", labelpad=10)
    ax.set_ylabel("Bonding Rate (%)", fontsize=18, weight="bold", color="black")

    ax.tick_params(axis="x", colors="black", labelsize=18)
    for label in ax.get_xticklabels():
        label.set_fontweight("bold")

    ax.tick_params(axis="y", colors="black", labelsize=18)
    for label in ax.get_yticklabels():
        label.set_fontweight("bold")

    ax.set_ylim(0, 115)
    polish_ax(ax)

    plt.tight_layout()
    fig.savefig(PLOT_B, dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ========================================================
    # Panel C: Cys Topological Distribution
    # ========================================================
    fig, ax = plt.subplots(figsize=(8, 6), dpi=300)

    if not df_cys_pos.empty:
        for c in CLUSTER_ORDER:
            sub_pos = df_cys_pos[df_cys_pos["Cluster"] == c]
            if len(sub_pos) >= 2:
                sns.kdeplot(
                    data=sub_pos,
                    x="Relative_Position",
                    label=c,
                    color=PALETTE[c],
                    linewidth=2.5,
                    ax=ax,
                    clip=(0, 100)
                )
            elif len(sub_pos) == 1:
                ax.axvline(
                    x=sub_pos["Relative_Position"].values[0],
                    color=PALETTE[c],
                    linestyle="--",
                    linewidth=2.0,
                    label=f"{c} (n=1)"
                )

        ax.set_title(
            "Cys Topological Distribution in CDR3",
            fontsize=18, weight="bold", color="black", pad=12
        )
        ax.set_xlabel(
            "Relative Position in CDR3 (%)",
            fontsize=18, weight="bold", color="black"
        )
        ax.set_ylabel(
            "Density",
            fontsize=18, weight="bold", color="black"
        )
        ax.set_xlim(0, 100)

        ax.tick_params(axis="x", colors="black", labelsize=18)
        for label in ax.get_xticklabels():
            label.set_fontweight("bold")

        ax.tick_params(axis="y", colors="black", labelsize=18)
        for label in ax.get_yticklabels():
            label.set_fontweight("bold")

        polish_ax(ax)
        ax.legend(
            title="Cluster",
            title_fontsize="14",
            fontsize=12,
            loc="upper right",
            frameon=True,
            facecolor="white",
            edgecolor="#BDC3C7"
        )
    else:
        ax.text(
            0.5, 0.5, "No Cys residues observed in CDR3",
            ha="center", va="center", fontsize=18, weight="bold", color="#7F8C8D"
        )

    plt.tight_layout()
    fig.savefig(PLOT_C, dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ========================================================
    # 10. 保存汇总 CSV
    # ========================================================
    summary_rows = []
    for c in CLUSTER_ORDER:
        df_c = df_main[df_main["Cluster"] == c]
        n_total = len(df_c)
        n_cys_mean = df_c["n_cys"].mean() if n_total > 0 else 0.0
        n_cys_median = df_c["n_cys"].median() if n_total > 0 else 0.0

        row_rate = df_rate[df_rate["Cluster"] == c]
        if not row_rate.empty:
            rate_val = row_rate["Rate"].values[0]
            n_opp_val = row_rate["n_opp"].values[0]
            err_low_val = row_rate["err_low"].values[0]
            err_high_val = row_rate["err_high"].values[0]
        else:
            rate_val, n_opp_val, err_low_val, err_high_val = 0.0, 0, 0.0, 0.0

        summary_rows.append({
            "Cluster": c,
            "Total_Structures": n_total,
            "Mean_CDR3_Cys": round(n_cys_mean, 3),
            "Median_CDR3_Cys": n_cys_median,
            "Eligible_Pairs_n": n_opp_val,
            "Bonding_Rate_pct": round(rate_val, 2),
            "CI95_Err_Low": round(err_low_val, 2),
            "CI95_Err_High": round(err_high_val, 2)
        })

    df_summary = pd.DataFrame(summary_rows)
    df_summary.to_csv(OUT_CSV, index=False)

    print(f"\n[+] 图像与汇总数据生成成功！")


if __name__ == "__main__":
    main()