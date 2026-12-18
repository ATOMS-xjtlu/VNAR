# -*- coding: utf-8 -*-
"""
Figure 5D (v2): 组内(within-type) vs 组间(between-type) CDR3 RMSD量化
使用 geometry_features_v8c_with_clusters.csv 文件中的 HC5 列作为分类依据
并根据大小做如下映射：
  Cluster 2 (113) -> HC2
  Cluster 1 (32)  -> HC1
  Cluster 3 (20)  -> HC3
  Cluster 5 (18)  -> HC5
  Cluster 4 (5)   -> HC4
"""

import os
import glob
import numpy as np
import pandas as pd
from itertools import combinations
from Bio.PDB import PDBParser
from scipy.interpolate import interp1d
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from sklearn.metrics import silhouette_score, silhouette_samples
import random

# ============================================================
# 0. 配置
# ============================================================
PDB_BASE_DIR = "./"
CDR3_INFO_PATH = "geometry_features_v8c_with_clusters.csv"   # 修改为新表路径
OUT_DIR = "./fig5D_results"                              # 输出文件夹名称
os.makedirs(OUT_DIR, exist_ok=True)

# 簇映射字典 (根据 Cluster 大小关系映射到 HC1-5)
CLUSTER_MAP = {
    "Cluster 2": "HC2",
    "Cluster 1": "HC1",
    "Cluster 3": "HC3",
    "Cluster 5": "HC5",
    "Cluster 4": "HC4"
}

QC_PASSED_IDS_PATH = r"/mnt/c/Users/admin/Desktop/VNAR_FOR_TRAE/qc_passed_pdb/id_lists/native_qc_passed_ids.csv"

FLANK_WINDOW = 8
N_RESAMPLE_POINTS = 20
RANDOM_SEED = 42
N_PERMUTATIONS = 9999     # 置换检验次数
N_BOOTSTRAP = 2000        # bootstrap重抽样次数

# 需要排除的 "未分类" 标签
EXCLUDE_TYPE_LABELS = {"non-classify", "non classify", "nonclassify",
                        "unclassified", "non_classify", "nan", "none"}

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
}

random.seed(RANDOM_SEED)
np.random.seed(RANDOM_SEED)
rng = np.random.default_rng(RANDOM_SEED)

# ============================================================
# 1. 加载数据 + HC5 映射处理
# ============================================================
if CDR3_INFO_PATH.lower().endswith((".xlsx", ".xls")):
    try:
        cdr3_info = pd.read_excel(CDR3_INFO_PATH, sheet_name="native")
    except ValueError:
        cdr3_info = pd.read_excel(CDR3_INFO_PATH, sheet_name=0)
else:
    cdr3_info = pd.read_csv(CDR3_INFO_PATH)

# 将 HC5 列按要求映射为 HC1 - HC5
if "HC5" in cdr3_info.columns:
    cdr3_info["Type"] = cdr3_info["HC5"].map(lambda x: CLUSTER_MAP.get(str(x).strip(), str(x)))
else:
    raise KeyError("输入的 CSV 文件中未找到 'HC5' 列！")

def id_variants(raw_id):
    """生成 ID 的所有可能变体，用于模糊匹配。"""
    raw_id = str(raw_id).strip()
    variants = {raw_id}

    if "|" in raw_id:
        parts = [p.strip() for p in raw_id.split("|")]
        if len(parts) >= 2:
            variants.add(parts[1])
        if len(parts) >= 3:
            variants.add(f"{parts[1]}-{parts[2]}")
            variants.add(f"{parts[1]}_{parts[2]}")
        variants.add(parts[-1])

    if "-" in raw_id and "|" not in raw_id:
        parts = raw_id.split("-")
        if len(parts) == 2 and len(parts[0]) == 4:
            variants.add(parts[0])
            variants.add(f"{parts[0]}_{parts[1]}")
            variants.add(f"pdb|{parts[0]}|{parts[1]}")

    for v in list(variants):
        if "-" in v and len(v.split("-")[-1]) == 1:
            variants.add(v.split("-")[0])
        if "_" in v and len(v.split("_")[-1]) == 1:
            variants.add(v.split("_")[0])

    return variants

def is_excluded_type(type_val):
    return str(type_val).strip().lower() in EXCLUDE_TYPE_LABELS

full_id_lookup = {}
for _, row in cdr3_info.iterrows():
    type_val = str(row["Type"]).strip()
    cdr3_seq = str(row["CDR3"]).strip().upper()
    canonical_id = str(row["ID"]).strip()
    for v in id_variants(canonical_id):
        full_id_lookup[v] = (cdr3_seq, canonical_id, type_val)

print(f"[信息] {CDR3_INFO_PATH} 共 {len(cdr3_info)} 条记录。")

# 读取 QC 清单
qc_df = pd.read_csv(QC_PASSED_IDS_PATH)
_candidate_id_cols = ["ID", "id", "Id", "canonical_id", "Canonical_ID",
                      "native_id", "ID_native", "name", "Name"]
qc_id_col = next((c for c in _candidate_id_cols if c in qc_df.columns), qc_df.columns[0])
print(f"[信息] {os.path.basename(QC_PASSED_IDS_PATH)} 的列: {list(qc_df.columns)}")
print(f"[信息] 自动选用 '{qc_id_col}' 列作为ID列")

qc_ids_raw = qc_df[qc_id_col].astype(str).str.strip().tolist()
qc_ids_raw = [x for x in qc_ids_raw if x and x.lower() != "nan"]
print(f"[信息] QC通过的序列清单共 {len(qc_ids_raw)} 条")

def lookup_full(raw_id):
    for v in id_variants(raw_id):
        if v in full_id_lookup:
            return full_id_lookup[v]
    return None

matched_records = []
excluded_non_classify = []
missing_in_cdr_regions = []

for qid in qc_ids_raw:
    res = lookup_full(qid)
    if res is None:
        missing_in_cdr_regions.append(qid)
        continue
    cdr3_seq, canonical_id, type_label = res
    if is_excluded_type(type_label):
        excluded_non_classify.append({"qc_id": qid, "canonical_id": canonical_id, "type": type_label})
        continue
    matched_records.append((qid, cdr3_seq, canonical_id, type_label))

print(f"\n[信息] QC清单({len(qc_ids_raw)}条)与输入数据的匹配情况：")
print(f"   - 匹配到Type/HC标签(非Non-classify)，纳入后续分析: {len(matched_records)} 条")
print(f"   - 匹配到，但Type为Non-classify，排除: {len(excluded_non_classify)} 条")
print(f"   - 完全查不到: {len(missing_in_cdr_regions)} 条")

type_series_preview = pd.Series([t for _, _, _, t in matched_records])
print("\n各 HC (对应映射后) 的QC通过序列数：")
print(type_series_preview.value_counts())

id_lookup = {}
for qid, cdr3_seq, canonical_id, type_val in matched_records:
    for v in id_variants(canonical_id) | id_variants(qid):
        id_lookup[v] = (cdr3_seq, canonical_id, type_val)

def match_id_from_filename(fname):
    stem = os.path.splitext(os.path.basename(fname))[0]
    for c in id_variants(stem):
        if c in id_lookup:
            return id_lookup[c]
    return None

# ============================================================
# 2. PDB坐标提取
# ============================================================
def extract_chain(pdb_path):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("x", pdb_path)
    model = structure[0]
    chain = next(iter(model))
    resnames, ca_coords = [], []
    for res in chain:
        if res.get_id()[0] != ' ' or "CA" not in res:
            continue
        resnames.append(THREE_TO_ONE.get(res.get_resname().strip(), "X"))
        ca_coords.append(res["CA"].get_coord())
    return resnames, np.array(ca_coords)

def find_cdr3_indices(resnames, cdr3_seq):
    pdb_str = "".join(resnames)
    pos = pdb_str.find(cdr3_seq)
    if pos < 0:
        return None
    return list(range(pos, pos + len(cdr3_seq)))

# ============================================================
# 3. Kabsch叠合
# ============================================================
def kabsch_transform(P, Q):
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    t = Q.mean(axis=0) - R @ P.mean(axis=0)
    return R, t

def apply_transform(coords, R, t):
    return (R @ coords.T).T + t

# ============================================================
# 4. CDR3骨架弧长重采样
# ============================================================
def resample_by_arclength(coords, n_points=N_RESAMPLE_POINTS):
    diffs = np.diff(coords, axis=0)
    seg_lengths = np.linalg.norm(diffs, axis=1)
    cum_length = np.concatenate([[0], np.cumsum(seg_lengths)])
    total_length = cum_length[-1]
    if total_length == 0:
        return np.tile(coords[0], (n_points, 1))
    target = np.linspace(0, total_length, n_points)
    resampled = np.zeros((n_points, 3))
    for dim in range(3):
        f = interp1d(cum_length, coords[:, dim], kind="linear")
        resampled[:, dim] = f(target)
    return resampled

# ============================================================
# 5. 单个结构的完整预处理
# ============================================================
def preprocess_structure(pdb_path, cdr3_seq):
    resnames, ca_coords = extract_chain(pdb_path)
    cdr3_idx = find_cdr3_indices(resnames, cdr3_seq)
    if cdr3_idx is None:
        return None

    start, end = cdr3_idx[0], cdr3_idx[-1]
    left_fw = list(range(max(0, start - FLANK_WINDOW), start))
    right_fw = list(range(end + 1, min(len(ca_coords), end + 1 + FLANK_WINDOW)))
    fw_idx = left_fw + right_fw
    if len(fw_idx) < 6:
        return None

    return {
        "fw_idx": fw_idx,
        "fw_coords": ca_coords[fw_idx],
        "cdr3_coords": ca_coords[cdr3_idx],
    }

# ============================================================
# 6. 两条结构之间的CDR3 RMSD计算
# ============================================================
def compute_cdr3_rmsd(struct_A, struct_B):
    n_common = min(len(struct_A["fw_idx"]), len(struct_B["fw_idx"]))
    if n_common < 6:
        return None
    fw_A = struct_A["fw_coords"][:n_common]
    fw_B = struct_B["fw_coords"][:n_common]

    R, t = kabsch_transform(fw_A, fw_B)
    cdr3_A_transformed = apply_transform(struct_A["cdr3_coords"], R, t)

    resampled_A = resample_by_arclength(cdr3_A_transformed)
    resampled_B = resample_by_arclength(struct_B["cdr3_coords"])

    rmsd = np.sqrt(np.mean(np.sum((resampled_A - resampled_B) ** 2, axis=1)))
    return rmsd

# ============================================================
# 7. 加载全部结构并匹配标签
# ============================================================
structures = {}
id_to_type = {}

all_pdb_files = glob.glob(os.path.join(PDB_BASE_DIR, "**", "*.pdb"), recursive=True)

n_matched = 0
n_prep_failed = 0
for pdb_path in all_pdb_files:
    match = match_id_from_filename(pdb_path)
    if match is None:
        continue
    n_matched += 1

    cdr3_seq, canonical_id, type_label = match
    prep = preprocess_structure(pdb_path, cdr3_seq)
    if prep is None:
        n_prep_failed += 1
        continue

    structures[canonical_id] = prep
    id_to_type[canonical_id] = type_label

print(f"[信息] 成功解析并纳入分析的结构: {len(structures)} 个")
type_counts = pd.Series(id_to_type).value_counts()
print("\n各 HC 分组纳入分析的结构数：")
print(type_counts)

struct_ids = list(structures.keys())
N = len(struct_ids)
labels = np.array([id_to_type[i] for i in struct_ids])

# ============================================================
# 8. 全量 pairwise 距离矩阵
# ============================================================
print(f"\n[信息] 正在计算全量 pairwise 距离矩阵 (C({N},2) = {N*(N-1)//2} 对)...")

D = np.full((N, N), np.nan)
pair_records = []

for i, j in combinations(range(N), 2):
    id_a, id_b = struct_ids[i], struct_ids[j]
    rmsd = compute_cdr3_rmsd(structures[id_a], structures[id_b])
    if rmsd is None:
        continue
    D[i, j] = rmsd
    D[j, i] = rmsd
    type_a, type_b = labels[i], labels[j]
    pair_records.append({
        "ID_A": id_a, "ID_B": id_b,
        "type_A": type_a, "type_B": type_b,
        "rmsd": rmsd,
        "comparison": "within" if type_a == type_b else "between",
        "type_pair": type_a if type_a == type_b else f"{type_a}-{type_b}"
    })
np.fill_diagonal(D, 0.0)

pair_df = pd.DataFrame(pair_records)
pair_df.to_csv(os.path.join(OUT_DIR, "type_pairwise_rmsd_all.csv"), index=False)

within_df = pair_df[pair_df["comparison"] == "within"].copy()
between_df = pair_df[pair_df["comparison"] == "between"].copy()
within_df = within_df.rename(columns={"type_A": "type"})
within_df.to_csv(os.path.join(OUT_DIR, "type_pairwise_rmsd_within.csv"), index=False)
between_df.to_csv(os.path.join(OUT_DIR, "type_pairwise_rmsd_between.csv"), index=False)

# ============================================================
# 9. Silhouette score 计算
# ============================================================
overall_silhouette = silhouette_score(D, labels, metric="precomputed")
per_structure_sil = silhouette_samples(D, labels, metric="precomputed")

sil_df = pd.DataFrame({"ID": struct_ids, "type": labels, "silhouette": per_structure_sil})
sil_df.to_csv(os.path.join(OUT_DIR, "silhouette_per_structure.csv"), index=False)

sil_by_type = sil_df.groupby("type")["silhouette"].agg(["mean", "median", "std", "count"])
sil_by_type.to_csv(os.path.join(OUT_DIR, "silhouette_by_type.csv"))

# ============================================================
# 10. 置换检验 (Permutation Test)
# ============================================================
i_idx, j_idx = np.triu_indices(N, k=1)
dist_flat = D[i_idx, j_idx]

def median_diff_stat(lab):
    same = lab[i_idx] == lab[j_idx]
    med_within = np.median(dist_flat[same])
    med_between = np.median(dist_flat[~same])
    return med_between - med_within

observed_stat = median_diff_stat(labels)

perm_stats = np.empty(N_PERMUTATIONS)
for p in range(N_PERMUTATIONS):
    perm_labels = rng.permutation(labels)
    perm_stats[p] = median_diff_stat(perm_labels)

n_exceed = int(np.sum(np.abs(perm_stats) >= np.abs(observed_stat)))
p_value_perm = (n_exceed + 1) / (N_PERMUTATIONS + 1)
p_perm_floor = 1 / (N_PERMUTATIONS + 1)

# ============================================================
# 11. Bootstrap CI
# ============================================================
boot_stats = np.empty(N_BOOTSTRAP)
idx_all = np.arange(N)

for b in range(N_BOOTSTRAP):
    boot_idx = rng.choice(idx_all, size=N, replace=True)
    D_boot = D[np.ix_(boot_idx, boot_idx)]
    lab_boot = labels[boot_idx]

    bi, bj = np.triu_indices(N, k=1)
    valid = boot_idx[bi] != boot_idx[bj]
    bi, bj = bi[valid], bj[valid]
    d_vals = D_boot[bi, bj]
    same = lab_boot[bi] == lab_boot[bj]

    if same.sum() == 0 or (~same).sum() == 0:
        boot_stats[b] = np.nan
        continue
    boot_stats[b] = np.median(d_vals[~same]) - np.median(d_vals[same])

boot_stats = boot_stats[~np.isnan(boot_stats)]
ci_low, ci_high = np.percentile(boot_stats, [2.5, 97.5])

# ============================================================
# 12. 可视化：组内 vs 组间 小提琴图
# ============================================================
fig, ax = plt.subplots(figsize=(6, 6.4))
plot_data = [within_df["rmsd"].values, between_df["rmsd"].values]

parts = ax.violinplot(plot_data, showmeans=False, showmedians=False, showextrema=False, widths=0.55)

colors = ["#FAB5BC", "#92CDA1"]
for pc, color in zip(parts['bodies'], colors):
    pc.set_facecolor(color)
    pc.set_edgecolor("#333333")
    pc.set_linewidth(2.0)
    pc.set_alpha(0.75)

bp = ax.boxplot(plot_data, tick_labels=["Within-HC", "Between-HC"],
                showfliers=False, widths=0.1,
                medianprops=dict(color="#C0392B", linewidth=1.5),
                boxprops=dict(color="#2C3E50", linewidth=1.5),
                whiskerprops=dict(color="#2C3E50", linewidth=1.2),
                capprops=dict(color="#2C3E50", linewidth=1.2))

ax.set_ylabel("CDR3 RMSD (Å) after framework superposition", fontsize=14, fontweight="bold")

for label_ in ax.get_xticklabels():
    label_.set_fontsize(14)
    label_.set_fontweight('bold')
for label_ in ax.get_yticklabels():
    label_.set_fontsize(10)
    label_.set_fontweight('bold')
for spine in ax.spines.values():
    spine.set_visible(True)
    spine.set_color("black")
    spine.set_linewidth(2.0)

y_max = max(within_df["rmsd"].max(), between_df["rmsd"].max())
bracket_y = y_max * 1.06
bracket_h = y_max * 0.02

ax.plot([1, 1, 2, 2], [bracket_y, bracket_y + bracket_h, bracket_y + bracket_h, bracket_y],
        color="black", linewidth=1.5)

if n_exceed == 0:
    p_label = f"p < {p_perm_floor:.4g}"
elif p_value_perm < 0.001:
    p_label = f"p = {p_value_perm:.4g} ***"
elif p_value_perm < 0.01:
    p_label = f"p = {p_value_perm:.4g} **"
elif p_value_perm < 0.05:
    p_label = f"p = {p_value_perm:.4g} *"
else:
    p_label = f"p = {p_value_perm:.4g} (n.s.)"

ax.text(1.5, bracket_y + bracket_h * 1.6, p_label,
        ha="center", va="bottom", fontsize=13, fontweight="bold")

ax.set_ylim(top=y_max * 1.18)
plt.tight_layout()

output_img_path = os.path.join(OUT_DIR, "fig5D_within_vs_between_type_violin.png")
plt.savefig(output_img_path, dpi=300, bbox_inches="tight")

# ============================================================
# 13. 可视化：分 HC 组 Silhouette 箱线图
# ============================================================
PALETTE = ["#F3C489", "#FE9D6F", "#FAB5BC", "#92CDA1", "#A8DADC"]

fig2, ax2 = plt.subplots(figsize=(7.5, 5.5))
# 保持 HC1, HC2, HC3, HC4, HC5 顺序展示
sil_plot_order = sorted(sil_by_type.index.tolist())
box_data = [sil_df.loc[sil_df["type"] == t, "silhouette"].values for t in sil_plot_order]

bp2 = ax2.boxplot(box_data, tick_labels=sil_plot_order, patch_artist=True,
                   showfliers=False, widths=0.5,
                   medianprops=dict(color="#C0392B", linewidth=1.8),
                   boxprops=dict(linewidth=1.5, edgecolor="#2C3E50"),
                   whiskerprops=dict(color="#2C3E50", linewidth=1.2),
                   capprops=dict(color="#2C3E50", linewidth=1.2))

for patch, color in zip(bp2['boxes'], PALETTE * (len(sil_plot_order) // len(PALETTE) + 1)):
    patch.set_facecolor(color)
    patch.set_alpha(0.9)

rng_jitter = np.random.default_rng(RANDOM_SEED)
for i, t in enumerate(sil_plot_order, start=1):
    vals = sil_df.loc[sil_df["type"] == t, "silhouette"].values
    jitter = rng_jitter.normal(0, 0.045, size=len(vals))
    ax2.scatter(np.full(len(vals), i) + jitter, vals,
                s=22, facecolor="white", edgecolor="#2C3E50",
                linewidth=0.8, alpha=0.85, zorder=3)

ax2.axhline(0, color="black", linewidth=1.0, linestyle="--", zorder=1)
ax2.set_ylabel("Silhouette score (per structure)", fontsize=13, fontweight="bold")
ax2.set_title("Per-HC cluster validity (silhouette)\nbased on HC5 classification",
              fontsize=13.5, fontweight="bold")

for label_ in ax2.get_xticklabels():
    label_.set_fontsize(12.5)
    label_.set_fontweight("bold")
for label_ in ax2.get_yticklabels():
    label_.set_fontsize(10.5)
    label_.set_fontweight("bold")
for spine in ax2.spines.values():
    spine.set_visible(True)
    spine.set_color("black")
    spine.set_linewidth(1.5)

plt.tight_layout()
sil_fig_path = os.path.join(OUT_DIR, "fig5D_type_silhouette_by_type.png")
plt.savefig(sil_fig_path, dpi=300, bbox_inches="tight")

print(f"[成功] 全部计算与图形生成完成，结果已保存至: {OUT_DIR}")
