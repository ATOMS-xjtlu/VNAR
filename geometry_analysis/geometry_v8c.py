# -*- coding: utf-8 -*-
"""
v8c: Clean, curated CDR3 geometry clustering
Changes from v8b:
  REMOVED (redundant after normal fix or low discriminative power):
    signed_proj      = protrusion_height (always positive after fix)
    n_term_direction  = redundant with midpoint_direction + tilt_angle
    c_term_direction  = redundant with midpoint_direction + tilt_angle
    max_upward        = protrusion_height (always positive after fix)
    max_downward      = ~0 for most structures (low variance)
    directional_asym  = ~1.0 for most structures after fix (low variance)
    curvature_std     = redundant with curvature_mean
    tau_mean, tau_std = no discriminative power for upright vs drooping
    max_bulge         = redundant with max_width (same computation)
    bulge_direction   = redundant with other direction features
  ADDED (new loop conformation features):
    planarity         = SVD 3rd PC variance ratio of CDR3 coords
                        (high = 3D complex shape, low = flat/planar loop)
    plane_angle       = angle between CDR3 plane normal and framework plane normal
    tip_deviation     = 2D distance on fw plane from tip projection
                        to anchor midpoint (lateral skewness)
    H_com             = signed height of CDR3 geometric centroid above fw plane

  Total: 15 features (down from 22 in v8b)
"""
import os, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from Bio.PDB import PDBParser
from scipy.cluster.hierarchy import linkage, fcluster
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from scipy.spatial.distance import pdist
from collections import Counter
from sklearn.metrics import silhouette_score, davies_bouldin_score, calinski_harabasz_score
warnings.filterwarnings("ignore")

# ============================================================
# Paths
# ============================================================
BASE = "/path/to/my/file"


PDB_DIR = os.path.join(BASE, "qc_passed_pdb", "native")
CDR_XLSX = os.path.join(BASE, "cdr_regions.xlsx")


QC_CSV = "/path/to/my/cdr/file"


OUT_DIR = "/path/to/my/output/file"
os.makedirs(OUT_DIR, exist_ok=True)

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
}

# ============================================================
# 1. Load data
# ============================================================
print("=" * 60)
print("v8c: Clean Curated Feature Clustering")
print("=" * 60)

qc_df = pd.read_csv(QC_CSV)
native_pass = qc_df[(qc_df["source"] == "Native") & (qc_df["quadrant"] == "Pass QC")].copy()
cdr_df = pd.read_excel(CDR_XLSX, sheet_name="native")

def normalize_qc_id(qc_id):
    if qc_id.startswith("pdb|"):
        parts = qc_id.split("|")
        if len(parts) >= 3:
            return f"{parts[1]}-{parts[2]}"
    elif qc_id.startswith("tr|") or qc_id.startswith("sp|"):
        parts = qc_id.split("|")
        if len(parts) >= 2:
            return parts[1]
    return qc_id

native_pass["ID_norm"] = native_pass["ID"].apply(normalize_qc_id)
cdr_df["ID_norm"] = cdr_df["ID"].apply(normalize_qc_id)
merged = native_pass.merge(cdr_df[["ID_norm", "CDR3", "Type"]], on="ID_norm", how="left")
merged = merged[merged["CDR3"].notna()].copy()
print(f" Structures: {len(merged)}")

# ============================================================
# 2. PDB helpers
# ============================================================
_PDB_FILE_MAP = {}
for _f in os.listdir(PDB_DIR):
    if _f.endswith(".pdb"):
        _base = _f[:-4]
        _path = os.path.join(PDB_DIR, _f)
        _PDB_FILE_MAP[_base] = _path
        _norm = _base.replace("\uf07c", "|")
        if _norm != _base:
            _PDB_FILE_MAP[_norm] = _path

def find_pdb_path(seq_id):
    if seq_id in _PDB_FILE_MAP:
        return _PDB_FILE_MAP[seq_id]
    variants = [seq_id, seq_id.replace("|", ""), seq_id.replace("\uf07c", "|")]
    if seq_id.startswith("pdb|"):
        parts = seq_id.split("|")
        if len(parts) >= 3:
            variants.append(f"{parts[1]}-{parts[2]}")
            variants.append(parts[1])
    elif seq_id.startswith("tr|") or seq_id.startswith("sp|"):
        parts = seq_id.split("|")
        if len(parts) >= 2:
            variants.append(parts[1])
    for v in variants:
        if v in _PDB_FILE_MAP:
            return _PDB_FILE_MAP[v]
        path = os.path.join(PDB_DIR, f"{v}.pdb")
        if os.path.exists(path):
            return path
    return None

def extract_pdb_ca(pdb_path):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("vnar", pdb_path)
    coords, resnames = [], []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.get_id()[0] != ' ':
                    continue
                if "CA" not in residue:
                    continue
                resname = residue.get_resname().strip()
                coords.append(residue["CA"].get_coord())
                resnames.append(THREE_TO_ONE.get(resname, "X"))
    return np.array(coords), resnames

def find_cdr3_indices(pdb_seq, cdr3_seq):
    pdb_str = "".join(pdb_seq)
    cdr3_str = str(cdr3_seq).strip().upper()
    pos = pdb_str.find(cdr3_str)
    if pos >= 0:
        return list(range(pos, pos + len(cdr3_str)))
    return None

# ============================================================
# 3. Feature computation - v8c (15 features)
# ============================================================
def fit_plane_normal_oriented(fw_coords, cdr3_coords):
    """Fit fw plane, orient normal toward CDR3 centroid."""
    centroid = fw_coords.mean(axis=0)
    centered = fw_coords - centroid
    _, _, vh = np.linalg.svd(centered)
    normal = vh[-1]
    normal = normal / np.linalg.norm(normal)
    if np.dot(normal, cdr3_coords.mean(axis=0) - centroid) < 0:
        normal = -normal
    return normal, centroid

def compute_features_v8c(cdr3_coords, fw_coords):
    n = len(cdr3_coords)
    if n < 4:
        return None

    # ---- Scale features (4) ----
    end_to_end = np.linalg.norm(cdr3_coords[-1] - cdr3_coords[0])
    diffs = np.diff(cdr3_coords, axis=0)
    contour_length = np.sum(np.linalg.norm(diffs, axis=1))
    centroid = cdr3_coords.mean(axis=0)
    rg = np.sqrt(np.mean(np.sum((cdr3_coords - centroid)**2, axis=1)))

    # ---- Framework plane ----
    if len(fw_coords) >= 3:
        normal, fw_centroid = fit_plane_normal_oriented(fw_coords, cdr3_coords)
    else:
        normal = np.array([0, 0, 1])
        fw_centroid = cdr3_coords[0]

    # ---- Shape features (5) ----
    # Protrusion: max absolute distance from fw plane
    proj_all = np.dot(cdr3_coords - fw_centroid, normal)
    protrusion_height = np.max(np.abs(proj_all))

    # Max width: max perpendicular distance from end-to-end axis (3D)
    axis = cdr3_coords[-1] - cdr3_coords[0]
    axis_norm = np.linalg.norm(axis)
    if axis_norm > 1e-6:
        axis = axis / axis_norm
        rel = cdr3_coords - cdr3_coords[0]
        proj_axis = np.dot(rel, axis)
        perp = rel - np.outer(proj_axis, axis)
        max_width = np.max(np.linalg.norm(perp, axis=1))
    else:
        max_width = np.nan

    extension_ratio = contour_length / end_to_end if end_to_end > 1e-6 else np.nan
    aspect_ratio = max_width / end_to_end if end_to_end > 1e-6 else np.nan

    # Mean local curvature
    curvatures = []
    for i in range(1, n - 1):
        v1 = cdr3_coords[i] - cdr3_coords[i-1]
        v2 = cdr3_coords[i+1] - cdr3_coords[i]
        n1c, n2c = np.linalg.norm(v1), np.linalg.norm(v2)
        if n1c > 1e-8 and n2c > 1e-8:
            cos_a = np.clip(np.dot(v1, v2) / (n1c * n2c), -1.0, 1.0)
            curvatures.append(np.arccos(cos_a))
    curvature_mean = np.mean(curvatures) if curvatures else 0

    # ---- Orientation features (2) ----
    # Midpoint direction: signed height at loop center residue
    midpoint_direction = proj_all[n // 2]

    # Tilt angle: angle between N->C vector and fw normal
    nc_vector = cdr3_coords[-1] - cdr3_coords[0]
    nc_len = np.linalg.norm(nc_vector)
    if nc_len > 1e-6:
        tilt_angle = np.arccos(np.clip(np.dot(nc_vector / nc_len, normal), -1, 1))
    else:
        tilt_angle = 0

    # ---- NEW: Loop conformation features (4) ----
    # 1. Planarity: SVD of CDR3 coords, 3rd PC variance ratio
    cdr3_centered = cdr3_coords - cdr3_coords.mean(axis=0)
    _, s_vals, vh_cdr3 = np.linalg.svd(cdr3_centered)
    var_explained = s_vals**2
    planarity = var_explained[2] / var_explained.sum()

    # 2. Plane angle: angle between CDR3 plane normal and fw plane normal
    loop_normal = vh_cdr3[2]
    loop_normal = loop_normal / np.linalg.norm(loop_normal)
    cos_plane = np.clip(np.abs(np.dot(loop_normal, normal)), 0, 1)
    plane_angle = np.degrees(np.arccos(cos_plane))

    # 3. Tip deviation: lateral displacement of tip projection from anchor midpoint
    tip_idx = np.argmax(np.abs(proj_all))
    tip_proj = (cdr3_coords[tip_idx] - fw_centroid) - proj_all[tip_idx] * normal
    anchor_mid_proj = ((cdr3_coords[0] + cdr3_coords[-1]) / 2 - fw_centroid)
    anchor_mid_proj = anchor_mid_proj - np.dot(anchor_mid_proj, normal) * normal
    tip_deviation = np.linalg.norm(tip_proj - anchor_mid_proj)

    # 4. H_com: signed height of CDR3 centroid above fw plane
    H_com = np.dot(centroid - fw_centroid, normal)

    return {
        # Scale (4)
        "n_residues": n,
        "end_to_end": end_to_end,
        "contour_length": contour_length,
        "radius_of_gyration": rg,
        # Shape (5)
        "protrusion_height": protrusion_height,
        "max_width": max_width,
        "extension_ratio": extension_ratio,
        "aspect_ratio": aspect_ratio,
        "curvature_mean": curvature_mean,
        # Orientation (2)
        "midpoint_direction": midpoint_direction,
        "tilt_angle": tilt_angle,
        # NEW Loop conformation (4)
        "planarity": planarity,
        "plane_angle": plane_angle,
        "tip_deviation": tip_deviation,
        "H_com": H_com,
    }

# ============================================================
# 4. Main loop
# ============================================================
print("\n[1] Computing v8c features (15D curated)...")
records = []
success = fail = 0
for _, row in merged.iterrows():
    seq_id = row["ID"]
    cdr3_seq = str(row["CDR3"]).strip().upper()
    cdr3_len = len(cdr3_seq)
    seq_type = row.get("Type", "Unknown")
    pdb_path = find_pdb_path(seq_id)
    if not pdb_path:
        fail += 1; continue
    coords, resnames = extract_pdb_ca(pdb_path)
    if len(coords) == 0:
        fail += 1; continue
    cdr3_indices = find_cdr3_indices(resnames, cdr3_seq)
    if not cdr3_indices:
        fail += 1; continue

    start, end = cdr3_indices[0], cdr3_indices[-1]
    fw_indices = list(range(max(0, start - 8), start)) + list(range(end + 1, min(len(coords), end + 9)))
    if len(fw_indices) < 6:
        fw_indices = [i for i in range(len(coords)) if i not in set(cdr3_indices)]

    cdr3_coords = coords[cdr3_indices]
    fw_coords = coords[fw_indices] if fw_indices else coords[:10]
    feats = compute_features_v8c(cdr3_coords, fw_coords)
    if feats is None:
        fail += 1; continue
    feats["ID"] = seq_id
    feats["Type"] = seq_type
    feats["CDR3"] = cdr3_seq
    feats["CDR3_Length"] = cdr3_len
    records.append(feats)
    success += 1

print(f" Success: {success}, Failed: {fail}")

all_feature_cols = [
    "n_residues", "end_to_end", "contour_length", "radius_of_gyration",
    "protrusion_height", "max_width", "extension_ratio", "aspect_ratio",
    "curvature_mean", "midpoint_direction", "tilt_angle",
    "planarity", "plane_angle", "tip_deviation", "H_com",
]

df = pd.DataFrame(records)
print(f" Feature matrix: {len(df)} x {len(all_feature_cols)}")

df.to_csv(os.path.join(OUT_DIR, "geometry_features_v8c_raw.csv"), index=False)

# ============================================================
# 5. Feature correlation check
# ============================================================
print("\n[2] Feature correlation matrix (checking for redundancy)...")
corr = df[all_feature_cols].corr()
# Find highly correlated pairs (|r| > 0.85)
high_corr = []
for i in range(len(all_feature_cols)):
    for j in range(i+1, len(all_feature_cols)):
        r = corr.iloc[i, j]
        if abs(r) > 0.85:
            high_corr.append((all_feature_cols[i], all_feature_cols[j], r))
if high_corr:
    print("  WARNING: High correlations (|r| > 0.85):")
    for f1, f2, r in high_corr:
        print(f"    {f1} <-> {f2}: r={r:.3f}")
else:
    print("  OK: No high correlations (|r| > 0.85)")

# ============================================================
# 6. Clustering
# ============================================================
print("\n[3] Clustering...")
X_raw = df[all_feature_cols].values
X_scaled = StandardScaler().fit_transform(X_raw)

pca = PCA(n_components=2, random_state=42)
X_vis = pca.fit_transform(X_scaled)
df["PC1"] = X_vis[:, 0]
df["PC2"] = X_vis[:, 1]

Z = linkage(pdist(X_scaled, metric="euclidean"), method="ward")

# ============================================================
# 7. K=3~8 evaluation
# ============================================================
print("\n[4] K=3~8 evaluation...")
results = []
for k in range(3, 9):
    labels = fcluster(Z, t=k, criterion="maxclust")
    sil = silhouette_score(X_scaled, labels)
    db = davies_bouldin_score(X_scaled, labels)
    ch = calinski_harabasz_score(X_scaled, labels)

    df_t = df.copy()
    df_t["label"] = labels
    medians = {c: df_t[df_t["label"] == c]["protrusion_height"].median() for c in range(1, k+1)}
    best_c = max(medians, key=medians.get)
    sub = df_t[df_t["label"] == best_c]
    n_droop = (sub["protrusion_height"] < 5.0).sum()
    counts = Counter(labels)

    print(f"  K={k}: Sil={sil:.3f}, DB={db:.3f}, CH={ch:.1f}, "
          f"best_C={best_c}(n={len(sub)}, ph={sub['protrusion_height'].min():.1f}-{sub['protrusion_height'].max():.1f}), "
          f"drooping={n_droop}, sizes={sorted(counts.values())}")
    results.append({"K": k, "Silhouette": sil, "Davies_Bouldin": db, "CH": ch,
                    "n_drooping": n_droop})

pd.DataFrame(results).to_csv(os.path.join(OUT_DIR, "k_optimization_v8c.csv"), index=False)

# ============================================================
# 8. Final K=4,5,6
# ============================================================
print("\n[5] Final clustering...")
for k in [3, 4, 5, 6]:
    col_name = f"HC{k}"
    df[col_name] = fcluster(Z, t=k, criterion="maxclust")
    df[col_name] = df[col_name].apply(lambda x: f"Cluster {x}")

for k in [3, 4, 5, 6]:
    col_name = f"HC{k}"
    print(f"\n K={k} cluster summary:")
    for c in sorted(df[col_name].unique()):
        sub = df[df[col_name] == c]
        ph = sub["protrusion_height"]
        pl = sub["planarity"]
        print(f"  {c}: n={len(sub):>3d}, ph={ph.min():.1f}-{ph.max():.1f} (med={ph.median():.1f}), "
              f"planarity_med={pl.median():.3f}, droop(<5A)={(ph<5).sum()}")

# ============================================================
# 9. Visualization (NO red circles, clean for publication)
# ============================================================
print("\n[6] Generating figures...")

for k in [3, 4, 5, 6]:
    col_name = f"HC{k}"
    clusters_sorted = sorted(df[col_name].unique(), key=lambda x: int(x.split(" ")[1]))

    # --- PCA scatter ---
    fig, ax = plt.subplots(figsize=(8, 7))
    for c in clusters_sorted:
        sub = df[df[col_name] == c]
        ax.scatter(sub["PC1"], sub["PC2"], s=60, alpha=0.7,
                   label=c.replace("Cluster ", "C"), edgecolors="w", linewidth=0.5)
    ax.set_title(f"PCA Structural Space of CDR3 Geometry (k={k})", fontsize=14, fontweight='bold')
    ax.set_xlabel("PC1", fontsize=16, fontweight='bold')
    ax.set_ylabel("PC2", fontsize=16, fontweight='bold')
    ax.tick_params(labelsize=12)
    ax.legend(loc="lower left", frameon=True, edgecolor="#CCCCCC",
              fontsize=9, prop=dict(weight='bold'))
    for spine in ax.spines.values():
        spine.set_linewidth(2); spine.set_color('black')
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, f"fig_v8c_pca_k{k}.png"), dpi=300)
    plt.close()
    print(f"  K={k}: PCA plot saved")

    # --- All features boxplot (Z-score) ---
    df_melt = df.melt(id_vars=[col_name], value_vars=all_feature_cols,
                      var_name="Feature", value_name="Value")
    df_melt["Z-score (Scaled)"] = df_melt.groupby("Feature")["Value"].transform(
        lambda x: (x - x.mean()) / x.std())

    fig, ax = plt.subplots(figsize=(16, 7))
    sns.boxplot(data=df_melt, x="Feature", y="Z-score (Scaled)", hue=col_name,
                palette="Set2", width=0.7, fliersize=3, ax=ax)
    ax.axhline(0, color="gray", linestyle="--", alpha=0.5)
    ax.set_title(f"Characterization of CDR3 Geometric Clusters across 15D Features (k={k})",
                 fontsize=14, fontweight='bold')
    ax.set_xlabel("Geometric Features", fontsize=16, fontweight='bold')
    ax.set_ylabel("Relative Feature Value (Z-score)", fontsize=16, fontweight='bold')
    plt.xticks(rotation=30, ha="right", fontsize=11, fontweight='bold')
    plt.yticks(fontsize=11, fontweight='bold')
    ax.legend(loc="upper right", frameon=True, edgecolor="#CCCCCC", fontsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(2); spine.set_color('black')
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, f"fig_v8c_features_boxplot_k{k}.png"), dpi=300)
    plt.close()
    print(f"  K={k}: Feature boxplot saved")

# --- Planarity vs Protrusion scatter (K=5 only, clean) ---
fig, ax = plt.subplots(figsize=(8, 6))
col_name = "HC5"
for c in sorted(df[col_name].unique(), key=lambda x: int(x.split(" ")[1])):
    sub = df[df[col_name] == c]
    ax.scatter(sub["protrusion_height"], sub["planarity"], s=50, alpha=0.7,
               label=c.replace("Cluster ", "C"), edgecolors="w", linewidth=0.5)
ax.set_xlabel("Protrusion Height (\u00c5)", fontsize=14, fontweight='bold')
ax.set_ylabel("Planarity (SVD 3rd PC variance ratio)", fontsize=14, fontweight='bold')
ax.set_title("Planarity vs Protrusion Height (k=5)", fontsize=14, fontweight='bold')
ax.legend(loc="upper left", frameon=True, edgecolor="#CCCCCC",
          fontsize=10, prop=dict(weight='bold'))
ax.tick_params(labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(2); spine.set_color('black')
plt.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig_v8c_planarity_vs_protrusion.png"), dpi=300)
plt.close()
print("  Planarity vs Protrusion scatter saved")

# --- K optimization curves ---
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
ks = [r["K"] for r in results]
axes[0].plot(ks, [r["Silhouette"] for r in results], 'bo-', linewidth=2, markersize=8)
axes[0].set_xlabel("K", fontsize=14, fontweight='bold')
axes[0].set_ylabel("Silhouette Score", fontsize=14, fontweight='bold')
axes[0].set_title("Silhouette (higher=better)", fontsize=12, fontweight='bold')
axes[0].axvline(x=5, color='gray', linestyle='--', alpha=0.5)

axes[1].plot(ks, [r["Davies_Bouldin"] for r in results], 'rs-', linewidth=2, markersize=8)
axes[1].set_xlabel("K", fontsize=14, fontweight='bold')
axes[1].set_ylabel("Davies-Bouldin Index", fontsize=14, fontweight='bold')
axes[1].set_title("Davies-Bouldin (lower=better)", fontsize=12, fontweight='bold')
axes[1].axvline(x=5, color='gray', linestyle='--', alpha=0.5)

axes[2].plot(ks, [r["CH"] for r in results], 'g^-', linewidth=2, markersize=8)
axes[2].set_xlabel("K", fontsize=14, fontweight='bold')
axes[2].set_ylabel("CH Index", fontsize=14, fontweight='bold')
axes[2].set_title("Calinski-Harabasz (higher=better)", fontsize=12, fontweight='bold')
axes[2].axvline(x=5, color='gray', linestyle='--', alpha=0.5)

for ax in axes:
    ax.tick_params(labelsize=11)
    for spine in ax.spines.values():
        spine.set_linewidth(1.5); spine.set_color('black')
plt.suptitle("K Optimization (v8c curated 15D)", fontsize=14, fontweight='bold', y=1.0)
plt.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig_v8c_k_optimization.png"), dpi=300)
plt.close()
print("  K optimization plot saved")

# ============================================================
# 10. Save
# ============================================================
print("\n[7] Saving final data...")
id_cols = ["ID", "Type", "CDR3", "CDR3_Length", "PC1", "PC2"]
cluster_cols = [f"HC{k}" for k in [3, 4, 5, 6]]
df_final = df[id_cols + all_feature_cols + cluster_cols]
final_csv = os.path.join(OUT_DIR, "geometry_features_v8c_with_clusters.csv")
df_final.to_csv(final_csv, index=False)
print(f" [OK] Saved: {final_csv}")

print("\n" + "=" * 60)
print("DONE!")
print("=" * 60)