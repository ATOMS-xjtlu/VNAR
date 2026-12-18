"""Map a predicted VNAR model onto the fixed native HC1-HC5 reference.

Requires a PDB structure and the complete annotated CDR3 sequence. Sequence-only
input cannot determine these structure-based HC groups. The reference is embedded.
Read README_HC_mapping.md for single-model and batch examples. PCA is not used.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
try:
    import numpy as np
except ImportError:
    raise SystemExit("NumPy is required. Install it with: python -m pip install numpy")

__version__ = "1.0.0"

ORIGINAL_REFERENCE_SHA256 = '4bd1c10e321ea1d822943b2c7fa97b494818382b4310263b132b8615a023a526'

FROZEN_REFERENCE = json.loads(r'''{
  "reference_version": "VNAR_v8c_15D_HC5_2026-12-13",
  "reference_n": 188,
  "feature_order": [
    "n_residues",
    "end_to_end",
    "contour_length",
    "radius_of_gyration",
    "protrusion_height",
    "max_width",
    "extension_ratio",
    "aspect_ratio",
    "curvature_mean",
    "midpoint_direction",
    "tilt_angle",
    "planarity",
    "plane_angle",
    "tip_deviation",
    "H_com"
  ],
  "cluster_names": [
    "HC1",
    "HC2",
    "HC3",
    "HC4",
    "HC5"
  ],
  "cluster_sizes": [
    32,
    113,
    20,
    5,
    18
  ],
  "scaler": {
    "mean": [
      16.898936170212767,
      5.090437242553191,
      60.40587101063829,
      7.3652678351063825,
      6.86147967074468,
      18.86870477287234,
      12.734783851595745,
      4.023763847553192,
      1.1789319324468084,
      3.3036518436968083,
      1.8899654931382979,
      0.06770806392127661,
      55.93362360904255,
      14.982315140957446,
      1.9521473650744678
    ],
    "scale": [
      3.593048687154988,
      2.1621696706967954,
      13.619119689647789,
      1.1679877984145182,
      2.008970808064466,
      5.068270307423424,
      3.6034357046438905,
      1.2940171891804435,
      0.07168618983099379,
      2.7131524203595028,
      0.41155351010260993,
      0.042438921584541475,
      20.220383389192232,
      5.84945331365137,
      0.9847053995302189
    ],
    "variance": [
      12.909998868266182,
      4.674977684881089,
      185.4804211209521,
      1.364195497245193,
      4.035963707655194,
      25.687363909109926,
      12.984748877502412,
      1.6744804858944558,
      0.005138909812485277,
      7.361196056102628,
      0.16937629167777907,
      0.0018010620652588604,
      408.8639044059211,
      34.21610406858699,
      0.9696447238639679
    ],
    "variance_ddof": 0,
    "fit_group": "Native only"
  },
  "centroids_standardized": [
    [
      1.0631121819871023,
      -0.1845423146415717,
      1.0602857512764212,
      1.0363686945503723,
      1.0861782009205274,
      0.9309207524837498,
      0.9204964585269471,
      0.8417425418913205,
      0.2891623299698569,
      1.1051758081493548,
      0.06756487444310542,
      -0.22646823437491573,
      0.14172004640323135,
      0.9469809932690574,
      0.6030065488584841
    ],
    [
      -0.15905783407201868,
      -0.17873401995409766,
      -0.16079708101242596,
      0.019179573110183572,
      -0.23920640155409634,
      0.27884270817366097,
      -0.07920652756590744,
      0.26515165434689014,
      -0.29790977269057595,
      -0.2746226423235485,
      0.3991422102491761,
      -0.27351515891680306,
      0.021315305023365143,
      0.24824868250895274,
      -0.07138327437340192
    ],
    [
      0.8769889038943907,
      -0.36839603910293245,
      0.8901833867116297,
      -0.6536038827996833,
      0.8570042841558658,
      -1.2689447006116517,
      1.1545442292872545,
      -0.870994544722409,
      1.3520993762076745,
      0.6839503242163261,
      -2.0994658250463516,
      2.4610506329823334,
      -0.4613039515377447,
      -1.70774711076749,
      0.06364085436662524
    ],
    [
      0.02812759820052868,
      4.48292059999303,
      0.026133494489533438,
      1.6762873957684667,
      -0.9335738096421838,
      -1.537139820948678,
      -2.2435738873255966,
      -2.345910130819667,
      -0.4328269157554452,
      -0.6754075627841054,
      -0.4463572503427251,
      -0.8523056800399942,
      -1.5714137223543456,
      -0.23055507389212826,
      -0.3885484280445711
    ],
    [
      -1.873692813463315,
      0.614200894746491,
      -1.8718560607289736,
      -1.7022471838839583,
      -1.1221997604861296,
      -1.5685609436737387,
      -1.7988091226128828,
      -1.5415809296207983,
      -0.025957955020902604,
      -0.8130686638124638,
      -0.16911349931642247,
      -0.3780715445472618,
      0.5633042605546112,
      -1.2804319624061689,
      -0.5866652503548155
    ]
  ],
  "cluster_radius_p95": [
    4.702498392977235,
    3.849642323556682,
    3.030004858025956,
    6.042046066119832,
    5.608849027483875
  ],
  "ambiguity_margin_threshold": 0.5,
  "source_descriptor_sha256": "a562ab220dadc0919401baddc7ae1128456ac2a1ba3e85668381c972fa064434"
}''')

SELF_TESTS = json.loads(r'''[
  {
    "ID": "WIO19324.1",
    "features": {
      "n_residues": 11.0,
      "end_to_end": 4.531562,
      "contour_length": 37.90757,
      "radius_of_gyration": 5.4662,
      "protrusion_height": 6.543764,
      "max_width": 14.159592,
      "extension_ratio": 8.365232,
      "aspect_ratio": 3.1246603,
      "curvature_mean": 1.1991471,
      "midpoint_direction": 3.8839674,
      "tilt_angle": 2.1583593,
      "planarity": 0.055870738,
      "plane_angle": 63.738968,
      "tip_deviation": 12.087648,
      "H_com": 2.042317
    },
    "expected_HC": "HC5",
    "expected_distance": 2.4921430183824946
  },
  {
    "ID": "WIO19361.1",
    "features": {
      "n_residues": 15.0,
      "end_to_end": 4.451413,
      "contour_length": 53.143127,
      "radius_of_gyration": 7.019583,
      "protrusion_height": 8.235142,
      "max_width": 19.445694,
      "extension_ratio": 11.938484,
      "aspect_ratio": 4.3684316,
      "curvature_mean": 1.0235913,
      "midpoint_direction": 4.1615744,
      "tilt_angle": 2.1446426,
      "planarity": 0.055145193,
      "plane_angle": 62.667973,
      "tip_deviation": 15.339279,
      "H_com": 2.7725477
    },
    "expected_HC": "HC2",
    "expected_distance": 2.4756740248008535
  },
  {
    "ID": "WIO19403.1",
    "features": {
      "n_residues": 16.0,
      "end_to_end": 4.462134,
      "contour_length": 56.78648,
      "radius_of_gyration": 7.51996,
      "protrusion_height": 8.080204,
      "max_width": 21.471931,
      "extension_ratio": 12.726306,
      "aspect_ratio": 4.812032,
      "curvature_mean": 1.01826,
      "midpoint_direction": 4.4480104,
      "tilt_angle": 2.1537168,
      "planarity": 0.045182157,
      "plane_angle": 50.637814,
      "tip_deviation": 18.87226,
      "H_com": 3.043025
    },
    "expected_HC": "HC2",
    "expected_distance": 2.6401472723241994
  }
]''')

FEATURES = [
    "n_residues", "end_to_end", "contour_length", "radius_of_gyration",
    "protrusion_height", "max_width", "extension_ratio", "aspect_ratio",
    "curvature_mean", "midpoint_direction", "tilt_angle", "planarity",
    "plane_angle", "tip_deviation", "H_com",
]

THREE_TO_ONE = dict(zip(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCQEGHILKMFPSTWYV"))

def compute_features(cdr3, framework):
    """Original v8c geometry, including mixed radians/degrees conventions."""
    n = len(cdr3)
    if n < 4 or len(framework) < 3:
        raise ValueError("Need >=4 CDR3 CA atoms and >=3 framework CA atoms")
    end_to_end = np.linalg.norm(cdr3[-1] - cdr3[0])
    diffs = np.diff(cdr3, axis=0)
    contour_length = np.sum(np.linalg.norm(diffs, axis=1))
    centroid = cdr3.mean(axis=0)
    rg = np.sqrt(np.mean(np.sum((cdr3 - centroid) ** 2, axis=1)))
    fw_centroid = framework.mean(axis=0)
    _, _, fw_vh = np.linalg.svd(framework - fw_centroid)
    normal = fw_vh[-1] / np.linalg.norm(fw_vh[-1])
    if np.dot(normal, centroid - fw_centroid) < 0:
        normal = -normal
    proj_all = np.dot(cdr3 - fw_centroid, normal)
    protrusion_height = np.max(np.abs(proj_all))
    axis = cdr3[-1] - cdr3[0]
    if end_to_end <= 1e-6:
        raise ValueError("Degenerate CDR3 anchor axis")
    axis = axis / end_to_end
    rel = cdr3 - cdr3[0]
    perp = rel - np.outer(np.dot(rel, axis), axis)
    max_width = np.max(np.linalg.norm(perp, axis=1))
    curvatures = []
    for i in range(1, n - 1):
        v1, v2 = cdr3[i] - cdr3[i - 1], cdr3[i + 1] - cdr3[i]
        a, b = np.linalg.norm(v1), np.linalg.norm(v2)
        if a > 1e-8 and b > 1e-8:
            curvatures.append(np.arccos(np.clip(np.dot(v1, v2) / (a * b), -1., 1.)))
    curvature_mean = np.mean(curvatures) if curvatures else 0.
    tilt_angle = np.arccos(np.clip(np.dot((cdr3[-1] - cdr3[0]) / end_to_end, normal), -1., 1.))
    _, s, loop_vh = np.linalg.svd(cdr3 - centroid)
    variances = s ** 2
    if variances.sum() == 0:
        raise ValueError("Degenerate CDR3 point cloud")
    planarity = variances[2] / variances.sum()
    loop_normal = loop_vh[2] / np.linalg.norm(loop_vh[2])
    plane_angle = np.degrees(np.arccos(np.clip(np.abs(np.dot(loop_normal, normal)), 0., 1.)))
    tip = int(np.argmax(np.abs(proj_all)))
    tip_proj = cdr3[tip] - fw_centroid - proj_all[tip] * normal
    anchor_mid = (cdr3[0] + cdr3[-1]) / 2 - fw_centroid
    anchor_proj = anchor_mid - np.dot(anchor_mid, normal) * normal
    values = [n, end_to_end, contour_length, rg, protrusion_height, max_width,
              contour_length / end_to_end, max_width / end_to_end, curvature_mean,
              proj_all[n // 2], tilt_angle, planarity, plane_angle,
              np.linalg.norm(tip_proj - anchor_proj), np.dot(centroid - fw_centroid, normal)]
    if not np.isfinite(values).all():
        raise ValueError("Non-finite geometry descriptor")
    return dict(zip(FEATURES, values))


def read_structure(path, chain_id="", model_index=0):
    """Read one PDB model/chain, preserving insertion codes and CA altLoc rules."""
    path = Path(path)
    if path.suffix.lower() in {".cif", ".mmcif"}:
        raise ValueError("Convert mmCIF to PDB before running this script")
    models, current, explicit_models = [], None, False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("MODEL "):
            if models and not explicit_models:
                raise ValueError("Mixed implicit and explicit PDB models")
            explicit_models = True
            current = {}
            models.append(current)
            continue
        if line.startswith("ENDMDL"):
            current = None
            continue
        if not line.startswith("ATOM  "):
            continue
        if current is None:
            if explicit_models:
                continue
            current = {}
            models.append(current)
        key = (line[21:22].strip(), line[22:26].strip(), line[26:27].strip(), line[12:16].strip())
        occupancy = float(line[54:60].strip() or "0")
        if not np.isfinite(occupancy):
            raise ValueError("Non-finite ATOM occupancy")
        altloc = line[16:17]
        priority = (occupancy, altloc in {" ", "A"})
        if key not in current or priority > current[key][0]:
            current[key] = (priority, line)
    if not 0 <= model_index < len(models):
        raise ValueError("model_index outside PDB model range, or no ATOM CA coordinates")
    model = models[model_index]
    chains = sorted({key[0] for key in model})
    if chain_id == ".":
        chain_id = ""
    elif not chain_id:
        if len(chains) != 1:
            raise ValueError("Specify --chain / chain_id for a multichain PDB")
        chain_id = chains[0]
    if chain_id not in chains:
        raise ValueError("Requested chain is absent from the selected PDB model")
    sequence, coords, residue_ids, scores, all_atom_scores = [], [], [], [], []
    for (chain, number, insertion, atom_name), (_, line) in model.items():
        if chain != chain_id:
            continue
        try:
            score = float(line[60:66])
        except ValueError:
            score = float("nan")
        all_atom_scores.append(score)
        if atom_name != "CA":
            continue
        residue_name = line[17:20].strip()
        if residue_name not in THREE_TO_ONE:
            raise ValueError("Non-standard residue in selected CA chain: " + residue_name)
        sequence.append(THREE_TO_ONE[residue_name])
        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        residue_ids.append(number + insertion)
        scores.append(score)
    coordinates = np.asarray(coords, dtype=np.float32)
    if not len(coordinates) or not np.isfinite(coordinates).all():
        raise ValueError("Selected CA coordinates are empty or non-finite")
    return dict(sequence="".join(sequence), coords=coordinates, residue_ids=residue_ids,
                ca_bfactors=np.asarray(scores, dtype=np.float64), atom_bfactors=np.asarray(all_atom_scores, dtype=np.float64), chain_id=chain_id or ".",
                model_index=model_index, pdb_sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def clean_sequence(value):
    sequence = "".join(str(value).split()).upper()
    if not sequence or any(letter not in "ACDEFGHIKLMNPQRSTVWY" for letter in sequence):
        raise ValueError("Sequences must contain only the 20 standard amino-acid letters")
    return sequence


def extract_model_features(structure, cdr3_sequence):
    cdr3_sequence = clean_sequence(cdr3_sequence)
    if len(cdr3_sequence) < 4:
        raise ValueError("CDR3 must contain at least four residues")
    sequence = structure["sequence"]
    start = sequence.find(cdr3_sequence)
    if start < 0:
        raise ValueError("Exact annotated CDR3 is absent from the selected CA chain")
    if sequence.find(cdr3_sequence, start + 1) >= 0:
        raise ValueError("Annotated CDR3 occurs more than once in the selected CA chain")
    stop = start + len(cdr3_sequence)
    coordinates = structure["coords"]
    fw = list(range(max(0, start - 8), start)) + list(range(stop, min(len(coordinates), stop + 8)))
    fallback = len(fw) < 6
    if fallback:
        fw = [i for i in range(len(coordinates)) if not start <= i < stop]
    if len(fw) < 3:
        raise ValueError("Fewer than three framework CA atoms are available")
    # The original valid models are nondegenerate. Reject undefined planes in new inputs.
    for name, points in [("framework", coordinates[fw]), ("CDR3", coordinates[start:stop])]:
        singular_values = np.linalg.svd(points - points.mean(axis=0), compute_uv=False)
        if len(singular_values) < 2 or singular_values[0] <= 1e-8 or singular_values[1] <= max(1e-8, singular_values[0] * 1e-7):
            raise ValueError("Degenerate " + name + " point cloud; a plane cannot be defined")
    features = compute_features(coordinates[start:stop], coordinates[fw])
    meta = dict(CDR3=cdr3_sequence, CDR3_Length=len(cdr3_sequence), chain_id=structure["chain_id"],
                model_index=structure["model_index"], cdr3_start_pdb=structure["residue_ids"][start],
                cdr3_end_pdb=structure["residue_ids"][stop - 1], framework_ca_count=len(fw),
                framework_fallback=fallback, pdb_sha256=structure["pdb_sha256"])
    return features, meta, (start, stop)


def map_features(features):
    vector = np.asarray([features[name] for name in FEATURES], dtype=np.float64)
    if not np.isfinite(vector).all():
        raise ValueError("All 15 descriptors must be finite")
    ref = FROZEN_REFERENCE
    z = (vector - np.asarray(ref["scaler"]["mean"])) / np.asarray(ref["scaler"]["scale"])
    distances = np.linalg.norm(np.asarray(ref["centroids_standardized"]) - z, axis=1)
    order = np.argsort(distances, kind="stable")
    first, second = int(order[0]), int(order[1])
    radius = ref["cluster_radius_p95"][first]
    margin = float(distances[second] - distances[first])
    outside = bool(distances[first] > radius)
    ambiguous = margin < ref["ambiguity_margin_threshold"]
    result = dict(HC_cluster=ref["cluster_names"][first], HC5_label="Cluster " + str(first + 1),
                  distance_nearest=float(distances[first]), second_HC=ref["cluster_names"][second],
                  distance_second=float(distances[second]), distance_margin=margin,
                  reference_radius_p95=radius, within_reference_radius=not outside,
                  ambiguous_margin_lt_0_5=ambiguous,
                  projection_status="outside_reference_radius" if outside else (
                      "within_radius_ambiguous" if ambiguous else "within_reference_radius"))
    result.update({"distance_" + name: float(distance) for name, distance in zip(ref["cluster_names"], distances)})
    return result


def confidence_for_record(row, structure, cdr3_range, from_bfactor):
    scores = [row.get("global_plddt"), row.get("cdr3_plddt")]
    supplied = [value is not None and str(value).strip() != "" for value in scores]
    if from_bfactor:
        if any(supplied):
            raise ValueError("Choose explicit confidence scores or --plddt-in-bfactor; do not combine them")
        atom_scores = structure["atom_bfactors"]
        ca_scores = structure["ca_bfactors"]
        if not np.isfinite(atom_scores).all() or np.any(atom_scores < 0) or np.any(atom_scores > 100):
            raise ValueError("Declared ATOM pLDDT values must all be finite and within 0-100")
        start, stop = cdr3_range
        global_score, cdr3_score = float(atom_scores.mean()), float(ca_scores[start:stop].mean())
        source = "selected-chain all-ATOM mean and CDR3 CA mean; B-factors explicitly declared as pLDDT"
    else:
        if not all(supplied):
            raise ValueError("Provide global_plddt and cdr3_plddt, or explicitly select --plddt-in-bfactor")
        global_score, cdr3_score = map(float, scores)
        source = "explicit predictor confidence values"
    for name, value, minimum in [("global_plddt", global_score, 70.), ("cdr3_plddt", cdr3_score, 60.)]:
        if not np.isfinite(value) or not minimum <= value <= 100.:
            raise ValueError(name + " must be finite and within [" + str(int(minimum)) + ",100] to pass QC")
    return dict(global_plddt=global_score, cdr3_plddt=cdr3_score, qc_passed=True, confidence_source=source)


def read_fasta(path):
    records, name, parts = [], None, []
    for line in Path(path).read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, clean_sequence("".join(parts))))
            header = line[1:].strip().split()
            if not header:
                raise ValueError("FASTA identifier cannot be empty")
            name, parts = header[0], []
        else:
            if name is None:
                raise ValueError("FASTA must begin with a nonempty >identifier line")
            parts.append(line)
    if name is not None:
        records.append((name, clean_sequence("".join(parts))))
    if len(records) != 1:
        raise ValueError("--fasta requires exactly one FASTA record; use --manifest for a library")
    return records[0]


def write_csv(path, rows, columns):
    with Path(path).open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def self_test():
    for case in SELF_TESTS:
        result = map_features(case["features"])
        if result["HC_cluster"] != case["expected_HC"] or abs(result["distance_nearest"] - case["expected_distance"]) > 1e-6:
            raise ValueError("Embedded-reference self-test failed for " + case["ID"])
    print("PASS: all " + str(len(SELF_TESTS)) + " embedded descriptor examples reproduce their saved HC assignments.")
    print("The 188-native reference parameters are embedded; no external reference table or JSON is required.")
    return 0


RESULT_COLUMNS = ["ID", "HC_cluster", "HC5_label", "CDR3", "CDR3_Length", "sequence_full_length",
                  "global_plddt", "cdr3_plddt", "qc_passed"] + FEATURES + [
    "distance_nearest", "second_HC", "distance_second", "distance_margin", "reference_radius_p95",
    "within_reference_radius", "ambiguous_margin_lt_0_5", "projection_status",
    "distance_HC1", "distance_HC2", "distance_HC3", "distance_HC4", "distance_HC5",
    "chain_id", "model_index", "cdr3_start_pdb", "cdr3_end_pdb", "framework_ca_count",
    "framework_fallback", "confidence_source", "pdb_path", "pdb_sha256"]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--pdb", type=Path, help="One predicted full-length VNAR model in PDB format")
    mode.add_argument("--manifest", type=Path, help="Batch CSV: ID,pdb_path,CDR3 plus confidence values")
    mode.add_argument("--self-test", action="store_true", help="Run embedded descriptor examples; no input files needed")
    parser.add_argument("--cdr3", help="Complete annotated CDR3 amino-acid sequence for --pdb")
    parser.add_argument("--id", help="Sample identifier; defaults to FASTA identifier or PDB filename stem")
    parser.add_argument("--chain", default="", help="Selected PDB chain; required for multichain input; '.' means blank chain")
    parser.add_argument("--model-index", type=int, default=0, help="Zero-based PDB model index (default: 0)")
    parser.add_argument("--global-plddt", type=float, help="Predictor global pLDDT, required >=70")
    parser.add_argument("--cdr3-plddt", type=float, help="Mean CDR3 pLDDT, required >=60")
    parser.add_argument("--plddt-in-bfactor", action="store_true", help="Confirm ATOM B-factors store 0-100 pLDDT; compute global all-ATOM and CDR3 CA means")
    sequence = parser.add_mutually_exclusive_group()
    sequence.add_argument("--sequence", help="Optional full VNAR sequence; must match the selected CA chain exactly")
    sequence.add_argument("--fasta", type=Path, help="Optional single-record full-sequence FASTA; same exact-match requirement")
    parser.add_argument("--out", type=Path, default=Path("new_projection"), help="New output directory (default: new_projection); existing directories are protected")
    parser.add_argument("--version", action="version", version="map_vnar_hc.py " + __version__)
    args = parser.parse_args()
    if args.self_test:
        return self_test()
    if args.out.exists():
        parser.error("Output path already exists; select a new --out directory")
    try:
        if args.pdb:
            if not args.cdr3:
                parser.error("--cdr3 is required with --pdb; a sequence alone cannot define structural HC geometry")
            fasta_id, sequence_value = None, args.sequence
            if args.fasta:
                fasta_id, sequence_value = read_fasta(args.fasta)
            rows = [dict(ID=args.id or fasta_id or args.pdb.stem, pdb_path=str(args.pdb), CDR3=args.cdr3,
                         chain_id=args.chain, model_index=args.model_index, sequence=sequence_value,
                         global_plddt=args.global_plddt, cdr3_plddt=args.cdr3_plddt)]
            path_base = Path.cwd()
            input_file = args.pdb
        else:
            if args.cdr3 or args.id or args.chain or args.model_index != 0 or args.sequence or args.fasta or args.global_plddt is not None or args.cdr3_plddt is not None:
                parser.error("For --manifest, put per-model CDR3, IDs, chain/model and confidence values in CSV columns")
            with args.manifest.open(encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle)
                required = {"ID", "pdb_path", "CDR3"}
                if not args.plddt_in_bfactor:
                    required |= {"global_plddt", "cdr3_plddt"}
                if not required <= set(reader.fieldnames or []):
                    parser.error("Manifest is missing columns: " + ", ".join(sorted(required - set(reader.fieldnames or []))))
                rows = list(reader)
            path_base = args.manifest.resolve().parent
            input_file = args.manifest
        if not rows:
            parser.error("Input contains no records")
        ids = [str(row["ID"]).strip() for row in rows]
        if any(not value for value in ids) or len(ids) != len(set(ids)):
            parser.error("Input IDs must be nonempty and unique")
    except (OSError, ValueError) as error:
        parser.error(str(error))
    accepted, rejected = [], []
    for row in rows:
        identifier = str(row["ID"]).strip()
        try:
            if not str(row["pdb_path"]).strip():
                raise ValueError("pdb_path is empty")
            pdb_path = Path(row["pdb_path"])
            if not pdb_path.is_absolute():
                pdb_path = path_base / pdb_path
            structure = read_structure(pdb_path, str(row.get("chain_id") or "").strip(), int(row.get("model_index") or 0))
            if row.get("sequence"):
                if clean_sequence(row["sequence"]) != structure["sequence"]:
                    raise ValueError("Full input sequence does not exactly match the selected PDB CA chain")
            features, metadata, cdr3_range = extract_model_features(structure, row["CDR3"])
            confidence = confidence_for_record(row, structure, cdr3_range, args.plddt_in_bfactor)
            result = dict(ID=identifier, **map_features(features), **metadata,
                          sequence_full_length=structure["sequence"], **confidence,
                          **{name: int(value) if name == "n_residues" else float(value) for name, value in features.items()},
                          pdb_path=str(pdb_path.resolve()))
            accepted.append(result)
        except (ValueError, OSError, IndexError, np.linalg.LinAlgError) as error:
            rejected.append(dict(ID=identifier, reason=str(error)))
    args.out.mkdir(parents=True)
    write_csv(args.out / "mapping.csv", accepted, RESULT_COLUMNS)
    write_csv(args.out / "rejected.csv", rejected, ["ID", "reason"])
    reference_sha = hashlib.sha256(json.dumps(FROZEN_REFERENCE, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    summary = dict(script_version=__version__, reference_version=FROZEN_REFERENCE["reference_version"],
                   reference_native_n=188, embedded_reference_sha256=reference_sha,
                   original_reference_json_sha256=ORIGINAL_REFERENCE_SHA256,
                   input_sha256=hashlib.sha256(input_file.read_bytes()).hexdigest() if input_file.is_file() else None,
                   input_count=len(rows), mapped_count=len(accepted), rejected_count=len(rejected),
                   outside_reference_radius_count=sum(not row["within_reference_radius"] for row in accepted),
                   ambiguous_margin_count=sum(row["ambiguous_margin_lt_0_5"] for row in accepted),
                   reference_fit="188 native records only; fixed scaler and centroids; no refitting",
                   mapping_rule="Nearest native Ward-cluster centroid in all 15 standardized descriptors",
                   qc_thresholds=dict(global_plddt_min_inclusive=70, cdr3_plddt_min_inclusive=60),
                   numpy_version=np.__version__)
    (args.out / "run_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    for row in accepted:
        print(row["ID"] + " -> " + row["HC_cluster"] + " (" + row["HC5_label"] + ")" +
              "; distance=" + format(row["distance_nearest"], ".6f") + "; margin=" + format(row["distance_margin"], ".6f") +
              "; status=" + row["projection_status"])
    for row in rejected:
        print(row["ID"] + " -> REJECTED: " + row["reason"], file=sys.stderr)
    print("Mapped " + str(len(accepted)) + "/" + str(len(rows)) + "; rejected " + str(len(rejected)) + ". Results: " + str(args.out.resolve()))
    return 0 if accepted else 2


if __name__ == "__main__":
    raise SystemExit(main())
