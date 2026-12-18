# Assigning a new VNAR model to the frozen HC reference

`map_vnar_hc.py` calculates 15 CDR3 geometry descriptors from a predicted VNAR structure and assigns the model to the nearest of five frozen native-reference centroids. It prints the assigned HC for a single model and saves a table of assignments, distances and diagnostic flags.

The script is self-contained: the scaler, five centroids and empirical distance thresholds from the **188 native reference models** are embedded in the Python file. It does not need an external reference JSON, descriptor CSV, original PDB collection or the larger reference workbook. You can move `map_vnar_hc.py` and this README together to any directory. No PC1 or PC2 values are required or produced.

## Before running

An amino-acid sequence alone is not sufficient to assign a structural HC. First generate a predicted structure using the same workflow as the reference, or a comparable workflow; the reference was based on ESMFold v1 models. Supply the CDR3 sequence using the original analysis's annotation boundaries. This script does not predict structures or annotate CDR3 automatically.

Each input represents one VNAR chain and one model/conformation in a PDB file. The annotated CDR3 must occur exactly once in the selected chain's Cα sequence. Use complete, comparable predicted models: different annotations, missing residues, tags, truncations or prediction methods can affect the measured geometry. mmCIF files must first be converted to a suitable PDB representation.

The QC thresholds are **global mean pLDDT ≥70 and mean CDR3 pLDDT ≥60**. Choose exactly one way to provide confidence:

1. Supply both recorded confidence values with `--global-plddt` and `--cdr3-plddt`, or the corresponding two manifest columns. Values must be finite pLDDT scores in the 0–100 range and meet the thresholds.
2. Use `--plddt-in-bfactor` only after explicitly confirming that the PDB ATOM B-factor values are prediction pLDDT scores on the 0–100 scale. To reproduce the original QC definitions, global pLDDT is the mean over all selected-chain ATOM records, and CDR3 pLDDT is the mean over the annotated CDR3 Cα atoms. Alternate locations are resolved before averaging. The global mean is therefore atom-weighted, not a mean over Cα atoms or residues. It does not guess what B-factors mean.

Do not use experimental temperature factors as pLDDT, and do not supply recorded confidence values together with `--plddt-in-bfactor`. Missing QC information is rejected rather than assumed to pass.

## Installation and self-test

The projection script requires Python and NumPy. It does not require pandas, SciPy, scikit-learn or BioPython.

Windows PowerShell, with the two files in the suggested desktop folder:

```powershell
Set-Location "$env:USERPROFILE\Desktop\supplementry_data"
py -m pip install numpy
py .\map_vnar_hc.py --self-test
```

If your interpreter command is `python`, replace `py` with `python`. On macOS/Linux, or from any other working directory:

```sh
python -m pip install numpy
python map_vnar_hc.py --self-test
```

The self-test uses three embedded numerical examples and requires no original analysis files or input PDBs. Run it after copying the script or changing environments. A successful self-test checks the embedded numerical mapping; it does not validate your own PDB, CDR3 annotation or confidence values.

## Single PDB: recorded confidence values

Windows PowerShell:

```powershell
py .\map_vnar_hc.py --pdb .\new_vnar.pdb --cdr3 KAYRRQLGCPSAGI --id my_VNAR --global-plddt 85 --cdr3-plddt 75 --out .\my_result
```

Cross-platform:

```sh
python map_vnar_hc.py --pdb new_vnar.pdb --cdr3 KAYRRQLGCPSAGI --id my_VNAR --global-plddt 85 --cdr3-plddt 75 --out my_result
```

Replace the PDB path, identifier, CDR3 and confidence values with your actual model information. The values and CDR3 above illustrate the syntax; they must not be copied as annotations or QC results for an unrelated model. The console reports the assigned HC after a successful single-model run.

Use `--chain A` to select a chain, `--chain .` to explicitly select a blank chain identifier, and `--model-index 0` to select a model. Model indices are zero-based, and the first model is used by default. A multichain PDB requires explicit `--chain`; chains are never concatenated into a single VNAR.

```sh
python map_vnar_hc.py --pdb complex_prediction.pdb --chain A --model-index 0 --cdr3 KAYRRQLGCPSAGI --id my_VNAR --global-plddt 85 --cdr3-plddt 75 --out selected_chain_result
```

For an additional sequence check, optionally supply either `--sequence` with the full amino-acid sequence or `--fasta` with a single-record FASTA. These two options are mutually exclusive. The sequence must match the entire selected chain's Cα sequence, not just CDR3. Differences caused by omitted residues or extra tags therefore fail this check.

```sh
python map_vnar_hc.py --pdb new_vnar.pdb --fasta single_record.fasta --cdr3 KAYRRQLGCPSAGI --id my_VNAR --global-plddt 85 --cdr3-plddt 75 --out sequence_checked_result
```

## Single PDB: confirmed pLDDT in B-factors

Omit both numeric confidence options when using this mode:

```powershell
py .\map_vnar_hc.py --pdb .\new_vnar.pdb --cdr3 KAYRRQLGCPSAGI --id my_VNAR --plddt-in-bfactor --out .\bfactor_result
```

```sh
python map_vnar_hc.py --pdb new_vnar.pdb --cdr3 KAYRRQLGCPSAGI --id my_VNAR --plddt-in-bfactor --out bfactor_result
```

The flag is an explicit statement about the input file's confidence encoding, not an alternative way to bypass QC. Models below either confidence threshold are rejected.

## Batch input

Create a CSV manifest. Required columns are `ID,pdb_path,CDR3`. Optional structural columns are `chain_id,model_index,sequence`. Without `--plddt-in-bfactor`, both `global_plddt` and `cdr3_plddt` are required for each row.

A complete manifest using recorded confidence values:

```csv
ID,pdb_path,CDR3,chain_id,model_index,global_plddt,cdr3_plddt
my_VNAR_001,models/model_001.pdb,KAYRRQLGCPSAGI,A,0,85,75
my_VNAR_002,models/model_002.pdb,NVYDSCWSWVY,A,0,88,82
```

These are illustrative paths, sequences and QC values; replace them with your own records. `pdb_path` may be absolute or relative to the directory containing the manifest, rather than the terminal's working directory. `model_index` defaults to 0. Provide `chain_id` for multichain structures. If optional `sequence` is supplied, it is checked against the full selected-chain Cα sequence.

Keep IDs nonempty and unique within a manifest. An ID can retain its database accession/version or other original identifier; it does not have to match the PDB filename. IDs identify output rows and are not used to infer a structure or CDR3. Quote CSV cells if they contain commas.

Windows PowerShell:

```powershell
py .\map_vnar_hc.py --manifest .\new_models.csv --out .\library_result
```

Cross-platform:

```sh
python map_vnar_hc.py --manifest new_models.csv --out library_result
```

For a library whose PDB ATOM B-factors are all confirmed to contain pLDDT, omit both numeric confidence columns entirely:

```csv
ID,pdb_path,CDR3,chain_id,model_index
my_VNAR_001,models/model_001.pdb,KAYRRQLGCPSAGI,A,0
my_VNAR_002,models/model_002.pdb,NVYDSCWSWVY,A,0
```

```sh
python map_vnar_hc.py --manifest new_models.csv --plddt-in-bfactor --out library_bfactor_result
```

Choose one confidence mode for a run. Do not mix numeric QC fields and B-factor confidence within the same manifest/run. Additional PC columns are unnecessary: neither PCA coordinates nor PCA fitting are part of the assignment.

## Saved results

`--out` names a **new output directory**. Its default is `new_projection`. An existing directory is rejected to protect previous results; use a fresh name for every run.

- `mapping.csv` contains accepted models: `ID`, `HC_cluster` (for example, `HC2`), the equivalent `HC5_label` (for example, `Cluster 2`), all 15 descriptors, distances to the five centroids, second-nearest HC, distance margin, empirical-radius diagnostic, QC values, selected chain/model, CDR3 residue bounds and source-file hash. No PC1/PC2 columns are produced.
- `rejected.csv` lists rejected records and reasons, such as failed or missing QC, an absent/ambiguous CDR3 match, a supplied full-sequence mismatch, or an unspecified chain in a multichain file.
- `run_summary.json` records the run's accepted/rejected counts and settings.

If some batch records succeed, their results are saved alongside the rejected records. Always inspect `rejected.csv` and `run_summary.json`, even when the process succeeds. If every record is rejected, the exit code is 2. Input structures and the embedded reference are not modified.

## Geometry and assignment rules

The reference uses the following 15 descriptors in a fixed order. Distances and angles refer to Cα coordinates, not side chains or predicted disulfide bonds.

| Descriptor | Definition | Unit |
| --- | --- | --- |
| `n_residues` | Number of CDR3 Cα atoms | residues |
| `end_to_end` | Distance between first and last CDR3 Cα atoms | Å |
| `contour_length` | Sum of consecutive CDR3 Cα distances | Å |
| `radius_of_gyration` | Root mean squared distance from the CDR3 geometric centroid | Å |
| `protrusion_height` | Maximum absolute distance from a CDR3 Cα atom to the local framework plane | Å |
| `max_width` | Maximum perpendicular distance to the infinite line through the first and last CDR3 Cα atoms | Å |
| `extension_ratio` | contour_length / end_to_end | dimensionless |
| `aspect_ratio` | max_width / end_to_end | dimensionless |
| `curvature_mean` | Mean angle between consecutive forward Cα segment vectors; not inverse-length curvature | rad |
| `midpoint_direction` | Signed plane distance of the CDR3 Cα atom at index n//2 | Å |
| `tilt_angle` | Angle between the N-to-C anchor vector and the oriented framework normal | rad |
| `planarity` | Smallest squared singular value / sum of squared singular values of centered CDR3 coordinates; larger means less planar | dimensionless |
| `plane_angle` | Acute angle between the CDR3 and framework planes | degrees |
| `tip_deviation` | Distance between plane projections of the tip and anchor midpoint | Å |
| `H_com` | Height of the CDR3 geometric centroid above the oriented framework plane | Å |

The local framework consists of up to eight Cα atoms before and eight after CDR3. If fewer than six flanking Cα atoms are available, all non-CDR3 Cα atoms in the selected chain are used. The framework plane is fitted by SVD; its normal is oriented toward the CDR3 geometric centroid. The tip is the first CDR3 residue with the largest absolute distance to that plane. Note that `curvature_mean` and `tilt_angle` use radians, while `plane_angle` uses degrees.

Each descriptor is standardized with the frozen native mean and population standard deviation (ddof=0). Assignment uses Euclidean distance to the five native Ward-cluster centroids in the **full standardized 15-dimensional space**. The scaler and centroids are not refitted to the new model or library. PCA is not used in this calculation.

The original reference labels were obtained by Ward hierarchical clustering of 188 native models. Nearest-centroid mapping is a fixed extension rule for new models, not a new hierarchical clustering. Applying this extension to the native set agrees with the original Ward labels for 177/188 models; it must not be described as identical to the original partition. Reference HC1–HC5 sizes are 32, 113, 20, 5 and 18, respectively.

## Interpreting uncertainty flags

The distance margin is the second-nearest centroid distance minus the nearest centroid distance. A margin below 0.5 marks weak separation between the two nearest groups. The empirical radius of each HC is the 95th percentile of distances from its native Ward members to their own centroid; a new model beyond its nearest HC's radius is flagged.

These are exploratory reference diagnostics, not QC failures, calibrated probabilities or statistical coverage guarantees. A model can pass QC and fall outside an empirical reference radius, or have a small distance margin. Such accepted models remain in `mapping.csv`. HC4 has only five native members, so its empirical radius is especially limited by sample size.

HC1–HC5 describe CDR3 geometry within this finite reference. They are not Cys-Type assignments, functional classes or validated predictors of binding. Consistent sequence annotation and comparable model generation are essential for comparisons, and changing the reference parameters would define a different reference version.
