# VNAR CDR3 Conformational Classification

Code and data for classifying VNAR CDR3 loop conformations into 5 structural clusters (HC1-HC5).

## Repository Structure

```
├── hc_mapping_tool/           # Standalone HC mapping tool
│   ├── map_vnar_hc.py         # Map new VNAR structures to HC1-HC5 clusters
│   └── README_HC_mapping.md   # Usage instructions
│
├── geometry_analysis/         # CDR3 geometry descriptor calculation & clustering
│   └── geometry_v8c.py        # 15 geometry descriptors + Ward hierarchical clustering
│
├── physicochemical_analysis/  # Figure 6 analyses
│   ├── gravy_charge.py        # GRAVY hydrophobicity & charge calculation
│   ├── disulfide_profile_by_cluster.py  # Disulfide bond profile analysis
│   └── within_between_rmsd_type.py      # Within/between cluster RMSD analysis
│
└── data/                      # Key data files
    ├── geometry_features_HC5_with_metadata.csv       # Native (188) with HC labels
    ├── geometry_features_HC5_semi_with_metadata.csv  # Semi-synthetic (253) with HC labels
    ├── VNAR_native_semi_HC5_summary.xlsx             # Summary table
    ├── all_vnar_sequences.xlsx                        # Sequence data
    ├── native_qc_passed_ids.csv                       # QC-passed native IDs
    └── semi_synthetic_qc_passed_ids.csv               # QC-passed semi-synthetic IDs
```

## HC Mapping Tool

The `map_vnar_hc.py` script maps new VNAR structures to the 5 reference HC clusters.
See `hc_mapping_tool/README_HC_mapping.md` for details.

## Requirements

- Python 3.x
- NumPy, SciPy, Pandas
- PyMOL (for geometry descriptor calculation)

## License

MIT License

## Authors

Wan Su, Sijin Wu Lab
