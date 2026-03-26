# Structure Basic Features Notes

## Purpose

This first-pass feature set is designed to support the next structural modeling stage without requiring external tools such as `APBS`, `PDB2PQR`, or `MSMS`.

It focuses on robust, locally extractable features from downloaded `mmCIF` files.

## Input and Output

- Input metadata:
  - `data/target/processed/metadata/iedb_current_human_linear_structure_ready_metadata.csv`
- Structure-level features:
  - `data/target/processed/features/iedb_current_human_linear_basic_structure_features.csv`
- Sample-level joined features:
  - `data/target/processed/features/iedb_current_human_linear_sample_with_basic_structure_features.csv`
- Summary:
  - `data/target/processed/metadata/iedb_current_human_linear_basic_structure_features_summary.json`

## What This Version Extracts

- File/source metadata
  - `structure_source`
  - `structure_id`
  - `structure_file_size_bytes`
- Coverage and completeness
  - `declared_sequence_length`
  - `modeled_residue_count`
  - `modeled_residue_position_count`
  - `residue_coverage`
  - `residue_coverage_capped`
- Basic composition
  - `atom_count`
  - `heavy_atom_count`
  - `hydrogen_atom_count`
  - `hetero_atom_count`
  - `unique_chain_count`
  - `model_count`
- Geometry
  - `centroid_x`, `centroid_y`, `centroid_z`
  - `span_x`, `span_y`, `span_z`
  - `bbox_volume`
  - `radius_of_gyration`
- Structure quality / confidence
  - `pdb_experimental_method`
  - `pdb_resolution_high`
  - `alphafold_global_confidence`
  - `estimated_mean_plddt`

## Important Extraction Rule

For `PDB` structures, features are extracted at the mapped antigen `entity` level whenever `pdb_best_entity_id` is available.

This avoids mixing the antigen with antibody chains or other complex components as much as possible.

For `AlphaFold`, the full local model is used.

## Recommended Modeling Fields

For direct downstream modeling, prefer:

- `structure_source`
- `declared_sequence_length`
- `residue_coverage_capped`
- `atom_count`
- `heavy_atom_count`
- `unique_chain_count`
- `radius_of_gyration`
- `bbox_volume`
- `pdb_resolution_high`
- `alphafold_global_confidence`
- `estimated_mean_plddt`

## Review / Debug Fields

Keep these for QA and diagnostics:

- `residue_coverage`
- `modeled_residue_count`
- `modeled_residue_position_count`
- `mean_b_iso_or_equiv`
- `std_b_iso_or_equiv`
- `mean_atoms_per_residue`

## Current Caveats

- Some `PDB` antigen entities still have `residue_coverage > 1` in the raw field.
  - This usually reflects repeated chain copies, numbering differences, or deposited complex structure details.
  - Use `residue_coverage_capped` for modeling.
- `pdb_resolution_high` is only available for a subset of `PDB` files.
- `alphafold_global_confidence` is only available for `AlphaFold` files.
- This version does not yet include:
  - electrostatics
  - curvature
  - SASA
  - pocket features
  - contact-map-derived features

## Next Step

Build the next-stage structure feature pipeline on top of the `sample_with_basic_structure_features` table, and add higher-order features only for rows with `structure_available = True`.
