# README Target

## 1. Purpose

This directory contains the current V1-style deliverables for downstream modeling and handoff.

It is built from the current `Human-only + Linear peptide + strict_core` Tier 2 dataset, merged with structure mapping and first-pass basic structure features.

## 2. Main Files

### Features

- `features/all_features.csv`
  - Sample-level feature matrix
  - First column is `Sample_ID`
  - Includes currently available numeric features
  - Includes placeholder columns for advanced structure/interface features that are not yet computed

### Labels

- `labels/all_labels.csv`
  - Binary labels only
  - No header
  - Ordered exactly the same as `all_features.csv`
  - `1 = high affinity`
  - `0 = low affinity`

### Metadata

- `metadata/metadata.csv`
  - Sample-level descriptive metadata
  - Includes antigen identifiers, affinity fields, structure source, structure path, and reference fields

- `metadata/data_split.csv`
  - Sample split assignment
  - Columns:
    - `Sample_ID`
    - `set`

## 3. Current Data Scope

- Source dataset: `iedb_current_human_linear_strict_core`
- Included labels:
  - `high`: affinity `< 50 nM`
  - `low`: affinity `>= 1000 nM`
- Excluded from `all_features/all_labels`:
  - `medium` affinity samples

## 4. Current Counts

- Total packaged samples: `2001`
- Labels:
  - `high = 834`
  - `low = 1167`
- Split:
  - `train = 1517`
  - `val = 125`
  - `test = 359`

## 5. Currently Available Features

- `feature_epitope_length`
- `feature_epitope_hydrophobicity_mean`
- `feature_affinity_pIC50`
- `feature_structure_available`
- `feature_is_pdb`
- `feature_is_alphafold`
- `declared_sequence_length`
- `residue_coverage`
- `residue_coverage_capped`
- `pdb_resolution_high`
- `alphafold_global_confidence`
- `estimated_mean_plddt`
- `atom_count`
- `heavy_atom_count`
- `hydrogen_atom_count`
- `hetero_atom_count`
- `model_count`
- `unique_chain_count`
- `modeled_residue_count`
- `modeled_residue_position_count`
- `mean_occupancy`
- `mean_b_iso_or_equiv`
- `std_b_iso_or_equiv`
- `centroid_x`, `centroid_y`, `centroid_z`
- `span_x`, `span_y`, `span_z`
- `bbox_volume`
- `radius_of_gyration`
- `chain_residue_count_mean`
- `chain_residue_count_min`
- `chain_residue_count_max`
- `mean_atoms_per_residue`

## 6. Placeholder Features

The following columns currently exist but are intentionally left empty (`NaN`) because the required toolchain or true complex-chain identification is not yet available:

- `feature_surface_curvature_mean`
- `feature_surface_curvature_gaussian`
- `feature_surface_curvature_multiscale_0_5A`
- `feature_surface_curvature_multiscale_1_0A`
- `feature_surface_curvature_multiscale_1_5A`
- `feature_electrostatic_potential_mean`
- `feature_shape_complementarity`
- `feature_hbond_count`
- `feature_hydrophobic_match_count`
- `feature_delta_sasa`
- `feature_interface_network_density`
- `feature_interface_network_centrality`
- `feature_evolutionary_conservation`

## 7. Missing-Value Policy

- If a sample has no mapped local structure, structure-derived fields remain empty.
- Placeholder advanced features remain empty for all rows in the current version.
- Downstream users should either:
  - impute selectively, or
  - train on subsets that contain the needed structure fields

## 8. Data Split Rule

The split is group-aware and antigen-aware.

The same antigen group is not allowed to appear across train/val/test simultaneously.

## 9. Recommended Downstream Use

- Use this package for binary high-vs-low affinity experiments.
- Use `metadata.csv` for traceability and sample interpretation.
- Use `all_features.csv + all_labels.csv + data_split.csv` as the direct modeling bundle.

## 10. Not Yet Included

This package does not yet provide:

- APBS electrostatics
- MSMS curvature
- HBPlus hydrogen-bond interface features
- FADE shape complementarity
- true antigen-receptor complex interface features with explicit chain pairing

## 11. Baseline Interface Supplement (2026-03-26)

To support the updated V1 responsibility, an additional baseline all-species structure supplement was produced outside the main `all_features/all_labels` bundle.

Main supplement files:

- `metadata/iedb_baseline_all_species_structure_mapping_enriched.csv`
- `metadata/iedb_baseline_all_species_structure_ready_metadata.csv`
- `metadata/iedb_baseline_all_species_complex_candidates.csv`
- `metadata/iedb_baseline_all_species_complex_binary_subset.csv`
- `metadata/iedb_baseline_all_species_complex_binary_subset_data_split.csv`
- `metadata/iedb_baseline_all_species_epitope_antigen_mapping.csv`

Supplement summary:

- baseline Tier 2 strict-core rows: `4408`
- rows with local structure: `2795`
- true-complex candidate rows: `756`
- true-complex unique PDB entries: `52`
- binary-ready complex subset rows: `614`
- binary-ready complex subset split:
  - `train = 442`
  - `val = 30`
  - `test = 142`

Recommended use:

- keep `current human-only` as the main V1 modeling package
- use the `baseline all-species` complex subset as the dedicated interface-feature supplement
- when advanced interface features are added later, compute them first on the baseline complex subset

## 12. Tool-Integrated Interface Features (2026-03-28)

The baseline complex-subset interface layer has been upgraded from proxy-only outputs to a mixed proxy + tool-derived feature package.

Main files:

- `features/iedb_baseline_all_species_interface_features.csv`
- `features/iedb_baseline_all_species_complex_binary_subset_with_interface_features.csv`
- `metadata/iedb_baseline_all_species_interface_features_summary.json`

Scope:

- binary complex-subset rows: `614`
- binary complex unique structure/interface combinations: `49`

Currently available interface features:

- proxy/contact-derived:
  - `feature_interface_contact_atom_pair_count`
  - `feature_interface_contact_residue_pair_count`
  - `feature_interface_antigen_residue_count`
  - `feature_interface_receptor_residue_count`
  - `feature_interface_mean_contact_distance`
  - `feature_hbond_count_heuristic`
  - `feature_hydrophobic_match_count`
  - `feature_interface_network_density`
  - `feature_interface_network_centrality`
  - `feature_shape_complementarity_proxy`
  - `feature_delta_sasa_proxy`
- tool-derived:
  - `feature_hbond_count`
    - from `HBPlus`
  - `feature_shape_complementarity`
    - best-effort surface complementarity derived from `MSMS` surface vertices
  - `feature_delta_sasa`
    - from `MSMS` total SASA difference
  - `feature_interface_delta_sasa`
    - from `MSMS` interface-residue SASA difference
  - `feature_delta_sasa_ses`
    - from `MSMS` SES totals
  - `feature_msms_interface_normal_dispersion`
    - mesh-normal dispersion derived from `MSMS` surface vertices
  - `feature_msms_interface_ses_area`
  - `feature_msms_interface_sas_area`

Tool status on this machine:

- `HBPlus`: installed and integrated
- `MSMS`: installed and integrated
- `PDB2PQR`: installed and integrated as preparation for tool-derived surface runs
- `APBS`: installed and best-effort integrated
- `FADE`: not installed

Important boundary:

- `FADE` is still not installed, so `feature_shape_complementarity` currently uses the method tag `msms_surface_best_effort` rather than native `FADE`
- `feature_electrostatic_potential_mean` is now available for most structure/interface combinations via `APBS + multivalue`
- the package now mixes true tool outputs and retained proxy features; downstream users should distinguish them explicitly
- the current `MSMS`-derived `feature_delta_sasa` values should be treated as preliminary tool outputs and re-validated for sign/definition before being used as final reported biophysical values

Current summary on this machine:

- `feature_hbond_count`: non-null `49 / 49`
- `feature_delta_sasa`: non-null `49 / 49`
- `feature_msms_interface_normal_dispersion`: non-null `48 / 49`
- `feature_electrostatic_potential_mean`: non-null `47 / 49`
- `feature_shape_complementarity`: non-null `43 / 49`

Recommended use:

- use the binary complex subset files for current interface-feature experiments
- treat `feature_hbond_count` and `feature_delta_sasa` as the first true tool-derived interface signals now available
- treat `feature_shape_complementarity` as a useful best-effort surface signal until native `FADE` becomes available
- treat electrostatics and native `FADE` integration as the next incomplete layer to finish
