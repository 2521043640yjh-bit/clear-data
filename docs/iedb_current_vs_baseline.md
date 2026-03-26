# IEDB Baseline vs Current

Date: 2026-03-25

## Scope

This note compares two Tier 2 IEDB quantitative dataset versions used by the current ETL flow:

- `baseline`: previously downloaded all-species reference set under `data/raw/iedb/`
- `current`: re-grabbed `Human-only + Linear peptide` set under `data/raw/iedb_human_linear/`

The current execution rules are anchored in [plan.md](/D:/codeworkplace/others/docs/plan.md).

## Raw Inputs

### Baseline raw files

- `b_cell_kd.csv`: 4529 raw rows
- `b_cell_ic50_like.csv`: 485 raw rows
- `t_cell_kd.csv`: 1649 raw rows

### Current raw files

- `b_cell_kd_human_linear.csv`: 1526 raw rows
- `t_cell_kd_human_linear.csv`: 1389 raw rows

## Current raw-file observations

### `b_cell_kd_human_linear.csv`

- Cleaned rows: 1315
- Receptor type: `Antibody = 1315`
- Affinity buckets: `high = 720`, `low = 314`, `medium = 281`
- Main assay methods:
  - `surface plasmon resonance (SPR) = 731`
  - `bio-layer interferometry assay = 357`
  - `calorimetry = 119`
  - `inhibition by antigen (~ IC50) = 23`

Important caveat:

- Even though the search path was `B Cell Assays: dissociation constant KD|binding assay|nM`, the exported CSV still contains a small number of `inhibition by antigen (~ IC50)` rows.
- Because of that, the `strict_plus` current dataset contains a very small `IC50-like` tail (`12` retained rows after cleaning and deduplication).

### `t_cell_kd_human_linear.csv`

- Cleaned rows: 1268
- Receptor type: `TCR = 1268`
- Affinity buckets: `low = 870`, `medium = 222`, `high = 176`
- Main assay methods:
  - `surface plasmon resonance (SPR) = 952`
  - `binding assay = 316`

This file was obtained through the T-cell KD route that exposes the TCR-related synonym `MHC:epitope complex binding to TCR`.

## ETL Outputs

### Baseline

#### `strict_core`

- Summary: [iedb_baseline_all_species_strict_core_summary.json](/D:/codeworkplace/others/data/target/processed/metadata/iedb_baseline_all_species_strict_core_summary.json)
- Unified dataset: [iedb_baseline_all_species_strict_core_unified_dataset.csv](/D:/codeworkplace/others/data/target/processed/tier2_high_quality/iedb_baseline_all_species_strict_core_unified_dataset.csv)
- Record count: `4408`
- Binary eligible: `3424`
- Receptor mix: `Antibody = 2931`, `TCR = 1477`
- Buckets: `high = 1944`, `low = 1480`, `medium = 984`

#### `strict_plus`

- Summary: [iedb_baseline_all_species_strict_plus_summary.json](/D:/codeworkplace/others/data/target/processed/metadata/iedb_baseline_all_species_strict_plus_summary.json)
- Unified dataset: [iedb_baseline_all_species_strict_plus_unified_dataset.csv](/D:/codeworkplace/others/data/target/processed/tier2_high_quality/iedb_baseline_all_species_strict_plus_unified_dataset.csv)
- Record count: `4729`
- Binary eligible: `3654`
- Receptor mix: `Antibody = 3252`, `TCR = 1477`
- Measure types: `KD = 4408`, `IC50 = 321`

### Current

#### `strict_core`

- Summary: [iedb_current_human_linear_strict_core_summary.json](/D:/codeworkplace/others/data/target/processed/metadata/iedb_current_human_linear_strict_core_summary.json)
- Unified dataset: [iedb_current_human_linear_strict_core_unified_dataset.csv](/D:/codeworkplace/others/data/target/processed/tier2_high_quality/iedb_current_human_linear_strict_core_unified_dataset.csv)
- Record count: `2479`
- Binary eligible: `2001`
- Receptor mix: `Antibody = 1215`, `TCR = 1264`
- Buckets: `high = 834`, `low = 1167`, `medium = 478`

#### `strict_plus`

- Summary: [iedb_current_human_linear_strict_plus_summary.json](/D:/codeworkplace/others/data/target/processed/metadata/iedb_current_human_linear_strict_plus_summary.json)
- Unified dataset: [iedb_current_human_linear_strict_plus_unified_dataset.csv](/D:/codeworkplace/others/data/target/processed/tier2_high_quality/iedb_current_human_linear_strict_plus_unified_dataset.csv)
- Record count: `2491`
- Binary eligible: `2011`
- Receptor mix: `Antibody = 1227`, `TCR = 1264`
- Measure types: `KD = 2479`, `IC50 = 12`

## Interpretation

### What improved in `current`

- The dataset now strictly follows the current agreed retrieval scope:
  - `Human-only`
  - `Linear peptide`
  - `Tier 2 quantitative`
- The receptor balance is much better than baseline:
  - baseline `strict_core`: `Antibody 2931` vs `TCR 1477`
  - current `strict_core`: `Antibody 1215` vs `TCR 1264`
- The TCR subset is cleaner and strongly enriched for direct binding methods (`SPR` and `binding assay`).

### What got worse in `current`

- Total sample size dropped substantially:
  - baseline `strict_core`: `4408`
  - current `strict_core`: `2479`
- Antibody-side high-affinity examples remain available, but the overall dataset is smaller for model fitting.
- A standalone human-only `B-cell IC50-like` export has not been saved yet; only the small IC50-like residue present inside the current B-cell KD export is available in `strict_plus`.

## Recommended use

- Use `current strict_core` as the cleaner, more policy-aligned evaluation and fine-tuning set.
- Keep `baseline strict_plus` as the larger reference set for comparison experiments.
- When reporting results, separate:
  - `baseline all-species larger set`
  - `current human-only cleaner set`

## Modeling feasibility note

- `current strict_core` with `2479` rows is enough for:
  - classical machine learning baselines
  - shallow neural models
  - fine-tuning or adapter-style experiments on top of pretrained sequence encoders
- `current` alone is not enough for training a deep model from scratch with strong generalization expectations.
- If the project needs stronger deep-learning capacity, the next step should be:
  - keep `current` for high-quality evaluation
  - add `Tier 1` scale data such as `VDJdb + McPAS-TCR`
  - optionally keep `baseline` as auxiliary quantitative support
