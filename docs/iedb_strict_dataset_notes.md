# IEDB Strict Dataset Notes

Date: 2026-03-24

## Why a stricter second pass

The first cleaned dataset keeps all usable quantitative IEDB rows after basic sequence, affinity, and receptor normalization.
For model training, that is a good broad starting point, but it still mixes:

- direct binding measurements
- competition or inhibition-style measurements
- rows where receptor type is inferred from context rather than explicitly named

The strict pass narrows this to a higher-confidence subset.

## Strict selection rules

Shared rules:

- keep only rows that already passed the baseline cleaning pipeline
- require explicit receptor evidence
- require a method consistent with receptor-epitope binding experiments

Explicit receptor evidence means:

- `Antibody`: non-empty `Assay Antibody - Antibody Name`
- `TCR`: non-empty `Effector Cell - TCR Name`

`strict_core` keeps only `KD` rows and only these direct-binding style methods:

- Antibody: `surface plasmon resonance (SPR)`, `bio-layer interferometry assay`, `calorimetry`, `quartz crystal microbalance`, `binding assay`
- TCR: `surface plasmon resonance (SPR)`, `binding assay`

`strict_plus_ic50_like` starts from `strict_core` and then adds antibody rows from the approximate inhibition-style `IC50` route:

- `inhibition by antigen (~ IC50)`

This extra set is kept separate because the current IEDB interface did not expose a clean TCR/T-cell `IC50` route; the global `IC50` term resolves into MHC assay paths instead.

## Current outputs

Baseline cleaned set:

- [iedb_affinity_cleaned.csv](/D:/codeworkplace/others/data/processed/iedb/iedb_affinity_cleaned.csv)
- `5770` rows total
- source breakdown: `b_cell_kd.csv = 3912`, `b_cell_ic50_like.csv = 372`, `t_cell_kd.csv = 1486`

Strict KD-only core:

- [iedb_affinity_strict_core.csv](/D:/codeworkplace/others/data/processed/iedb/iedb_affinity_strict_core.csv)
- `4408` rows total
- receptor breakdown: `Antibody = 2931`, `TCR = 1477`
- affinity buckets: `high = 1944`, `low = 1480`, `medium = 984`
- source breakdown: `b_cell_kd.csv = 2931`, `t_cell_kd.csv = 1477`

Strict plus approximate IC50-like:

- [iedb_affinity_strict_plus_ic50_like.csv](/D:/codeworkplace/others/data/processed/iedb/iedb_affinity_strict_plus_ic50_like.csv)
- `5050` rows total
- receptor breakdown: `Antibody = 3573`, `TCR = 1477`
- affinity buckets: `high = 2192`, `low = 1692`, `medium = 1166`
- measure breakdown: `KD = 4408`, `IC50 = 642`
- source breakdown: `b_cell_kd.csv = 3252`, `b_cell_ic50_like.csv = 321`, `t_cell_kd.csv = 1477`

## Recommendation

Use `strict_core` when you want the cleanest affinity regression/classification set with the fewest assay-semantics caveats.

Use `strict_plus_ic50_like` when you want to approach the target size of about 5000 rows while still staying on the stricter side, accepting that the added `IC50` rows are approximate competition-style antibody measurements rather than pure direct `KD` measurements.

## Summary files

- [iedb_affinity_summary.json](/D:/codeworkplace/others/data/processed/iedb/iedb_affinity_summary.json)
- [iedb_affinity_strict_summary.json](/D:/codeworkplace/others/data/processed/iedb/iedb_affinity_strict_summary.json)
