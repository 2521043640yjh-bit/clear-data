# IEDB Download Status

Date: 2026-03-24

Successfully downloaded into `data/raw/iedb/`:

- `b_cell_kd.csv`
- `b_cell_ic50_like.csv`
- `t_cell_kd.csv`

Notes:

- `b_cell_kd.csv` comes from `B Cell Assays: dissociation constant KD|binding assay|nM`.
- `b_cell_ic50_like.csv` comes from `B Cell Assays: dissociation constant KD|inhibition by antigen (~ IC50)|nM`.
- `t_cell_kd.csv` comes from the TCR-related KD route where the assay-term search surfaced a KD option with the synonym `MHC:epitope complex binding to TCR`.

Important caveat:

- A clean `t_cell_ic50.csv` was not downloaded because the IEDB `IC50` assay term resolves into `MHC Assays: half maximal inhibitory concentration (IC50)|binding assay|nM` rather than a TCR-specific/T cell assay route.
- In other words, under the current IEDB interface, the `IC50` term is available globally, but it does not stay in the TCR-focused assay path the way `KD` does.

Recommended next step:

- Use the current three files as the initial raw set.
- If a strict TCR `IC50` dataset is mandatory, revisit the search later with a curated antigen/PDB list or inspect individual TCR-related assay ontology terms manually.
