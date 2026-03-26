# PDB / AlphaFold Mapping Status

## Current Input

- Input metadata: `iedb_current_human_linear_strict_core_metadata.csv`
- Unique antigens: `373`

## Mapping Status After Enrichment

- `PDB`: `172`
- `AlphaFold`: `69`
- `unresolved`: `132`

Compared with the first-pass mapping:

- Resolved structures increased from `187` to `241`
- `NCBI/non-UniProt accession -> UniProt` enrichment resolved `113` antigen IDs

## Local Structure Assets

Using the enriched mapping file, the downloader completed a second pass:

- Resolved mapping rows: `241`
- Download manifest status:
  - `already_exists`: `199`
  - `downloaded`: `42`
- Unique local structure files:
  - `PDB mmCIF`: `160`
  - `AlphaFold CIF`: `68`
  - Total unique local structures: `228`

The local file count is lower than the resolved row count because multiple antigens can map to the same structure entry.

## Remaining Unresolved Items

Among the `132` unresolved antigens:

- `resolved_to_uniprot`: `59`
  - UniProt was recovered, but neither a preferred PDB structure nor an AlphaFold model was selected in the current pass
- `non_uniprot_accession`: `48`
  - Still not standardized to a unique UniProt accession
- `uniprot_like`: `22`
  - Original IDs look like UniProt-style accessions but no structure source was selected
- `missing`: `3`
  - No antigen ID in the source metadata

UniProt resolution outcomes:

- `resolved`: `113`
- `no_match`: `41`
- `no_unique_match`: `7`

## Delivered Files

- Mapping table:
  - `data/target/processed/metadata/iedb_current_human_linear_structure_mapping.csv`
  - `data/target/processed/metadata/iedb_current_human_linear_structure_mapping_enriched.csv`
- Mapping summaries:
  - `data/target/processed/metadata/iedb_current_human_linear_structure_mapping_summary.json`
  - `data/target/processed/metadata/iedb_current_human_linear_structure_mapping_enriched_summary.json`
- Download manifests:
  - `data/target/processed/metadata/iedb_current_human_linear_structure_download_manifest.csv`
  - `data/target/processed/metadata/iedb_current_human_linear_structure_download_manifest_enriched.csv`
- Download summaries:
  - `data/target/processed/metadata/iedb_current_human_linear_structure_download_summary.json`
  - `data/target/processed/metadata/iedb_current_human_linear_structure_download_summary_enriched.json`

## Readiness

This is enough to start the next structural-preparation stage on the resolved subset.

- Use `selected_structure_source in {PDB, AlphaFold}` for automated feature extraction
- Keep unresolved antigens in a separate follow-up queue
- Prefer PDB over AlphaFold when both are available

## Recommended Next Step

1. Build a structure-ready metadata table that joins dataset rows to local structure paths.
2. Start feature extraction only on rows with local structure files.
3. Review the unresolved antigen queue for manual accession normalization and targeted retries.
