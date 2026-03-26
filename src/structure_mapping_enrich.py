from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd
import requests

from structure_mapping import (
    DEFAULT_HEADERS,
    normalize_antigen_accession,
    query_alphafold_match,
    query_best_pdb_match,
    resolve_via_uniprot_search,
)


def enrich_mapping(mapping_csv: Path, output_csv: Path, summary_json: Path) -> dict[str, object]:
    frame = pd.read_csv(mapping_csv, low_memory=False)
    session = requests.Session()
    session.headers.update(DEFAULT_HEADERS)

    uniprot_cache: dict[str, dict[str, object]] = {}
    pdb_cache: dict[str, dict[str, object]] = {}
    alphafold_cache: dict[str, dict[str, object]] = {}

    updates = 0
    for index, row in frame.iterrows():
        if row.get("selected_structure_source") != "unresolved":
            continue

        accession = row.get("normalized_accession")
        accession_kind = row.get("accession_kind")
        if pd.isna(accession) or accession_kind != "non_uniprot_accession":
            continue

        accession = str(accession)
        if accession not in uniprot_cache:
            try:
                uniprot_cache[accession] = resolve_via_uniprot_search(session, accession)
            except Exception:
                uniprot_cache[accession] = {
                    "uniprot_resolution_status": "query_failed",
                    "resolved_uniprot_accession": None,
                    "resolved_uniprot_id": None,
                    "resolved_uniprot_organism": None,
                    "resolved_uniprot_protein_name": None,
                }

        resolution = uniprot_cache[accession]
        for key, value in resolution.items():
            frame.at[index, key] = value

        resolved_accession = resolution.get("resolved_uniprot_accession")
        if not resolved_accession:
            continue

        frame.at[index, "accession_kind"] = "resolved_to_uniprot"

        if resolved_accession not in pdb_cache:
            try:
                pdb_cache[resolved_accession] = query_best_pdb_match(session, str(resolved_accession))
            except Exception:
                pdb_cache[resolved_accession] = {"pdb_query_status": "query_failed", "pdb_hit_count": 0}
        if resolved_accession not in alphafold_cache:
            try:
                alphafold_cache[resolved_accession] = query_alphafold_match(session, str(resolved_accession))
            except Exception:
                alphafold_cache[resolved_accession] = {"alphafold_query_status": "query_failed"}

        for key, value in pdb_cache[resolved_accession].items():
            frame.at[index, key] = value
        for key, value in alphafold_cache[resolved_accession].items():
            frame.at[index, key] = value

        if frame.at[index, "pdb_query_status"] == "matched":
            frame.at[index, "selected_structure_source"] = "PDB"
            frame.at[index, "selected_structure_id"] = frame.at[index, "pdb_best_entry_id"]
            frame.at[index, "selected_structure_url"] = frame.at[index, "pdb_best_cif_url"]
        elif frame.at[index, "alphafold_query_status"] == "matched":
            frame.at[index, "selected_structure_source"] = "AlphaFold"
            frame.at[index, "selected_structure_id"] = frame.at[index, "alphafold_entry_id"]
            frame.at[index, "selected_structure_url"] = frame.at[index, "alphafold_cif_url"]

        updates += 1

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output_csv, index=False, encoding="utf-8-sig")

    summary = {
        "input_file": mapping_csv.name,
        "row_count": int(len(frame)),
        "updated_rows": updates,
        "accession_kind_counts": frame["accession_kind"].value_counts(dropna=False).sort_index().to_dict(),
        "uniprot_resolution_status_counts": frame.get("uniprot_resolution_status", pd.Series(dtype=object)).value_counts(dropna=False).sort_index().to_dict(),
        "selected_structure_source_counts": frame["selected_structure_source"].value_counts(dropna=False).sort_index().to_dict(),
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Incrementally enrich unresolved structure mappings via UniProt resolution.")
    parser.add_argument(
        "--mapping-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_mapping.csv"),
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_mapping_enriched.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_mapping_enriched_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = enrich_mapping(
        mapping_csv=args.mapping_csv,
        output_csv=args.output_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
