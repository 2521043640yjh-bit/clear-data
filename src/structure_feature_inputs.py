from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def _dedupe_antigen_level(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    ordered = df.sort_values(["antigen_name", "antigen_id"]).copy()
    return ordered.drop_duplicates(subset=["antigen_name", "antigen_id"], keep="first")


def build_structure_ready_outputs(
    metadata_csv: Path,
    mapping_csv: Path,
    manifest_csv: Path,
    output_csv: Path,
    unresolved_csv: Path,
    summary_json: Path,
) -> dict[str, object]:
    metadata = pd.read_csv(metadata_csv, low_memory=False)
    mapping = pd.read_csv(mapping_csv, low_memory=False)
    manifest = pd.read_csv(manifest_csv, low_memory=False)

    antigen_mapping = _dedupe_antigen_level(mapping)
    antigen_manifest = _dedupe_antigen_level(manifest)

    merged = metadata.merge(
        antigen_mapping,
        on=["antigen_name", "antigen_id"],
        how="left",
        suffixes=("", "_mapping"),
    )
    merged = merged.merge(
        antigen_manifest[
            [
                "antigen_name",
                "antigen_id",
                "selected_structure_source",
                "selected_structure_id",
                "download_status",
                "local_path",
            ]
        ].rename(
            columns={
                "selected_structure_source": "manifest_structure_source",
                "selected_structure_id": "manifest_structure_id",
                "download_status": "structure_download_status",
                "local_path": "structure_local_path",
            }
        ),
        on=["antigen_name", "antigen_id"],
        how="left",
    )

    merged["structure_selected_source"] = merged["selected_structure_source"].fillna("unresolved")
    merged["structure_selected_id"] = merged["selected_structure_id"]
    merged["structure_available"] = (
        merged["structure_local_path"].fillna("").astype(str).str.len() > 0
    )

    merged["structure_mapping_status"] = "unresolved"
    resolved_mask = merged["structure_selected_source"].isin(["PDB", "AlphaFold"])
    merged.loc[resolved_mask, "structure_mapping_status"] = "resolved_not_downloaded"
    merged.loc[merged["structure_available"], "structure_mapping_status"] = "resolved_downloaded"

    unresolved = (
        merged.loc[~merged["structure_available"]]
        .copy()
        .sort_values(["antigen_name", "antigen_id", "Sample_ID"])
    )

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    unresolved_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)

    merged.to_csv(output_csv, index=False, encoding="utf-8-sig")
    unresolved.to_csv(unresolved_csv, index=False, encoding="utf-8-sig")

    summary = {
        "metadata_file": metadata_csv.name,
        "mapping_file": mapping_csv.name,
        "manifest_file": manifest_csv.name,
        "row_count": int(len(merged)),
        "unique_antigen_count": int(metadata[["antigen_name", "antigen_id"]].drop_duplicates().shape[0]),
        "rows_with_resolved_mapping": int(resolved_mask.sum()),
        "rows_with_local_structure": int(merged["structure_available"].sum()),
        "rows_without_local_structure": int((~merged["structure_available"]).sum()),
        "unique_antigens_with_local_structure": int(
            merged.loc[merged["structure_available"], ["antigen_name", "antigen_id"]].drop_duplicates().shape[0]
        ),
        "unique_antigens_without_local_structure": int(
            merged.loc[~merged["structure_available"], ["antigen_name", "antigen_id"]].drop_duplicates().shape[0]
        ),
        "structure_selected_source_counts": merged["structure_selected_source"]
        .value_counts(dropna=False)
        .sort_index()
        .to_dict(),
        "structure_mapping_status_counts": merged["structure_mapping_status"]
        .value_counts(dropna=False)
        .sort_index()
        .to_dict(),
        "receptor_type_counts": merged["receptor_type"].value_counts(dropna=False).sort_index().to_dict(),
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build structure-ready metadata inputs for downstream modeling.")
    parser.add_argument(
        "--metadata-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_strict_core_metadata.csv"),
    )
    parser.add_argument(
        "--mapping-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_mapping_enriched.csv"),
    )
    parser.add_argument(
        "--manifest-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_download_manifest_enriched.csv"),
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_ready_metadata.csv"),
    )
    parser.add_argument(
        "--unresolved-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_unresolved_review.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_ready_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_structure_ready_outputs(
        metadata_csv=args.metadata_csv,
        mapping_csv=args.mapping_csv,
        manifest_csv=args.manifest_csv,
        output_csv=args.output_csv,
        unresolved_csv=args.unresolved_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
