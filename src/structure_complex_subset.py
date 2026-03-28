from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd


def compute_binary_label(affinity_bucket: object) -> int | None:
    if affinity_bucket == "high":
        return 1
    if affinity_bucket == "low":
        return 0
    return None


def assign_group_split(group_key: str) -> str:
    digest = hashlib.md5(group_key.encode("utf-8")).hexdigest()
    bucket = int(digest[:8], 16) % 10
    if bucket in {0, 1}:
        return "test"
    if bucket == 2:
        return "val"
    return "train"


def build_complex_binary_subset(
    candidate_csv: Path,
    output_csv: Path,
    split_csv: Path,
    summary_json: Path,
) -> dict[str, object]:
    candidates = pd.read_csv(candidate_csv, low_memory=False)
    complex_rows = candidates[candidates["complex_candidate_flag"].fillna(False)].copy()
    complex_rows["Label"] = complex_rows["affinity_bucket"].map(compute_binary_label)
    binary_rows = complex_rows[complex_rows["Label"].isin([0, 1])].copy()
    binary_rows["Group_Key"] = binary_rows["structure_selected_id"].fillna("unknown_structure").astype(str)
    binary_rows["Set"] = binary_rows["Group_Key"].map(assign_group_split)

    split_frame = binary_rows[["Sample_ID", "Group_Key", "Set", "Label", "structure_selected_id"]].copy()

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    split_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)

    binary_rows.to_csv(output_csv, index=False, encoding="utf-8-sig")
    split_frame.to_csv(split_csv, index=False, encoding="utf-8-sig")

    summary = {
        "input_candidate_file": candidate_csv.name,
        "complex_rows_all": int(len(complex_rows)),
        "complex_unique_pdb_all": int(complex_rows["structure_selected_id"].nunique()),
        "complex_binary_rows": int(len(binary_rows)),
        "complex_binary_unique_pdb": int(binary_rows["structure_selected_id"].nunique()),
        "label_counts": binary_rows["Label"].astype(int).value_counts(dropna=False).sort_index().to_dict()
        if not binary_rows.empty
        else {},
        "set_counts": binary_rows["Set"].value_counts(dropna=False).sort_index().to_dict()
        if not binary_rows.empty
        else {},
        "receptor_type_counts": binary_rows["receptor_type"].value_counts(dropna=False).sort_index().to_dict()
        if not binary_rows.empty
        else {},
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build a binary-ready true-complex subset with its own structure-aware split."
    )
    parser.add_argument(
        "--candidate-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_baseline_all_species_complex_candidates.csv"),
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_baseline_all_species_complex_binary_subset.csv"),
    )
    parser.add_argument(
        "--split-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_baseline_all_species_complex_binary_subset_data_split.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_baseline_all_species_complex_binary_subset_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_complex_binary_subset(
        candidate_csv=args.candidate_csv,
        output_csv=args.output_csv,
        split_csv=args.split_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
