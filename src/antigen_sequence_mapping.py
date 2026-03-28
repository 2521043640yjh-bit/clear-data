from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd
import requests


USER_AGENT = "Mozilla/5.0"
UNIPROT_FASTA_URL = "https://rest.uniprot.org/uniprotkb/{accession}.fasta"


def normalize_missing(value: object) -> str | None:
    if value is None:
        return None
    if isinstance(value, float) and pd.isna(value):
        return None
    text = str(value).strip()
    if not text or text in {"?", ".", "nan", "None"}:
        return None
    return text


def choose_sequence_accession(row: pd.Series) -> str | None:
    resolved = normalize_missing(row.get("resolved_uniprot_accession"))
    if resolved:
        return resolved

    normalized = normalize_missing(row.get("normalized_accession"))
    accession_kind = normalize_missing(row.get("accession_kind"))
    if normalized and accession_kind in {"uniprot_like", "resolved_to_uniprot"}:
        return normalized
    return None


def fetch_fasta_sequence(accession: str, session: requests.Session) -> tuple[str | None, str]:
    url = UNIPROT_FASTA_URL.format(accession=accession)
    try:
        response = session.get(url, timeout=(20, 60))
        if response.status_code == 404:
            return None, "not_found"
        response.raise_for_status()
        lines = [line.strip() for line in response.text.splitlines() if line.strip()]
        seq = "".join(line for line in lines if not line.startswith(">")).upper()
        return (seq or None), "downloaded"
    except Exception as exc:  # pragma: no cover - exercised in live run
        return None, f"failed: {exc}"


def find_all_matches(sequence: str, peptide: str) -> list[int]:
    starts: list[int] = []
    cursor = 0
    while True:
        idx = sequence.find(peptide, cursor)
        if idx < 0:
            break
        starts.append(idx + 1)
        cursor = idx + 1
    return starts


def build_antigen_sequence_mapping(
    structure_ready_csv: Path,
    raw_sequence_csv: Path,
    mapping_csv: Path,
    summary_json: Path,
) -> dict[str, object]:
    ready = pd.read_csv(structure_ready_csv, low_memory=False)
    ready["sequence_accession"] = ready.apply(choose_sequence_accession, axis=1)

    unique_antigens = (
        ready[["antigen_name", "antigen_id", "sequence_accession"]]
        .drop_duplicates()
        .sort_values(["antigen_name", "antigen_id"])
        .reset_index(drop=True)
    )

    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})

    raw_rows: list[dict[str, object]] = []
    sequence_cache: dict[str, str | None] = {}
    status_cache: dict[str, str] = {}
    for accession in sorted({value for value in unique_antigens["sequence_accession"].dropna().tolist()}):
        seq, status = fetch_fasta_sequence(accession, session)
        sequence_cache[accession] = seq
        status_cache[accession] = status

    for row in unique_antigens.itertuples(index=False):
        accession = normalize_missing(row.sequence_accession)
        sequence = sequence_cache.get(accession) if accession else None
        raw_rows.append(
            {
                "antigen_name": row.antigen_name,
                "antigen_id": row.antigen_id,
                "sequence_accession": accession,
                "sequence_download_status": status_cache.get(accession, "missing_accession") if accession else "missing_accession",
                "antigen_sequence_length": len(sequence) if sequence else None,
                "antigen_sequence": sequence,
            }
        )

    raw_sequence_df = pd.DataFrame(raw_rows)

    mapping_rows: list[dict[str, object]] = []
    for row in ready.itertuples(index=False):
        accession = normalize_missing(getattr(row, "sequence_accession", None))
        sequence = sequence_cache.get(accession) if accession else None
        epitope = normalize_missing(getattr(row, "epitope_sequence", None))

        match_status = "missing_accession"
        match_count = None
        match_start = None
        match_end = None
        matched_positions = None

        if accession and sequence:
            if epitope:
                positions = find_all_matches(sequence, epitope.upper())
                match_count = len(positions)
                matched_positions = "|".join(str(pos) for pos in positions) if positions else None
                if match_count == 1:
                    match_status = "unique_match"
                    match_start = positions[0]
                    match_end = positions[0] + len(epitope) - 1
                elif match_count > 1:
                    match_status = "multiple_match"
                else:
                    match_status = "no_match"
            else:
                match_status = "missing_epitope"
        elif accession and not sequence:
            match_status = status_cache.get(accession, "sequence_unavailable")

        mapping_rows.append(
            {
                "Sample_ID": row.Sample_ID,
                "antigen_name": row.antigen_name,
                "antigen_id": row.antigen_id,
                "sequence_accession": accession,
                "antigen_sequence_length": len(sequence) if sequence else None,
                "epitope_sequence": epitope,
                "epitope_length": len(epitope) if epitope else None,
                "epitope_match_status": match_status,
                "epitope_match_count": match_count,
                "epitope_match_start": match_start,
                "epitope_match_end": match_end,
                "epitope_match_positions": matched_positions,
            }
        )

    mapping_df = pd.DataFrame(mapping_rows)

    raw_sequence_csv.parent.mkdir(parents=True, exist_ok=True)
    mapping_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    raw_sequence_df.to_csv(raw_sequence_csv, index=False, encoding="utf-8-sig")
    mapping_df.to_csv(mapping_csv, index=False, encoding="utf-8-sig")

    summary = {
        "input_file": structure_ready_csv.name,
        "unique_antigen_count": int(len(unique_antigens)),
        "unique_accession_count": int(unique_antigens["sequence_accession"].notna().sum()),
        "download_status_counts": raw_sequence_df["sequence_download_status"].value_counts(dropna=False).sort_index().to_dict(),
        "mapping_status_counts": mapping_df["epitope_match_status"].value_counts(dropna=False).sort_index().to_dict(),
        "unique_match_count": int((mapping_df["epitope_match_status"] == "unique_match").sum()),
        "multiple_match_count": int((mapping_df["epitope_match_status"] == "multiple_match").sum()),
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Download antigen sequences and map linear epitopes to antigen positions.")
    parser.add_argument(
        "--structure-ready-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_ready_metadata.csv"),
    )
    parser.add_argument(
        "--raw-sequence-csv",
        type=Path,
        default=Path("data/target/raw/uniprot/antigen_sequences.csv"),
    )
    parser.add_argument(
        "--mapping-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_epitope_antigen_mapping.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_epitope_antigen_mapping_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_antigen_sequence_mapping(
        structure_ready_csv=args.structure_ready_csv,
        raw_sequence_csv=args.raw_sequence_csv,
        mapping_csv=args.mapping_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
