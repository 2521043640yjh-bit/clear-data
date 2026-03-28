from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from src.antigen_sequence_mapping import build_antigen_sequence_mapping


def test_build_antigen_sequence_mapping(tmp_path: Path, monkeypatch) -> None:
    structure_ready = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "antigen_name": "Ag1",
                "antigen_id": "P11111",
                "normalized_accession": "P11111",
                "accession_kind": "uniprot_like",
                "resolved_uniprot_accession": None,
                "epitope_sequence": "BCD",
            },
            {
                "Sample_ID": "S2",
                "antigen_name": "Ag2",
                "antigen_id": "X1",
                "normalized_accession": "CAB12345",
                "accession_kind": "resolved_to_uniprot",
                "resolved_uniprot_accession": "Q99999",
                "epitope_sequence": "AAA",
            },
        ]
    )
    structure_ready_csv = tmp_path / "structure_ready.csv"
    raw_sequence_csv = tmp_path / "raw_sequences.csv"
    mapping_csv = tmp_path / "mapping.csv"
    summary_json = tmp_path / "summary.json"
    structure_ready.to_csv(structure_ready_csv, index=False)

    def fake_fetch(accession: str, session) -> tuple[str | None, str]:
        if accession == "P11111":
            return "ABCDE", "downloaded"
        if accession == "Q99999":
            return "AAAAA", "downloaded"
        return None, "not_found"

    monkeypatch.setattr("src.antigen_sequence_mapping.fetch_fasta_sequence", fake_fetch)

    summary = build_antigen_sequence_mapping(
        structure_ready_csv=structure_ready_csv,
        raw_sequence_csv=raw_sequence_csv,
        mapping_csv=mapping_csv,
        summary_json=summary_json,
    )

    mapping = pd.read_csv(mapping_csv)
    payload = json.loads(summary_json.read_text(encoding="utf-8"))

    assert summary["unique_match_count"] == 1
    assert summary["multiple_match_count"] == 1
    assert mapping.loc[mapping["Sample_ID"] == "S1", "epitope_match_status"].iloc[0] == "unique_match"
    assert int(mapping.loc[mapping["Sample_ID"] == "S1", "epitope_match_start"].iloc[0]) == 2
    assert mapping.loc[mapping["Sample_ID"] == "S2", "epitope_match_status"].iloc[0] == "multiple_match"
    assert payload["download_status_counts"]["downloaded"] == 2
