from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from src.structure_feature_inputs import build_structure_ready_outputs


def test_build_structure_ready_outputs(tmp_path: Path) -> None:
    metadata = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "receptor_type": "Antibody",
                "antigen_name": "Ag1",
                "antigen_id": "P11111",
            },
            {
                "Sample_ID": "S2",
                "receptor_type": "TCR",
                "antigen_name": "Ag2",
                "antigen_id": "P22222",
            },
        ]
    )
    mapping = pd.DataFrame(
        [
            {
                "antigen_name": "Ag1",
                "antigen_id": "P11111",
                "selected_structure_source": "PDB",
                "selected_structure_id": "1ABC",
            },
            {
                "antigen_name": "Ag2",
                "antigen_id": "P22222",
                "selected_structure_source": "unresolved",
                "selected_structure_id": None,
            },
        ]
    )
    manifest = pd.DataFrame(
        [
            {
                "antigen_name": "Ag1",
                "antigen_id": "P11111",
                "selected_structure_source": "PDB",
                "selected_structure_id": "1ABC",
                "download_status": "downloaded",
                "local_path": "D:/structures/1ABC.cif",
            }
        ]
    )

    metadata_csv = tmp_path / "metadata.csv"
    mapping_csv = tmp_path / "mapping.csv"
    manifest_csv = tmp_path / "manifest.csv"
    output_csv = tmp_path / "structure_ready.csv"
    unresolved_csv = tmp_path / "unresolved.csv"
    summary_json = tmp_path / "summary.json"

    metadata.to_csv(metadata_csv, index=False)
    mapping.to_csv(mapping_csv, index=False)
    manifest.to_csv(manifest_csv, index=False)

    summary = build_structure_ready_outputs(
        metadata_csv=metadata_csv,
        mapping_csv=mapping_csv,
        manifest_csv=manifest_csv,
        output_csv=output_csv,
        unresolved_csv=unresolved_csv,
        summary_json=summary_json,
    )

    assert summary["row_count"] == 2
    assert summary["rows_with_local_structure"] == 1
    assert summary["unique_antigens_without_local_structure"] == 1

    out = pd.read_csv(output_csv)
    unresolved = pd.read_csv(unresolved_csv)
    payload = json.loads(summary_json.read_text(encoding="utf-8"))

    assert out.loc[out["Sample_ID"] == "S1", "structure_mapping_status"].iloc[0] == "resolved_downloaded"
    assert out.loc[out["Sample_ID"] == "S2", "structure_mapping_status"].iloc[0] == "unresolved"
    assert unresolved["Sample_ID"].tolist() == ["S2"]
    assert payload["structure_selected_source_counts"]["PDB"] == 1
