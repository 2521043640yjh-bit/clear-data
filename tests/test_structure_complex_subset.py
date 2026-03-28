from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from structure_complex_subset import build_complex_binary_subset


def test_build_complex_binary_subset_filters_and_splits(tmp_path: Path) -> None:
    candidate_csv = tmp_path / "candidates.csv"
    output_csv = tmp_path / "subset.csv"
    split_csv = tmp_path / "subset_split.csv"
    summary_json = tmp_path / "summary.json"

    pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "complex_candidate_flag": True,
                "affinity_bucket": "high",
                "structure_selected_id": "1ABC",
                "receptor_type": "Antibody",
            },
            {
                "Sample_ID": "S2",
                "complex_candidate_flag": True,
                "affinity_bucket": "low",
                "structure_selected_id": "2DEF",
                "receptor_type": "TCR",
            },
            {
                "Sample_ID": "S3",
                "complex_candidate_flag": True,
                "affinity_bucket": "medium",
                "structure_selected_id": "3GHI",
                "receptor_type": "Antibody",
            },
            {
                "Sample_ID": "S4",
                "complex_candidate_flag": False,
                "affinity_bucket": "high",
                "structure_selected_id": "4JKL",
                "receptor_type": "Antibody",
            },
        ]
    ).to_csv(candidate_csv, index=False)

    summary = build_complex_binary_subset(
        candidate_csv=candidate_csv,
        output_csv=output_csv,
        split_csv=split_csv,
        summary_json=summary_json,
    )

    subset = pd.read_csv(output_csv)
    split = pd.read_csv(split_csv)

    assert len(subset) == 2
    assert set(subset["Sample_ID"]) == {"S1", "S2"}
    assert set(split["Sample_ID"]) == {"S1", "S2"}
    assert summary["complex_rows_all"] == 3
    assert summary["complex_binary_rows"] == 2
    assert json.loads(summary_json.read_text(encoding="utf-8"))["complex_binary_unique_pdb"] == 2
