from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from iedb_affinity.clean_iedb import clean_iedb_exports


def test_clean_iedb_exports_end_to_end(tmp_path: Path) -> None:
    input_dir = tmp_path / "raw"
    output_dir = tmp_path / "processed"
    input_dir.mkdir()
    output_dir.mkdir()

    pd.DataFrame(
        [
            {
                "Epitope Sequence": "SIINFEKL",
                "Antigen Name": "Spike glycoprotein",
                "UniProt ID": "P0DTC2",
                "Quantitative Measurement": "<50",
                "Unit": "nM",
                "Assay Type": "IC50 competitive binding",
                "PMID": "12345678",
            },
            {
                "Epitope Sequence": "BAD*SEQ",
                "Antigen Name": "Spike glycoprotein",
                "UniProt ID": "P0DTC2",
                "Quantitative Measurement": "100",
                "Unit": "nM",
                "Assay Type": "IC50 competitive binding",
                "PMID": "99999999",
            },
        ]
    ).to_csv(input_dir / "b_cell_ic50.csv", index=False)

    pd.DataFrame(
        [
            {
                "Linear Sequence": "NLVPMVATV",
                "Source Antigen Name": "pp65",
                "Source Antigen UniProt ID": "P06725",
                "Measured Response": "0.02",
                "Measurement Unit": "uM",
                "Method": "KD by SPR",
                "DOI": "10.1000/test-doi",
            }
        ]
    ).to_csv(input_dir / "t_cell_kd.csv", index=False)

    output_csv = output_dir / "iedb_affinity_cleaned.csv"
    output_summary = output_dir / "iedb_affinity_summary.json"

    clean_iedb_exports(
        input_dir=input_dir,
        output_csv=output_csv,
        output_summary=output_summary,
    )

    cleaned = pd.read_csv(output_csv)
    assert len(cleaned) == 2
    assert set(cleaned["receptor_type"]) == {"Antibody", "TCR"}
    assert cleaned.loc[cleaned["epitope_sequence"] == "SIINFEKL", "affinity_bucket"].item() == "high"
    assert cleaned.loc[cleaned["epitope_sequence"] == "NLVPMVATV", "affinity_nM"].item() == 20.0
    assert cleaned.loc[
        cleaned["epitope_sequence"] == "NLVPMVATV", "recommended_binary_set"
    ].item() in {True, "True"}

    summary = json.loads(output_summary.read_text(encoding="utf-8"))
    assert summary["cleaned_record_count"] == 2
    assert summary["receptor_type_counts"]["Antibody"] == 1
    assert summary["receptor_type_counts"]["TCR"] == 1


def test_clean_iedb_exports_with_real_iedb_headers(tmp_path: Path) -> None:
    input_dir = tmp_path / "raw"
    output_dir = tmp_path / "processed"
    input_dir.mkdir()
    output_dir.mkdir()

    pd.DataFrame(
        [
            {
                "Epitope - Name": "DAEFRHDSGYEVHHQK",
                "Epitope - Molecule Parent": "Amyloid-beta precursor protein",
                "Epitope - Source Molecule IRI": "https://www.uniprot.org/uniprot/P05067.3",
                "Assay - Method": "inhibition by antigen (~ IC50)",
                "Assay - Response measured": "dissociation constant KD",
                "Assay - Units": "nM",
                "Assay - Quantitative measurement": "34",
                "Reference - PMID": "15708434",
            }
        ]
    ).to_csv(input_dir / "b_cell_real_headers.csv", index=False)

    pd.DataFrame(
        [
            {
                "Epitope - Name": "KAVYNFATM",
                "Assay Antigen - Molecule Parent": "Pre-glycoprotein polyprotein GP complex",
                "Assay Antigen - Molecule Parent IRI": "http://www.uniprot.org/uniprot/P09991",
                "Assay - Method": "surface plasmon resonance (SPR)",
                "Assay - Response measured": "dissociation constant KD",
                "Assay - Units": "nM",
                "Assay - Quantitative measurement": "6000",
                "Reference - PMID": "10993729",
            },
        ]
    ).to_csv(input_dir / "t_cell_real_headers.csv", index=False)

    output_csv = output_dir / "iedb_affinity_cleaned.csv"
    output_summary = output_dir / "iedb_affinity_summary.json"

    clean_iedb_exports(
        input_dir=input_dir,
        output_csv=output_csv,
        output_summary=output_summary,
    )

    cleaned = pd.read_csv(output_csv)
    assert len(cleaned) == 2
    assert set(cleaned["receptor_type"]) == {"Antibody", "TCR"}
    assert cleaned.loc[cleaned["receptor_type"] == "Antibody", "antigen_id"].item() == "P05067"
    assert cleaned.loc[cleaned["receptor_type"] == "TCR", "antigen_id"].item() == "P09991"


def test_clean_iedb_exports_writes_strict_subsets(tmp_path: Path) -> None:
    input_dir = tmp_path / "raw"
    output_dir = tmp_path / "processed"
    input_dir.mkdir()
    output_dir.mkdir()

    pd.DataFrame(
        [
            {
                "Epitope - Name": "QQQQQQQQ",
                "Assay - Method": "surface plasmon resonance (SPR)",
                "Assay - Response measured": "dissociation constant KD",
                "Assay - Units": "nM",
                "Assay - Quantitative measurement": "12",
                "Assay Antibody - Antibody Name": "mAb-1",
                "Reference - PMID": "11111111",
            },
            {
                "Epitope - Name": "RRRRRRRR",
                "Assay - Method": "inhibition by antigen (~ IC50)",
                "Assay - Response measured": "half maximal inhibitory concentration (IC50)",
                "Assay - Units": "nM",
                "Assay - Quantitative measurement": "1500",
                "Assay Antibody - Antibody Name": "mAb-2",
                "Reference - PMID": "22222222",
            },
        ]
    ).to_csv(input_dir / "b_cell.csv", index=False)

    pd.DataFrame(
        [
            {
                "Epitope - Name": "SSSSSSSS",
                "Assay - Method": "binding assay",
                "Assay - Response measured": "dissociation constant KD",
                "Assay - Units": "nM",
                "Assay - Quantitative measurement": "2200",
                "Effector Cell - TCR Name": "TCR-1",
                "Reference - PMID": "33333333",
            },
            {
                "Epitope - Name": "TTTTTTTT",
                "Assay - Method": "binding assay",
                "Assay - Response measured": "dissociation constant KD",
                "Assay - Units": "nM",
                "Assay - Quantitative measurement": "18",
                "Reference - PMID": "44444444",
            },
        ]
    ).to_csv(input_dir / "t_cell.csv", index=False)

    output_csv = output_dir / "iedb_affinity_cleaned.csv"
    output_summary = output_dir / "iedb_affinity_summary.json"
    strict_core_csv = output_dir / "iedb_affinity_strict_core.csv"
    strict_plus_csv = output_dir / "iedb_affinity_strict_plus_ic50_like.csv"
    strict_summary = output_dir / "iedb_affinity_strict_summary.json"

    clean_iedb_exports(
        input_dir=input_dir,
        output_csv=output_csv,
        output_summary=output_summary,
        strict_core_output_csv=strict_core_csv,
        strict_plus_ic50_like_output_csv=strict_plus_csv,
        strict_output_summary=strict_summary,
    )

    strict_core = pd.read_csv(strict_core_csv)
    strict_plus = pd.read_csv(strict_plus_csv)
    strict_summary_payload = json.loads(strict_summary.read_text(encoding="utf-8"))

    assert set(strict_core["epitope_sequence"]) == {"QQQQQQQQ", "SSSSSSSS"}
    assert set(strict_plus["epitope_sequence"]) == {"QQQQQQQQ", "RRRRRRRR", "SSSSSSSS"}
    assert set(strict_core["receptor_type"]) == {"Antibody", "TCR"}
    assert strict_summary_payload["strict_core_record_count"] == 2
    assert strict_summary_payload["strict_plus_ic50_like_record_count"] == 3
