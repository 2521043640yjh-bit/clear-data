from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from structure_mapping import (
    PdbCandidate,
    choose_best_pdb_candidate,
    normalize_antigen_accession,
    run_mapping,
)


def test_normalize_antigen_accession_extracts_uniprot_from_url() -> None:
    accession, kind = normalize_antigen_accession("http://www.ncbi.nlm.nih.gov/protein/P05877.1")
    assert accession == "P05877"
    assert kind == "uniprot_like"


def test_normalize_antigen_accession_marks_non_uniprot_accessions() -> None:
    accession, kind = normalize_antigen_accession("http://www.ncbi.nlm.nih.gov/protein/YP_009724390.1")
    assert accession == "YP_009724390"
    assert kind == "non_uniprot_accession"


def test_choose_best_pdb_candidate_prefers_coverage_then_resolution() -> None:
    candidates = [
        PdbCandidate(
            entry_id="1AAA",
            entity_id="1",
            polymer_entity_id="1AAA_1",
            title="fragment",
            method="X-RAY DIFFRACTION",
            resolution=1.2,
            entity_sequence_coverage=1.0,
            reference_sequence_coverage=0.15,
            uniprot_ids=["P12345"],
            rcsb_url="https://www.rcsb.org/structure/1AAA",
            cif_url="https://files.rcsb.org/download/1AAA.cif",
        ),
        PdbCandidate(
            entry_id="2BBB",
            entity_id="1",
            polymer_entity_id="2BBB_1",
            title="better coverage",
            method="ELECTRON MICROSCOPY",
            resolution=3.1,
            entity_sequence_coverage=1.0,
            reference_sequence_coverage=0.92,
            uniprot_ids=["P12345"],
            rcsb_url="https://www.rcsb.org/structure/2BBB",
            cif_url="https://files.rcsb.org/download/2BBB.cif",
        ),
        PdbCandidate(
            entry_id="3CCC",
            entity_id="1",
            polymer_entity_id="3CCC_1",
            title="same coverage worse resolution",
            method="X-RAY DIFFRACTION",
            resolution=2.4,
            entity_sequence_coverage=1.0,
            reference_sequence_coverage=0.92,
            uniprot_ids=["P12345"],
            rcsb_url="https://www.rcsb.org/structure/3CCC",
            cif_url="https://files.rcsb.org/download/3CCC.cif",
        ),
    ]
    best = choose_best_pdb_candidate(candidates)
    assert best is not None
    assert best.entry_id == "3CCC"


def test_run_mapping_reuses_seed_rows(tmp_path: Path) -> None:
    metadata_csv = tmp_path / "metadata.csv"
    seed_csv = tmp_path / "seed.csv"
    output_csv = tmp_path / "output.csv"
    summary_json = tmp_path / "summary.json"

    pd.DataFrame(
        [
            {"antigen_name": "Protein A", "antigen_id": "P12345"},
            {"antigen_name": "Protein B", "antigen_id": "Q67890"},
        ]
    ).to_csv(metadata_csv, index=False)

    pd.DataFrame(
        [
            {
                "antigen_name": "Protein A",
                "antigen_id": "P12345",
                "normalized_accession": "P12345",
                "accession_kind": "uniprot_like",
                "pdb_query_status": "matched",
                "alphafold_query_status": "matched",
                "selected_structure_source": "PDB",
                "selected_structure_id": "1ABC",
                "selected_structure_url": "https://files.rcsb.org/download/1ABC.cif",
            }
        ]
    ).to_csv(seed_csv, index=False)

    summary = run_mapping(
        metadata_csv=metadata_csv,
        output_csv=output_csv,
        summary_json=summary_json,
        seed_mapping_csv=seed_csv,
    )

    output = pd.read_csv(output_csv)
    reused = output[output["antigen_name"] == "Protein A"].iloc[0]

    assert reused["selected_structure_id"] == "1ABC"
    assert summary["seed_reused_count"] == 1
    assert json.loads(summary_json.read_text(encoding="utf-8"))["seed_mapping_file"] == "seed.csv"
