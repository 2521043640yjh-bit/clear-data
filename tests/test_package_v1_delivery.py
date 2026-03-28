from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from src.package_v1_delivery import build_v1_delivery_package


def test_build_v1_delivery_package(tmp_path: Path) -> None:
    structure_ready = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "epitope_sequence": "AIL",
                "receptor_type": "Antibody",
                "antigen_name": "Ag1",
                "antigen_id": "P11111",
                "affinity_measure_type": "KD",
                "affinity_relation": "=",
                "affinity_value_raw": 10.0,
                "affinity_unit_raw": "nM",
                "affinity_nM": 10.0,
                "affinity_bucket": "high",
                "structure_selected_source": "PDB",
                "structure_selected_id": "1ABC",
                "structure_available": True,
                "structure_mapping_status": "resolved_downloaded",
                "structure_local_path": "D:/structures/1ABC.cif",
            },
            {
                "Sample_ID": "S2",
                "epitope_sequence": "DDD",
                "receptor_type": "TCR",
                "antigen_name": "Ag2",
                "antigen_id": "P22222",
                "affinity_measure_type": "KD",
                "affinity_relation": "=",
                "affinity_value_raw": 5000.0,
                "affinity_unit_raw": "nM",
                "affinity_nM": 5000.0,
                "affinity_bucket": "low",
                "structure_selected_source": "unresolved",
                "structure_selected_id": None,
                "structure_available": False,
                "structure_mapping_status": "unresolved",
                "structure_local_path": None,
            },
            {
                "Sample_ID": "S3",
                "epitope_sequence": "AAA",
                "receptor_type": "TCR",
                "antigen_name": "Ag3",
                "antigen_id": "P33333",
                "affinity_measure_type": "KD",
                "affinity_relation": "=",
                "affinity_value_raw": 150.0,
                "affinity_unit_raw": "nM",
                "affinity_nM": 150.0,
                "affinity_bucket": "medium",
                "structure_selected_source": "AlphaFold",
                "structure_selected_id": "AF-X",
                "structure_available": True,
                "structure_mapping_status": "resolved_downloaded",
                "structure_local_path": "D:/structures/AF-X.cif",
            },
        ]
    )
    sample_features = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "declared_sequence_length": 100,
                "residue_coverage": 0.8,
                "residue_coverage_capped": 0.8,
                "pdb_resolution_high": 2.0,
                "alphafold_global_confidence": None,
                "estimated_mean_plddt": None,
                "atom_count": 1000,
                "heavy_atom_count": 900,
                "hydrogen_atom_count": 100,
                "hetero_atom_count": 0,
                "model_count": 1,
                "unique_chain_count": 1,
                "modeled_residue_count": 90,
                "modeled_residue_position_count": 80,
                "mean_occupancy": 1.0,
                "mean_b_iso_or_equiv": 20.0,
                "std_b_iso_or_equiv": 5.0,
                "centroid_x": 1.0,
                "centroid_y": 2.0,
                "centroid_z": 3.0,
                "span_x": 10.0,
                "span_y": 11.0,
                "span_z": 12.0,
                "bbox_volume": 1320.0,
                "radius_of_gyration": 18.0,
                "chain_residue_count_mean": 90.0,
                "chain_residue_count_min": 90,
                "chain_residue_count_max": 90,
                "mean_atoms_per_residue": 11.1,
            }
        ]
    )
    epitope_mapping = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "sequence_accession": "P11111",
                "antigen_sequence_length": 100,
                "epitope_match_status": "unique_match",
                "epitope_match_count": 1,
                "epitope_match_start": 5,
                "epitope_match_end": 7,
            },
            {
                "Sample_ID": "S2",
                "sequence_accession": "P22222",
                "antigen_sequence_length": 80,
                "epitope_match_status": "multiple_match",
                "epitope_match_count": 2,
                "epitope_match_start": None,
                "epitope_match_end": None,
            },
            {
                "Sample_ID": "S3",
                "sequence_accession": "P33333",
                "antigen_sequence_length": 60,
                "epitope_match_status": "unique_match",
                "epitope_match_count": 1,
                "epitope_match_start": 1,
                "epitope_match_end": 3,
            },
        ]
    )
    complex_candidates = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "complex_candidate_flag": True,
                "complex_candidate_reason": "counterpart_entity_with_direct_contact",
                "complex_receptor_entity_count": 2,
                "complex_receptor_entity_ids": "2|3",
                "complex_has_antibody_entity": True,
                "complex_has_tcr_entity": False,
                "complex_has_mhc_entity": False,
                "complex_has_beta2m_entity": False,
                "complex_has_peptide_entity": False,
                "complex_min_heavy_atom_distance": 3.2,
            },
            {
                "Sample_ID": "S2",
                "complex_candidate_flag": False,
                "complex_candidate_reason": "no_counterpart_entity",
                "complex_receptor_entity_count": 0,
                "complex_receptor_entity_ids": None,
                "complex_has_antibody_entity": False,
                "complex_has_tcr_entity": False,
                "complex_has_mhc_entity": False,
                "complex_has_beta2m_entity": False,
                "complex_has_peptide_entity": False,
                "complex_min_heavy_atom_distance": None,
            },
        ]
    )
    split = pd.DataFrame(
        [
            {"Sample_ID": "S1", "Set": "train"},
            {"Sample_ID": "S2", "Set": "test"},
            {"Sample_ID": "S3", "Set": "val"},
        ]
    )

    structure_ready_csv = tmp_path / "structure_ready.csv"
    sample_feature_csv = tmp_path / "sample_features.csv"
    split_csv = tmp_path / "split.csv"
    epitope_mapping_csv = tmp_path / "epitope_mapping.csv"
    complex_candidate_csv = tmp_path / "complex_candidates.csv"
    features_csv = tmp_path / "all_features.csv"
    labels_csv = tmp_path / "all_labels.csv"
    metadata_csv = tmp_path / "metadata.csv"
    split_out_csv = tmp_path / "data_split.csv"
    summary_json = tmp_path / "summary.json"

    structure_ready.to_csv(structure_ready_csv, index=False)
    sample_features.to_csv(sample_feature_csv, index=False)
    split.to_csv(split_csv, index=False)
    epitope_mapping.to_csv(epitope_mapping_csv, index=False)
    complex_candidates.to_csv(complex_candidate_csv, index=False)

    summary = build_v1_delivery_package(
        structure_ready_csv=structure_ready_csv,
        sample_feature_csv=sample_feature_csv,
        split_csv=split_csv,
        epitope_mapping_csv=epitope_mapping_csv,
        complex_candidate_csv=complex_candidate_csv,
        output_features_csv=features_csv,
        output_labels_csv=labels_csv,
        output_metadata_csv=metadata_csv,
        output_split_csv=split_out_csv,
        output_summary_json=summary_json,
    )

    all_features = pd.read_csv(features_csv)
    metadata = pd.read_csv(metadata_csv)
    split_out = pd.read_csv(split_out_csv)
    labels = pd.read_csv(labels_csv, header=None)
    payload = json.loads(summary_json.read_text(encoding="utf-8"))

    assert summary["row_count"] == 2
    assert all_features["Sample_ID"].tolist() == ["S1", "S2"]
    assert labels[0].tolist() == [1, 0]
    assert split_out["set"].tolist() == ["train", "test"]
    assert metadata["Label"].tolist() == [1, 0]
    assert round(all_features.loc[all_features["Sample_ID"] == "S1", "feature_affinity_pIC50"].iloc[0], 3) == 8.0
    assert payload["structure_available_count"] == 1
    assert payload["epitope_unique_match_count"] == 1
    assert payload["complex_candidate_count"] == 1
    assert int(all_features.loc[all_features["Sample_ID"] == "S1", "feature_complex_candidate"].iloc[0]) == 1
