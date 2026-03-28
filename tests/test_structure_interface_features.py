from __future__ import annotations

from pathlib import Path

import pandas as pd

from structure_interface_features import (
    build_interface_feature_tables,
    build_residue_labels,
    compute_contact_pairs,
    compute_proxy_scores,
)


def test_compute_contact_pairs_and_proxy_scores() -> None:
    atom_frame = pd.DataFrame(
        [
            {
                "label_entity_id": "3",
                "auth_asym_id": "A",
                "auth_seq_id": 10,
                "auth_comp_id": "LEU",
                "type_symbol": "C",
                "x": 0.0,
                "y": 0.0,
                "z": 0.0,
            },
            {
                "label_entity_id": "1",
                "auth_asym_id": "H",
                "auth_seq_id": 20,
                "auth_comp_id": "VAL",
                "type_symbol": "C",
                "x": 3.0,
                "y": 0.0,
                "z": 0.0,
            },
            {
                "label_entity_id": "3",
                "auth_asym_id": "A",
                "auth_seq_id": 11,
                "auth_comp_id": "ASN",
                "type_symbol": "N",
                "x": 0.0,
                "y": 4.0,
                "z": 0.0,
            },
            {
                "label_entity_id": "2",
                "auth_asym_id": "L",
                "auth_seq_id": 30,
                "auth_comp_id": "SER",
                "type_symbol": "O",
                "x": 0.0,
                "y": 6.5,
                "z": 0.0,
            },
        ]
    )
    labeled = build_residue_labels(atom_frame)
    antigen = labeled[labeled["entity_id"] == "3"].copy()
    receptor = labeled[labeled["entity_id"].isin(["1", "2"])].copy()

    residue_pair_min_distance, atom_pair_count, hbond_count = compute_contact_pairs(antigen, receptor)
    antigen_info = antigen[["residue_key", "residue_aa1"]].drop_duplicates().set_index("residue_key")["residue_aa1"].to_dict()
    receptor_info = receptor[["residue_key", "residue_aa1"]].drop_duplicates().set_index("residue_key")["residue_aa1"].to_dict()
    proxy = compute_proxy_scores(residue_pair_min_distance, antigen_info, receptor_info)

    assert atom_pair_count >= 2
    assert hbond_count >= 1
    assert proxy["feature_hydrophobic_match_count"] >= 1
    assert proxy["feature_interface_contact_residue_pair_count"] == len(residue_pair_min_distance)


def test_build_interface_feature_tables_on_small_subset(tmp_path: Path) -> None:
    cif_path = tmp_path / "toy.cif"
    cif_path.write_text(
        "\n".join(
            [
                "data_toy",
                "#",
                "loop_",
                "_atom_site.group_PDB",
                "_atom_site.type_symbol",
                "_atom_site.label_entity_id",
                "_atom_site.label_asym_id",
                "_atom_site.label_seq_id",
                "_atom_site.label_comp_id",
                "_atom_site.auth_asym_id",
                "_atom_site.auth_seq_id",
                "_atom_site.auth_comp_id",
                "_atom_site.Cartn_x",
                "_atom_site.Cartn_y",
                "_atom_site.Cartn_z",
                "_atom_site.occupancy",
                "_atom_site.B_iso_or_equiv",
                "_atom_site.pdbx_PDB_model_num",
                "ATOM C 3 A 10 LEU A 10 LEU 0.0 0.0 0.0 1.0 10.0 1",
                "ATOM C 1 H 20 VAL H 20 VAL 3.0 0.0 0.0 1.0 10.0 1",
                "#",
            ]
        ),
        encoding="utf-8",
    )

    subset_csv = tmp_path / "subset.csv"
    structure_feature_csv = tmp_path / "features.csv"
    sample_feature_csv = tmp_path / "sample_features.csv"
    summary_json = tmp_path / "summary.json"

    pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "structure_local_path": str(cif_path),
                "structure_selected_id": "TOY1",
                "pdb_best_entity_id": "3",
                "complex_receptor_entity_ids": "1",
                "Label": 1,
                "receptor_type": "Antibody",
            }
        ]
    ).to_csv(subset_csv, index=False)

    summary = build_interface_feature_tables(
        complex_subset_csv=subset_csv,
        structure_feature_csv=structure_feature_csv,
        sample_feature_csv=sample_feature_csv,
        summary_json=summary_json,
        cache_root=tmp_path / "cache",
        use_external_tools=False,
    )

    sample_features = pd.read_csv(sample_feature_csv)
    assert summary["sample_row_count"] == 1
    assert len(sample_features) == 1
    assert "feature_interface_contact_atom_pair_count" in sample_features.columns
