from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from src.structure_basic_features import (
    build_basic_structure_feature_tables,
    extract_structure_features,
)


PDB_CIF = """data_TEST
#
_entity_poly.pdbx_seq_one_letter_code_can ACD
#
_exptl.method 'X-RAY DIFFRACTION'
#
_reflns.d_resolution_high 2.5
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . ALA A 1 1 ? 0.0 0.0 0.0 1.00 10.0 ? 1 ALA A CA 1
ATOM 2 N N . ALA A 1 1 ? 1.0 0.0 0.0 1.00 12.0 ? 1 ALA A N 1
ATOM 3 H H . ALA A 1 1 ? 0.0 1.0 0.0 1.00 14.0 ? 1 ALA A H 1
ATOM 4 C CA . GLY A 1 2 ? 0.0 0.0 1.0 1.00 16.0 ? 2 GLY A CA 1
HETATM 5 O O . HOH B 2 . ? 3.0 3.0 3.0 1.00 20.0 ? . HOH B O 1
#
"""


AF_CIF = """data_AF_TEST
#
_ma_qa_metric_global.metric_value 80.5
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
_entity_poly_seq.hetero
1 1 ALA n
1 2 GLY n
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
_atom_site.auth_comp_id
ATOM 1 C CA . ALA A 1 1 ? 0.0 0.0 0.0 1.00 70.0 ? 1 A 1 ALA
ATOM 2 C CA . GLY A 1 2 ? 0.0 0.0 2.0 1.00 90.0 ? 2 A 1 GLY
#
"""


def test_extract_structure_features_for_pdb(tmp_path: Path) -> None:
    cif_path = tmp_path / "test_pdb.cif"
    cif_path.write_text(PDB_CIF, encoding="utf-8")

    features = extract_structure_features(cif_path, "PDB", "1ABC", target_entity_id="1")

    assert features["structure_source"] == "PDB"
    assert features["feature_target_entity_id"] == "1"
    assert features["declared_sequence_length"] == 3
    assert features["modeled_residue_count"] == 2
    assert round(features["residue_coverage"], 4) == round(2 / 3, 4)
    assert round(features["residue_coverage_capped"], 4) == round(2 / 3, 4)
    assert features["unique_chain_count"] == 1
    assert features["atom_count"] == 4
    assert features["hydrogen_atom_count"] == 1
    assert features["hetero_atom_count"] == 0
    assert features["pdb_experimental_method"] == "X-RAY DIFFRACTION"
    assert features["pdb_resolution_high"] == 2.5


def test_build_basic_structure_feature_tables(tmp_path: Path) -> None:
    pdb_path = tmp_path / "pdb.cif"
    af_path = tmp_path / "af.cif"
    pdb_path.write_text(PDB_CIF, encoding="utf-8")
    af_path.write_text(AF_CIF, encoding="utf-8")

    structure_ready = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "receptor_type": "Antibody",
                "structure_available": True,
                "structure_local_path": str(pdb_path),
                "structure_selected_source": "PDB",
                "structure_selected_id": "1ABC",
                "pdb_best_entity_id": 1.0,
            },
            {
                "Sample_ID": "S2",
                "receptor_type": "TCR",
                "structure_available": True,
                "structure_local_path": str(af_path),
                "structure_selected_source": "AlphaFold",
                "structure_selected_id": "AF-TEST",
                "pdb_best_entity_id": None,
            },
            {
                "Sample_ID": "S3",
                "receptor_type": "TCR",
                "structure_available": False,
                "structure_local_path": None,
                "structure_selected_source": "unresolved",
                "structure_selected_id": None,
                "pdb_best_entity_id": None,
            },
        ]
    )

    structure_ready_csv = tmp_path / "structure_ready.csv"
    structure_feature_csv = tmp_path / "structure_features.csv"
    sample_feature_csv = tmp_path / "sample_features.csv"
    summary_json = tmp_path / "summary.json"
    structure_ready.to_csv(structure_ready_csv, index=False)

    summary = build_basic_structure_feature_tables(
        structure_ready_csv=structure_ready_csv,
        structure_feature_csv=structure_feature_csv,
        sample_feature_csv=sample_feature_csv,
        summary_json=summary_json,
    )

    structure_features = pd.read_csv(structure_feature_csv)
    sample_features = pd.read_csv(sample_feature_csv)
    payload = json.loads(summary_json.read_text(encoding="utf-8"))

    assert summary["rows_with_local_structure"] == 2
    assert summary["unique_structure_file_count"] == 2
    assert structure_features["structure_source"].tolist() == ["AlphaFold", "PDB"]
    assert sample_features["Sample_ID"].tolist() == ["S1", "S2"]
    assert str(int(sample_features.loc[sample_features["Sample_ID"] == "S1", "feature_target_entity_id"].iloc[0])) == "1"
    assert payload["feature_non_null_counts"]["radius_of_gyration"] == 2
    assert int(
        structure_features.loc[structure_features["structure_source"] == "AlphaFold", "alphafold_global_confidence"].iloc[0]
    ) == 80
    assert structure_features["residue_coverage_capped"].max() <= 1.0
