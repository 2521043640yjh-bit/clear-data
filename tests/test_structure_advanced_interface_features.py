from __future__ import annotations

import json
import shutil
from pathlib import Path

import pandas as pd

from src.structure_advanced_interface_features import (
    build_advanced_interface_feature_tables,
    compute_interface_features_for_complex,
)


COMPLEX_CIF = """data_COMPLEX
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
ATOM 2 C CB . ALA A 1 1 ? 1.0 0.0 0.0 1.00 10.0 ? 1 ALA A CB 1
ATOM 3 C CA . VAL A 1 2 ? 0.0 0.0 4.0 1.00 10.0 ? 2 VAL A CA 1
ATOM 4 C CA . LEU B 2 1 ? 0.0 0.0 3.4 1.00 10.0 ? 1 LEU B CA 1
ATOM 5 C CB . LEU B 2 1 ? 1.0 0.0 3.4 1.00 10.0 ? 1 LEU B CB 1
ATOM 6 C CA . ASP B 2 2 ? 10.0 0.0 0.0 1.00 10.0 ? 2 ASP B CA 1
#
"""


def test_compute_interface_features_for_complex(tmp_path: Path) -> None:
    cif_path = tmp_path / "complex.cif"
    cif_path.write_text(COMPLEX_CIF, encoding="utf-8")

    features = compute_interface_features_for_complex(
        structure_path=cif_path,
        target_entity_id="1",
        receptor_entity_ids=["2"],
    )

    assert features["feature_interface_contact_atom_pair_count"] > 0
    assert features["feature_interface_contact_residue_pair_count"] == 2
    assert features["feature_interface_antigen_residue_count"] == 2
    assert features["feature_interface_receptor_residue_count"] == 1
    assert features["feature_hydrophobic_match_count"] == 2
    assert features["feature_interface_network_density"] == 1.0
    assert features["feature_interface_network_centrality"] > 0


def test_build_advanced_interface_feature_tables(tmp_path: Path) -> None:
    cif_path = tmp_path / "complex.cif"
    cif_path.write_text(COMPLEX_CIF, encoding="utf-8")

    candidates = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "receptor_type": "Antibody",
                "structure_local_path": str(cif_path),
                "structure_selected_id": "1ABC",
                "complex_candidate_flag": True,
                "pdb_best_entity_id": 1,
                "complex_receptor_entity_ids": "2",
            },
            {
                "Sample_ID": "S2",
                "receptor_type": "Antibody",
                "structure_local_path": str(cif_path),
                "structure_selected_id": "1ABC",
                "complex_candidate_flag": True,
                "pdb_best_entity_id": 1,
                "complex_receptor_entity_ids": "2",
            },
            {
                "Sample_ID": "S3",
                "receptor_type": "TCR",
                "structure_local_path": str(cif_path),
                "structure_selected_id": "1XYZ",
                "complex_candidate_flag": False,
                "pdb_best_entity_id": 1,
                "complex_receptor_entity_ids": "2",
            },
        ]
    )

    candidate_csv = tmp_path / "candidates.csv"
    structure_feature_csv = tmp_path / "structure_features.csv"
    sample_feature_csv = tmp_path / "sample_features.csv"
    summary_json = tmp_path / "summary.json"
    candidates.to_csv(candidate_csv, index=False)

    summary = build_advanced_interface_feature_tables(
        candidate_csv=candidate_csv,
        structure_feature_csv=structure_feature_csv,
        sample_feature_csv=sample_feature_csv,
        summary_json=summary_json,
    )

    structure_features = pd.read_csv(structure_feature_csv)
    sample_features = pd.read_csv(sample_feature_csv)
    payload = json.loads(summary_json.read_text(encoding="utf-8"))

    assert summary["input_complex_row_count"] == 2
    assert summary["unique_interface_structure_count"] == 1
    assert len(structure_features) == 1
    assert len(sample_features) == 2
    assert int(sample_features["feature_hydrophobic_match_count"].iloc[0]) == 2
    assert payload["external_tool_status"]["hbplus_available"] is (shutil.which("hbplus") is not None)
