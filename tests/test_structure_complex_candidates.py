from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from src.structure_complex_candidates import build_complex_candidate_tables


PDB_COMPLEX_CIF = """data_TEST
#
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'Antigen protein'
2 polymer 'Fab heavy chain'
3 polymer 'Fab light chain'
#
loop_
_struct_asym.id
_struct_asym.pdbx_blank_PDB_chainid_flag
_struct_asym.entity_id
_struct_asym.details
A N 1 ?
H N 2 ?
L N 3 ?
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
ATOM 2 C CA . GLY H 2 1 ? 3.0 0.0 0.0 1.00 10.0 ? 1 GLY H CA 1
ATOM 3 C CA . SER L 3 1 ? 10.0 0.0 0.0 1.00 10.0 ? 1 SER L CA 1
#
"""


def test_build_complex_candidate_tables(tmp_path: Path) -> None:
    raw_pdb_dir = tmp_path / "pdb"
    raw_pdb_dir.mkdir(parents=True)
    (raw_pdb_dir / "1ABC.cif").write_text(PDB_COMPLEX_CIF, encoding="utf-8")

    structure_ready = pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "structure_selected_source": "PDB",
                "structure_selected_id": "1ABC",
                "structure_local_path": str(raw_pdb_dir / "1ABC.cif"),
                "pdb_best_entity_id": 1.0,
                "receptor_type": "Antibody",
            }
        ]
    )

    structure_ready_csv = tmp_path / "structure_ready.csv"
    entity_inventory_csv = tmp_path / "entities.csv"
    candidate_csv = tmp_path / "candidates.csv"
    summary_json = tmp_path / "summary.json"
    structure_ready.to_csv(structure_ready_csv, index=False)

    def fake_fetch_json(url: str, session):
        if url.endswith("/entry/1ABC"):
            return {
                "rcsb_entry_container_identifiers": {
                    "polymer_entity_ids": ["1", "2", "3"],
                }
            }
        if url.endswith("/polymer_entity/1ABC/1"):
            return {
                "rcsb_polymer_entity": {"pdbx_description": "Antigen protein"},
                "entity_poly": {"type": "polypeptide(L)", "rcsb_entity_polymer_type": "Protein"},
                "rcsb_polymer_entity_container_identifiers": {"asym_ids": ["A"], "auth_asym_ids": ["A"], "uniprot_ids": ["P11111"]},
                "rcsb_polymer_entity_feature": [],
            }
        if url.endswith("/polymer_entity/1ABC/2"):
            return {
                "rcsb_polymer_entity": {"pdbx_description": "Fab heavy chain"},
                "entity_poly": {"type": "polypeptide(L)", "rcsb_entity_polymer_type": "Protein"},
                "rcsb_polymer_entity_container_identifiers": {"asym_ids": ["H"], "auth_asym_ids": ["H"], "uniprot_ids": []},
                "rcsb_polymer_entity_feature": [{"type": "IMGT_ANTIBODY_RECEPTOR_TYPE", "name": "IG"}],
            }
        if url.endswith("/polymer_entity/1ABC/3"):
            return {
                "rcsb_polymer_entity": {"pdbx_description": "Fab light chain"},
                "entity_poly": {"type": "polypeptide(L)", "rcsb_entity_polymer_type": "Protein"},
                "rcsb_polymer_entity_container_identifiers": {"asym_ids": ["L"], "auth_asym_ids": ["L"], "uniprot_ids": []},
                "rcsb_polymer_entity_feature": [{"type": "IMGT_ANTIBODY_RECEPTOR_TYPE", "name": "IG"}],
            }
        return None

    import src.structure_complex_candidates as mod

    original = mod.fetch_json
    mod.fetch_json = fake_fetch_json

    try:
        summary = build_complex_candidate_tables(
            structure_ready_csv=structure_ready_csv,
            raw_pdb_dir=raw_pdb_dir,
            entity_inventory_csv=entity_inventory_csv,
            candidate_csv=candidate_csv,
            summary_json=summary_json,
        )
    finally:
        mod.fetch_json = original

    entities = pd.read_csv(entity_inventory_csv)
    candidates = pd.read_csv(candidate_csv)
    payload = json.loads(summary_json.read_text(encoding="utf-8"))

    assert summary["complex_candidate_rows"] == 1
    assert entities["is_antibody_like"].sum() == 2
    assert bool(candidates["complex_candidate_flag"].iloc[0]) is True
    assert candidates["complex_candidate_reason"].iloc[0] == "counterpart_entity_with_direct_contact"
    assert payload["complex_candidate_unique_pdb"] == 1
