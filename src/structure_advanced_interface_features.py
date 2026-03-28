from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from structure_basic_features import extract_atom_dataframe


HYDROPHOBIC_RESIDUES = {"A", "C", "F", "I", "L", "M", "P", "V", "W", "Y"}
CONTACT_DISTANCE_ANGSTROM = 5.0
ATOM_CHUNK_SIZE = 500


def normalize_missing(value: object) -> str | None:
    if value is None:
        return None
    if isinstance(value, float) and math.isnan(value):
        return None
    text = str(value).strip()
    if not text or text in {"?", ".", "nan", "None"}:
        return None
    return text


def normalize_entity_id(value: object) -> str | None:
    text = normalize_missing(value)
    if text is None:
        return None
    try:
        return str(int(float(text)))
    except ValueError:
        return text


def parse_entity_id_list(value: object) -> list[str]:
    text = normalize_missing(value)
    if text is None:
        return []
    parsed: list[str] = []
    for token in text.split("|"):
        entity_id = normalize_entity_id(token)
        if entity_id is not None:
            parsed.append(entity_id)
    return parsed


def build_residue_keys(atom_frame: pd.DataFrame) -> pd.DataFrame:
    frame = atom_frame.copy()
    frame["res_chain"] = frame.get("auth_asym_id", frame.get("label_asym_id")).fillna(frame.get("label_asym_id"))
    seq_series = frame.get("auth_seq_id")
    if seq_series is None:
        seq_series = frame.get("label_seq_id")
    frame["res_seq"] = seq_series.fillna(frame.get("label_seq_id"))
    frame["res_name"] = frame.get("auth_comp_id", frame.get("label_comp_id")).fillna(frame.get("label_comp_id"))
    frame["entity_id"] = frame.get("label_entity_id").map(normalize_entity_id)
    return frame


def filter_heavy_atoms(atom_frame: pd.DataFrame) -> pd.DataFrame:
    if atom_frame.empty:
        return atom_frame.copy()
    frame = build_residue_keys(atom_frame)
    type_series = frame.get("type_symbol", pd.Series(dtype=object)).fillna("")
    group_series = frame.get("group_pdb", pd.Series(dtype=object)).fillna("")
    filtered = frame[
        (type_series != "H")
        & group_series.eq("ATOM")
        & frame["entity_id"].notna()
        & frame["res_chain"].notna()
        & frame["res_seq"].notna()
        & frame["res_name"].notna()
        & frame[["x", "y", "z"]].notna().all(axis=1)
    ].copy()
    filtered["residue_key"] = (
        filtered["entity_id"].astype(str)
        + "|"
        + filtered["res_chain"].astype(str)
        + "|"
        + filtered["res_seq"].astype(str)
        + "|"
        + filtered["res_name"].astype(str)
    )
    return filtered


def is_hydrophobic_residue(res_name: object) -> bool:
    residue = normalize_missing(res_name)
    if residue is None:
        return False
    residue = residue.upper()
    if len(residue) == 1:
        return residue in HYDROPHOBIC_RESIDUES

    aa3_to_aa1 = {
        "ALA": "A",
        "CYS": "C",
        "PHE": "F",
        "ILE": "I",
        "LEU": "L",
        "MET": "M",
        "PRO": "P",
        "VAL": "V",
        "TRP": "W",
        "TYR": "Y",
    }
    return aa3_to_aa1.get(residue, "") in HYDROPHOBIC_RESIDUES


def compute_residue_contact_sets(
    antigen_atoms: pd.DataFrame,
    receptor_atoms: pd.DataFrame,
    threshold: float = CONTACT_DISTANCE_ANGSTROM,
) -> tuple[set[tuple[str, str]], int, float | None]:
    if antigen_atoms.empty or receptor_atoms.empty:
        return set(), 0, None

    receptor_coords = receptor_atoms[["x", "y", "z"]].to_numpy(dtype=float)
    receptor_residue_keys = receptor_atoms["residue_key"].to_numpy(dtype=object)
    antigen_coords = antigen_atoms[["x", "y", "z"]].to_numpy(dtype=float)
    antigen_residue_keys = antigen_atoms["residue_key"].to_numpy(dtype=object)

    threshold_sq = threshold * threshold
    min_sq: float | None = None
    atom_contact_count = 0
    residue_pairs: set[tuple[str, str]] = set()

    for start in range(0, len(antigen_coords), ATOM_CHUNK_SIZE):
        antigen_chunk = antigen_coords[start : start + ATOM_CHUNK_SIZE]
        diff = antigen_chunk[:, None, :] - receptor_coords[None, :, :]
        sq = np.sum(diff * diff, axis=2)
        local_min = float(np.min(sq))
        if min_sq is None or local_min < min_sq:
            min_sq = local_min

        contact_indices = np.argwhere(sq <= threshold_sq)
        atom_contact_count += int(len(contact_indices))
        for antigen_idx, receptor_idx in contact_indices:
            residue_pairs.add(
                (
                    str(antigen_residue_keys[start + int(antigen_idx)]),
                    str(receptor_residue_keys[int(receptor_idx)]),
                )
            )

    return residue_pairs, atom_contact_count, (float(np.sqrt(min_sq)) if min_sq is not None else None)


def summarize_contact_graph(
    residue_pairs: set[tuple[str, str]],
    antigen_atoms: pd.DataFrame,
    receptor_atoms: pd.DataFrame,
) -> dict[str, float | int | None]:
    if not residue_pairs:
        return {
            "feature_interface_contact_residue_pair_count": 0,
            "feature_interface_antigen_residue_count": 0,
            "feature_interface_receptor_residue_count": 0,
            "feature_interface_network_density": 0.0,
            "feature_interface_network_centrality": 0.0,
            "feature_hydrophobic_match_count": 0,
            "feature_hydrophobic_match_fraction": 0.0,
        }

    antigen_residue_table = antigen_atoms[["residue_key", "res_name"]].drop_duplicates()
    receptor_residue_table = receptor_atoms[["residue_key", "res_name"]].drop_duplicates()
    antigen_residue_name = dict(antigen_residue_table.itertuples(index=False, name=None))
    receptor_residue_name = dict(receptor_residue_table.itertuples(index=False, name=None))

    antigen_nodes: dict[str, int] = {}
    receptor_nodes: dict[str, int] = {}
    hydrophobic_match_count = 0

    for antigen_key, receptor_key in residue_pairs:
        antigen_nodes[antigen_key] = antigen_nodes.get(antigen_key, 0) + 1
        receptor_nodes[receptor_key] = receptor_nodes.get(receptor_key, 0) + 1
        if is_hydrophobic_residue(antigen_residue_name.get(antigen_key)) and is_hydrophobic_residue(
            receptor_residue_name.get(receptor_key)
        ):
            hydrophobic_match_count += 1

    antigen_count = len(antigen_nodes)
    receptor_count = len(receptor_nodes)
    edge_count = len(residue_pairs)
    density = float(edge_count / (antigen_count * receptor_count)) if antigen_count and receptor_count else 0.0

    normalized_degrees: list[float] = []
    if receptor_count:
        normalized_degrees.extend(count / receptor_count for count in antigen_nodes.values())
    if antigen_count:
        normalized_degrees.extend(count / antigen_count for count in receptor_nodes.values())
    mean_centrality = float(sum(normalized_degrees) / len(normalized_degrees)) if normalized_degrees else 0.0

    return {
        "feature_interface_contact_residue_pair_count": edge_count,
        "feature_interface_antigen_residue_count": antigen_count,
        "feature_interface_receptor_residue_count": receptor_count,
        "feature_interface_network_density": density,
        "feature_interface_network_centrality": mean_centrality,
        "feature_hydrophobic_match_count": hydrophobic_match_count,
        "feature_hydrophobic_match_fraction": float(hydrophobic_match_count / edge_count) if edge_count else 0.0,
    }


def compute_interface_features_for_complex(
    structure_path: Path,
    target_entity_id: str,
    receptor_entity_ids: list[str],
) -> dict[str, object]:
    atom_frame = extract_atom_dataframe(structure_path.read_text(encoding="utf-8", errors="ignore").splitlines())
    heavy_atoms = filter_heavy_atoms(atom_frame)

    antigen_atoms = heavy_atoms[heavy_atoms["entity_id"] == target_entity_id].copy()
    receptor_atoms = heavy_atoms[heavy_atoms["entity_id"].isin(receptor_entity_ids)].copy()

    residue_pairs, atom_contact_count, min_distance = compute_residue_contact_sets(antigen_atoms, receptor_atoms)
    graph_summary = summarize_contact_graph(residue_pairs, antigen_atoms, receptor_atoms)

    return {
        "structure_local_path": str(structure_path),
        "feature_target_entity_id": target_entity_id,
        "feature_receptor_entity_ids": "|".join(receptor_entity_ids),
        "feature_interface_contact_atom_pair_count": atom_contact_count,
        "feature_interface_min_heavy_atom_distance": min_distance,
        "feature_shape_complementarity": pd.NA,
        "feature_hbond_count": pd.NA,
        "feature_delta_sasa": pd.NA,
        **graph_summary,
    }


def detect_external_tool_status() -> dict[str, bool]:
    import shutil

    return {
        "apbs_available": shutil.which("apbs") is not None,
        "pdb2pqr_available": shutil.which("pdb2pqr") is not None,
        "msms_available": shutil.which("msms") is not None,
        "hbplus_available": shutil.which("hbplus") is not None,
        "fade_available": shutil.which("fade") is not None,
    }


def build_advanced_interface_feature_tables(
    candidate_csv: Path,
    structure_feature_csv: Path,
    sample_feature_csv: Path,
    summary_json: Path,
) -> dict[str, object]:
    candidates = pd.read_csv(candidate_csv, low_memory=False)
    complex_rows = candidates[
        candidates["complex_candidate_flag"].fillna(False)
        & candidates["structure_local_path"].notna()
        & candidates["pdb_best_entity_id"].notna()
        & candidates["complex_receptor_entity_ids"].notna()
    ].copy()

    complex_rows["feature_target_entity_id"] = complex_rows["pdb_best_entity_id"].map(normalize_entity_id)
    complex_rows["feature_receptor_entity_ids"] = complex_rows["complex_receptor_entity_ids"].astype(str)

    structure_index = (
        complex_rows[
            [
                "structure_local_path",
                "structure_selected_id",
                "feature_target_entity_id",
                "feature_receptor_entity_ids",
            ]
        ]
        .drop_duplicates()
        .sort_values(
            [
                "structure_selected_id",
                "feature_target_entity_id",
                "feature_receptor_entity_ids",
                "structure_local_path",
            ]
        )
        .reset_index(drop=True)
    )

    feature_rows: list[dict[str, object]] = []
    for row in structure_index.itertuples(index=False):
        receptor_entity_ids = parse_entity_id_list(row.feature_receptor_entity_ids)
        if not receptor_entity_ids:
            continue
        feature_rows.append(
            {
                "structure_id": row.structure_selected_id,
                **compute_interface_features_for_complex(
                    structure_path=Path(row.structure_local_path),
                    target_entity_id=str(row.feature_target_entity_id),
                    receptor_entity_ids=receptor_entity_ids,
                ),
            }
        )

    structure_features = pd.DataFrame(feature_rows)
    sample_features = complex_rows.merge(
        structure_features,
        left_on=[
            "structure_local_path",
            "structure_selected_id",
            "feature_target_entity_id",
            "feature_receptor_entity_ids",
        ],
        right_on=[
            "structure_local_path",
            "structure_id",
            "feature_target_entity_id",
            "feature_receptor_entity_ids",
        ],
        how="left",
    )

    structure_feature_csv.parent.mkdir(parents=True, exist_ok=True)
    sample_feature_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    structure_features.to_csv(structure_feature_csv, index=False, encoding="utf-8-sig")
    sample_features.to_csv(sample_feature_csv, index=False, encoding="utf-8-sig")

    tool_status = detect_external_tool_status()
    summary = {
        "input_candidate_file": candidate_csv.name,
        "input_complex_row_count": int(len(complex_rows)),
        "unique_interface_structure_count": int(len(structure_features)),
        "sample_row_count": int(len(sample_features)),
        "receptor_type_counts": sample_features["receptor_type"].value_counts(dropna=False).sort_index().to_dict()
        if not sample_features.empty
        else {},
        "non_null_feature_counts": {
            "feature_interface_contact_atom_pair_count": int(
                structure_features["feature_interface_contact_atom_pair_count"].notna().sum()
            )
            if not structure_features.empty
            else 0,
            "feature_interface_contact_residue_pair_count": int(
                structure_features["feature_interface_contact_residue_pair_count"].notna().sum()
            )
            if not structure_features.empty
            else 0,
            "feature_interface_network_density": int(
                structure_features["feature_interface_network_density"].notna().sum()
            )
            if not structure_features.empty
            else 0,
            "feature_hydrophobic_match_count": int(
                structure_features["feature_hydrophobic_match_count"].notna().sum()
            )
            if not structure_features.empty
            else 0,
        },
        "external_tool_status": tool_status,
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Extract advanced interface features for contact-confirmed antigen-receptor complexes."
    )
    parser.add_argument(
        "--candidate-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_baseline_all_species_complex_candidates.csv"),
    )
    parser.add_argument(
        "--structure-feature-csv",
        type=Path,
        default=Path("data/target/processed/features/iedb_baseline_all_species_advanced_interface_features.csv"),
    )
    parser.add_argument(
        "--sample-feature-csv",
        type=Path,
        default=Path("data/target/processed/features/iedb_baseline_all_species_sample_with_advanced_interface_features.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_baseline_all_species_advanced_interface_features_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_advanced_interface_feature_tables(
        candidate_csv=args.candidate_csv,
        structure_feature_csv=args.structure_feature_csv,
        sample_feature_csv=args.sample_feature_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
