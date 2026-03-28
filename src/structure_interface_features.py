from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

from structure_basic_features import extract_atom_dataframe, read_text_lines
from structure_tool_runners import (
    APBS_EXE,
    APBS_MULTIVALUE_EXE,
    compute_normal_dispersion,
    compute_surface_complementarity,
    count_interface_hbonds,
    ensure_apbs_dx_output,
    ensure_hbplus_output,
    ensure_msms_outputs,
    ensure_multivalue_output,
    ensure_pdb2pqr_outputs,
    export_pdb_variants,
    parse_multivalue_output,
    parse_area_file,
    parse_pqr_atoms,
    parse_vert_file,
    sum_area_for_residues,
    tool_available,
    write_apbs_coords_csv,
)


AA3_TO_1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

HYDROPHOBIC_AA = {"A", "C", "F", "I", "L", "M", "V", "W", "Y"}
HBOND_ATOM_ELEMENTS = {"N", "O", "S"}
MISSING_TOOL_STATUS = "tool_missing"
DEFAULT_CONTACT_THRESHOLD = 5.0
DEFAULT_HBOND_THRESHOLD = 3.5


def normalize_entity_id(value: object) -> str | None:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    text = str(value).strip()
    if not text or text in {"?", ".", "nan", "None"}:
        return None
    try:
        return str(int(float(text)))
    except ValueError:
        return text


def parse_entity_id_list(value: object) -> list[str]:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return []
    return [entity for entity in (normalize_entity_id(token) for token in str(value).split("|")) if entity]


def build_residue_labels(atom_frame: pd.DataFrame) -> pd.DataFrame:
    frame = atom_frame.copy()
    auth_asym = frame["auth_asym_id"] if "auth_asym_id" in frame.columns else pd.Series([None] * len(frame))
    label_asym = frame["label_asym_id"] if "label_asym_id" in frame.columns else pd.Series([None] * len(frame))
    auth_seq = frame["auth_seq_id"] if "auth_seq_id" in frame.columns else pd.Series([None] * len(frame))
    label_seq = frame["label_seq_id"] if "label_seq_id" in frame.columns else pd.Series([None] * len(frame))
    auth_comp = frame["auth_comp_id"] if "auth_comp_id" in frame.columns else pd.Series([None] * len(frame))
    label_comp = frame["label_comp_id"] if "label_comp_id" in frame.columns else pd.Series([None] * len(frame))
    frame["entity_id"] = frame.get("label_entity_id").map(normalize_entity_id)
    frame["chain_id"] = auth_asym.fillna(label_asym)
    frame["res_seq"] = auth_seq.fillna(label_seq)
    frame["res_name"] = auth_comp.fillna(label_comp).astype(str).str.upper()
    frame["atom_element"] = frame.get("type_symbol").astype(str).str.upper()
    auth_atom = frame["_atom_site.auth_atom_id"] if "_atom_site.auth_atom_id" in frame.columns else pd.Series([None] * len(frame))
    label_atom = frame["_atom_site.label_atom_id"] if "_atom_site.label_atom_id" in frame.columns else pd.Series([None] * len(frame))
    frame["atom_name"] = auth_atom.fillna(label_atom).astype(str).str.strip()
    frame["residue_key"] = (
        frame["entity_id"].fillna("NA").astype(str)
        + ":"
        + frame["chain_id"].fillna("NA").astype(str)
        + ":"
        + frame["res_seq"].fillna(-1).astype(int).astype(str)
        + ":"
        + frame["res_name"].fillna("UNK").astype(str)
    )
    frame["residue_match_key"] = (
        frame["chain_id"].fillna("NA").astype(str)
        + ":"
        + frame["res_seq"].fillna(-1).astype(int).astype(str)
        + ":"
        + frame["res_name"].fillna("UNK").astype(str)
    )
    frame["residue_aa1"] = frame["res_name"].map(AA3_TO_1)
    return frame


def compute_contact_pairs(
    antigen_atoms: pd.DataFrame,
    receptor_atoms: pd.DataFrame,
    *,
    contact_threshold: float = DEFAULT_CONTACT_THRESHOLD,
    hbond_threshold: float = DEFAULT_HBOND_THRESHOLD,
    chunk_size: int = 1200,
) -> tuple[dict[tuple[str, str], float], int, int]:
    if antigen_atoms.empty or receptor_atoms.empty:
        return {}, 0, 0

    antigen_coords = antigen_atoms[["x", "y", "z"]].to_numpy(dtype=float)
    receptor_coords = receptor_atoms[["x", "y", "z"]].to_numpy(dtype=float)
    antigen_residues = antigen_atoms["residue_key"].to_numpy(dtype=object)
    receptor_residues = receptor_atoms["residue_key"].to_numpy(dtype=object)
    antigen_elements = antigen_atoms["atom_element"].to_numpy(dtype=object)
    receptor_elements = receptor_atoms["atom_element"].to_numpy(dtype=object)

    residue_pair_min_distance: dict[tuple[str, str], float] = {}
    contact_atom_pair_count = 0
    hbond_atom_pair_count = 0
    contact_sq = contact_threshold * contact_threshold
    hbond_sq = hbond_threshold * hbond_threshold

    for start in range(0, len(antigen_coords), chunk_size):
        antigen_chunk = antigen_coords[start : start + chunk_size]
        diff = antigen_chunk[:, None, :] - receptor_coords[None, :, :]
        sq = np.sum(diff * diff, axis=2)
        contact_i, contact_j = np.where(sq <= contact_sq)
        if len(contact_i) == 0:
            continue

        contact_atom_pair_count += int(len(contact_i))
        distances = np.sqrt(sq[contact_i, contact_j])
        for local_i, receptor_idx, distance in zip(contact_i, contact_j, distances):
            antigen_idx = start + int(local_i)
            pair = (str(antigen_residues[antigen_idx]), str(receptor_residues[int(receptor_idx)]))
            previous = residue_pair_min_distance.get(pair)
            if previous is None or float(distance) < previous:
                residue_pair_min_distance[pair] = float(distance)

            if (
                sq[local_i, receptor_idx] <= hbond_sq
                and str(antigen_elements[antigen_idx]) in HBOND_ATOM_ELEMENTS
                and str(receptor_elements[int(receptor_idx)]) in HBOND_ATOM_ELEMENTS
            ):
                hbond_atom_pair_count += 1

    return residue_pair_min_distance, contact_atom_pair_count, hbond_atom_pair_count


def build_interface_graph(
    residue_pair_min_distance: dict[tuple[str, str], float],
) -> tuple[nx.Graph, float | None, float | None]:
    graph = nx.Graph()
    for (antigen_residue, receptor_residue), distance in residue_pair_min_distance.items():
        graph.add_node(f"A:{antigen_residue}", side="antigen")
        graph.add_node(f"R:{receptor_residue}", side="receptor")
        graph.add_edge(f"A:{antigen_residue}", f"R:{receptor_residue}", weight=distance)

    if graph.number_of_nodes() == 0:
        return graph, None, None

    density = float(nx.density(graph))
    centrality = nx.degree_centrality(graph)
    mean_centrality = float(sum(centrality.values()) / len(centrality)) if centrality else None
    return graph, density, mean_centrality


def compute_proxy_scores(
    residue_pair_min_distance: dict[tuple[str, str], float],
    antigen_residue_info: dict[str, str | None],
    receptor_residue_info: dict[str, str | None],
) -> dict[str, float | int | None]:
    residue_pair_count = len(residue_pair_min_distance)
    if residue_pair_count == 0:
        return {
            "feature_interface_contact_residue_pair_count": 0,
            "feature_hydrophobic_match_count": 0,
            "feature_interface_antigen_residue_count": 0,
            "feature_interface_receptor_residue_count": 0,
            "feature_interface_mean_contact_distance": None,
            "feature_shape_complementarity_proxy": None,
            "feature_delta_sasa_proxy": None,
        }

    distances = list(residue_pair_min_distance.values())
    antigen_residues = sorted({pair[0] for pair in residue_pair_min_distance})
    receptor_residues = sorted({pair[1] for pair in residue_pair_min_distance})

    hydrophobic_matches = 0
    for antigen_residue, receptor_residue in residue_pair_min_distance:
        antigen_aa = antigen_residue_info.get(antigen_residue)
        receptor_aa = receptor_residue_info.get(receptor_residue)
        if antigen_aa in HYDROPHOBIC_AA and receptor_aa in HYDROPHOBIC_AA:
            hydrophobic_matches += 1

    mean_distance = float(sum(distances) / len(distances))
    shape_proxy = float(1.0 / (1.0 + max(mean_distance - 2.0, 0.0)))
    delta_sasa_proxy = float(sum(max(0.0, DEFAULT_CONTACT_THRESHOLD - distance) for distance in distances) * 10.0)

    return {
        "feature_interface_contact_residue_pair_count": int(residue_pair_count),
        "feature_hydrophobic_match_count": int(hydrophobic_matches),
        "feature_interface_antigen_residue_count": int(len(antigen_residues)),
        "feature_interface_receptor_residue_count": int(len(receptor_residues)),
        "feature_interface_mean_contact_distance": mean_distance,
        "feature_shape_complementarity_proxy": shape_proxy,
        "feature_delta_sasa_proxy": delta_sasa_proxy,
    }


def compute_tool_enhanced_features(
    *,
    row: pd.Series,
    atom_frame: pd.DataFrame,
    antigen_chains: list[str],
    receptor_chains: list[str],
    interface_antigen_residue_keys: set[str],
    interface_receptor_residue_keys: set[str],
    cache_root: Path,
    use_external_tools: bool,
) -> dict[str, object]:
    result = {
        "feature_hbond_count": pd.NA,
        "feature_hbond_method": MISSING_TOOL_STATUS,
        "feature_electrostatic_potential_mean": pd.NA,
        "feature_electrostatic_potential_method": MISSING_TOOL_STATUS,
        "feature_shape_complementarity": pd.NA,
        "feature_shape_complementarity_method": MISSING_TOOL_STATUS,
        "feature_delta_sasa": pd.NA,
        "feature_delta_sasa_method": MISSING_TOOL_STATUS,
        "feature_interface_delta_sasa": pd.NA,
        "feature_delta_sasa_ses": pd.NA,
        "feature_msms_interface_normal_dispersion": pd.NA,
        "feature_msms_interface_ses_area": pd.NA,
        "feature_msms_interface_sas_area": pd.NA,
        "feature_msms_method": MISSING_TOOL_STATUS,
    }

    if not use_external_tools:
        return result

    structure_key = (
        f"{row['structure_selected_id']}_e{normalize_entity_id(row['pdb_best_entity_id'])}_"
        f"r{str(row['complex_receptor_entity_ids']).replace('|','_')}"
    )
    workdir = cache_root / structure_key
    workdir.mkdir(parents=True, exist_ok=True)

    pdb_paths = export_pdb_variants(
        atom_frame=atom_frame,
        workdir=workdir,
        antigen_chains=antigen_chains,
        receptor_chains=receptor_chains,
    )

    if tool_available("hbplus"):
        hb2_path = ensure_hbplus_output(workdir, pdb_paths["full_pdb"])
        result["feature_hbond_count"] = count_interface_hbonds(
            hb2_path,
            antigen_chains=set(antigen_chains),
            receptor_chains=set(receptor_chains),
        )
        result["feature_hbond_method"] = "hbplus"

    if tool_available("pdb2pqr") and tool_available("msms"):
        antigen_pqr, _ = ensure_pdb2pqr_outputs(workdir, pdb_paths["antigen_pdb"])
        receptor_pqr, _ = ensure_pdb2pqr_outputs(workdir, pdb_paths["receptor_pdb"])
        complex_pqr, _ = ensure_pdb2pqr_outputs(workdir, pdb_paths["full_pdb"])

        antigen_atoms = parse_pqr_atoms(antigen_pqr)
        receptor_atoms = parse_pqr_atoms(receptor_pqr)
        complex_atoms = parse_pqr_atoms(complex_pqr)

        antigen_vert, _, antigen_area = ensure_msms_outputs(workdir, "antigen_surface", antigen_atoms)
        receptor_vert, _, receptor_area = ensure_msms_outputs(workdir, "receptor_surface", receptor_atoms)
        _, _, complex_area = ensure_msms_outputs(workdir, "complex_surface", complex_atoms)

        antigen_area_info = parse_area_file(antigen_area, antigen_atoms)
        receptor_area_info = parse_area_file(receptor_area, receptor_atoms)
        complex_area_info = parse_area_file(complex_area, complex_atoms)
        antigen_vertices = parse_vert_file(antigen_vert, antigen_atoms)
        receptor_vertices = parse_vert_file(receptor_vert, receptor_atoms)

        interface_antigen_sas = sum_area_for_residues(antigen_area_info, interface_antigen_residue_keys, "sas")
        interface_antigen_ses = sum_area_for_residues(antigen_area_info, interface_antigen_residue_keys, "ses")
        interface_receptor_sas = sum_area_for_residues(receptor_area_info, interface_receptor_residue_keys, "sas")
        interface_complex_sas = (
            sum_area_for_residues(complex_area_info, interface_antigen_residue_keys, "sas")
            + sum_area_for_residues(complex_area_info, interface_receptor_residue_keys, "sas")
        )
        total_delta_sasa = (
            float(antigen_area_info["sas_total"])
            + float(receptor_area_info["sas_total"])
            - float(complex_area_info["sas_total"])
        )
        total_delta_ses = (
            float(antigen_area_info["ses_total"])
            + float(receptor_area_info["ses_total"])
            - float(complex_area_info["ses_total"])
        )
        shape_complementarity = compute_surface_complementarity(
            antigen_vertices,
            receptor_vertices,
            antigen_residue_keys=interface_antigen_residue_keys,
            receptor_residue_keys=interface_receptor_residue_keys,
        )

        result.update(
            {
                "feature_shape_complementarity": shape_complementarity,
                "feature_shape_complementarity_method": (
                    "msms_surface_best_effort" if shape_complementarity is not None else MISSING_TOOL_STATUS
                ),
                "feature_delta_sasa": total_delta_sasa,
                "feature_delta_sasa_method": "msms_sasa",
                "feature_interface_delta_sasa": interface_antigen_sas + interface_receptor_sas - interface_complex_sas,
                "feature_delta_sasa_ses": total_delta_ses,
                "feature_msms_interface_normal_dispersion": compute_normal_dispersion(
                    antigen_vertices,
                    residue_keys=interface_antigen_residue_keys,
                ),
                "feature_msms_interface_ses_area": interface_antigen_ses,
                "feature_msms_interface_sas_area": interface_antigen_sas,
                "feature_msms_method": "msms",
            }
        )

        if APBS_EXE.exists() and APBS_MULTIVALUE_EXE.exists():
            apbs_atoms = [
                atom for atom in antigen_atoms
                if atom.get("residue_match_key") in interface_antigen_residue_keys
            ]
            if apbs_atoms:
                try:
                    coords_csv = workdir / "antigen_interface_coords.csv"
                    sampled_csv = workdir / "antigen_interface_potential.csv"
                    write_apbs_coords_csv(
                        [(float(atom["x"]), float(atom["y"]), float(atom["z"])) for atom in apbs_atoms],
                        coords_csv,
                    )
                    dx_path = ensure_apbs_dx_output(workdir, antigen_pqr, dx_stem="antigen_potential")
                    ensure_multivalue_output(workdir, coords_csv, dx_path, sampled_csv)
                    potentials = parse_multivalue_output(sampled_csv)
                    if potentials:
                        result["feature_electrostatic_potential_mean"] = float(sum(potentials) / len(potentials))
                        result["feature_electrostatic_potential_method"] = "apbs_multivalue"
                except Exception:
                    result["feature_electrostatic_potential_method"] = "apbs_failed"

    return result


def compute_interface_features_for_row(row: pd.Series, cache_root: Path, use_external_tools: bool = True) -> dict[str, object]:
    structure_path = Path(str(row["structure_local_path"]))
    atom_frame = build_residue_labels(extract_atom_dataframe(read_text_lines(structure_path)))
    if atom_frame.empty:
        return {
            "structure_local_path": str(structure_path),
            "structure_selected_id": row["structure_selected_id"],
            "pdb_best_entity_id": row["pdb_best_entity_id"],
            "complex_receptor_entity_ids": row["complex_receptor_entity_ids"],
            "feature_interface_contact_atom_pair_count": 0,
            "feature_hbond_count_heuristic": 0,
            "feature_hbond_method": "heuristic_distance",
            "feature_interface_network_density": None,
            "feature_interface_network_centrality": None,
            "feature_shape_complementarity": pd.NA,
            "feature_shape_complementarity_method": MISSING_TOOL_STATUS,
            "feature_delta_sasa": pd.NA,
            "feature_delta_sasa_method": MISSING_TOOL_STATUS,
        }

    heavy = atom_frame[atom_frame["atom_element"] != "H"].copy()
    target_entity_id = normalize_entity_id(row["pdb_best_entity_id"])
    receptor_entity_ids = set(parse_entity_id_list(row["complex_receptor_entity_ids"]))

    antigen_atoms = heavy[heavy["entity_id"] == target_entity_id].copy()
    receptor_atoms = heavy[heavy["entity_id"].isin(receptor_entity_ids)].copy()

    antigen_residue_info = (
        antigen_atoms[["residue_key", "residue_aa1"]].drop_duplicates().set_index("residue_key")["residue_aa1"].to_dict()
    )
    receptor_residue_info = (
        receptor_atoms[["residue_key", "residue_aa1"]].drop_duplicates().set_index("residue_key")["residue_aa1"].to_dict()
    )

    residue_pair_min_distance, atom_pair_count, hbond_atom_pair_count = compute_contact_pairs(
        antigen_atoms,
        receptor_atoms,
    )
    graph, density, mean_centrality = build_interface_graph(residue_pair_min_distance)
    interface_antigen_residue_keys = {pair[0].split(":", 1)[1] for pair in residue_pair_min_distance}
    interface_receptor_residue_keys = {pair[1].split(":", 1)[1] for pair in residue_pair_min_distance}
    antigen_chains = sorted(antigen_atoms["chain_id"].dropna().astype(str).unique().tolist())
    receptor_chains = sorted(receptor_atoms["chain_id"].dropna().astype(str).unique().tolist())
    proxy_scores = compute_proxy_scores(
        residue_pair_min_distance,
        antigen_residue_info=antigen_residue_info,
        receptor_residue_info=receptor_residue_info,
    )
    tool_scores = compute_tool_enhanced_features(
        row=row,
        atom_frame=atom_frame,
        antigen_chains=antigen_chains,
        receptor_chains=receptor_chains,
        interface_antigen_residue_keys=interface_antigen_residue_keys,
        interface_receptor_residue_keys=interface_receptor_residue_keys,
        cache_root=cache_root,
        use_external_tools=use_external_tools,
    )

    return {
        "structure_local_path": str(structure_path),
        "structure_selected_id": row["structure_selected_id"],
        "pdb_best_entity_id": target_entity_id,
        "complex_receptor_entity_ids": row["complex_receptor_entity_ids"],
        "feature_interface_contact_atom_pair_count": int(atom_pair_count),
        "feature_hbond_count_heuristic": int(hbond_atom_pair_count),
        "feature_hbond_method": "heuristic_distance",
        "feature_interface_network_density": density,
        "feature_interface_network_centrality": mean_centrality,
        "feature_shape_complementarity": pd.NA,
        "feature_shape_complementarity_method": MISSING_TOOL_STATUS,
        "feature_delta_sasa": pd.NA,
        "feature_delta_sasa_method": MISSING_TOOL_STATUS,
        "feature_interface_graph_node_count": int(graph.number_of_nodes()),
        "feature_interface_graph_edge_count": int(graph.number_of_edges()),
        **proxy_scores,
        **tool_scores,
    }


def build_interface_feature_tables(
    complex_subset_csv: Path,
    structure_feature_csv: Path,
    sample_feature_csv: Path,
    summary_json: Path,
    cache_root: Path,
    use_external_tools: bool = True,
) -> dict[str, object]:
    complex_subset = pd.read_csv(complex_subset_csv, low_memory=False)
    complex_subset["pdb_best_entity_id"] = complex_subset["pdb_best_entity_id"].map(normalize_entity_id)
    complex_subset["complex_receptor_entity_ids"] = complex_subset["complex_receptor_entity_ids"].fillna("").astype(str)
    feature_index = (
        complex_subset[
            [
                "structure_local_path",
                "structure_selected_id",
                "pdb_best_entity_id",
                "complex_receptor_entity_ids",
            ]
        ]
        .drop_duplicates()
        .sort_values(["structure_selected_id", "pdb_best_entity_id", "complex_receptor_entity_ids"])
        .reset_index(drop=True)
    )

    structure_rows = [
        compute_interface_features_for_row(row, cache_root=cache_root, use_external_tools=use_external_tools)
        for _, row in feature_index.iterrows()
    ]
    structure_features = pd.DataFrame(structure_rows)
    sample_features = complex_subset.merge(
        structure_features,
        on=["structure_local_path", "structure_selected_id", "pdb_best_entity_id", "complex_receptor_entity_ids"],
        how="left",
    )

    structure_feature_csv.parent.mkdir(parents=True, exist_ok=True)
    sample_feature_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    structure_features.to_csv(structure_feature_csv, index=False, encoding="utf-8-sig")
    sample_features.to_csv(sample_feature_csv, index=False, encoding="utf-8-sig")

    summary = {
        "input_file": complex_subset_csv.name,
        "sample_row_count": int(len(complex_subset)),
        "unique_structure_combo_count": int(len(structure_features)),
        "label_counts": complex_subset["Label"].value_counts(dropna=False).sort_index().to_dict()
        if "Label" in complex_subset
        else {},
        "receptor_type_counts": complex_subset["receptor_type"].value_counts(dropna=False).sort_index().to_dict()
        if "receptor_type" in complex_subset
        else {},
        "non_null_counts": {
            "feature_interface_network_density": int(structure_features["feature_interface_network_density"].notna().sum())
            if not structure_features.empty
            else 0,
            "feature_hbond_count_heuristic": int(structure_features["feature_hbond_count_heuristic"].notna().sum())
            if not structure_features.empty
            else 0,
            "feature_hydrophobic_match_count": int(structure_features["feature_hydrophobic_match_count"].notna().sum())
            if not structure_features.empty
            else 0,
            "feature_hbond_count": int(structure_features["feature_hbond_count"].notna().sum())
            if not structure_features.empty
            else 0,
            "feature_electrostatic_potential_mean": int(
                structure_features["feature_electrostatic_potential_mean"].notna().sum()
            )
            if not structure_features.empty
            else 0,
            "feature_shape_complementarity": int(structure_features["feature_shape_complementarity"].notna().sum())
            if not structure_features.empty
            else 0,
            "feature_delta_sasa": int(structure_features["feature_delta_sasa"].notna().sum())
            if not structure_features.empty
            else 0,
            "feature_msms_interface_normal_dispersion": int(
                structure_features["feature_msms_interface_normal_dispersion"].notna().sum()
            )
            if not structure_features.empty
            else 0,
        },
        "tool_status": {
            "fade": MISSING_TOOL_STATUS,
            "shape_complementarity": "msms_surface_best_effort",
            "hbplus": "available" if tool_available("hbplus") else MISSING_TOOL_STATUS,
            "apbs": "available_best_effort" if tool_available("apbs") else MISSING_TOOL_STATUS,
            "msms": "available" if tool_available("msms") else MISSING_TOOL_STATUS,
            "pdb2pqr": "available" if tool_available("pdb2pqr") else MISSING_TOOL_STATUS,
        },
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compute first-pass interface proxy features for baseline true-complex subsets."
    )
    parser.add_argument(
        "--complex-subset-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_baseline_all_species_complex_binary_subset.csv"),
    )
    parser.add_argument(
        "--structure-feature-csv",
        type=Path,
        default=Path("data/target/processed/features/iedb_baseline_all_species_interface_features.csv"),
    )
    parser.add_argument(
        "--sample-feature-csv",
        type=Path,
        default=Path("data/target/processed/features/iedb_baseline_all_species_complex_binary_subset_with_interface_features.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_baseline_all_species_interface_features_summary.json"),
    )
    parser.add_argument(
        "--cache-root",
        type=Path,
        default=Path("data/target/processed/tool_cache/interface_features"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_interface_feature_tables(
        complex_subset_csv=args.complex_subset_csv,
        structure_feature_csv=args.structure_feature_csv,
        sample_feature_csv=args.sample_feature_csv,
        summary_json=args.summary_json,
        cache_root=args.cache_root,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
