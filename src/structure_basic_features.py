from __future__ import annotations

import argparse
import json
import math
import shlex
from pathlib import Path

import numpy as np
import pandas as pd


MISSING_TOKENS = {"?", ".", ""}


def normalize_token(value: str | None) -> str | None:
    if value is None:
        return None
    stripped = value.strip()
    if stripped in MISSING_TOKENS:
        return None
    return stripped


def tokenize_cif_line(line: str) -> list[str]:
    return shlex.split(line.strip(), posix=True)


def read_text_lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8", errors="ignore").splitlines()


def parse_single_value(lines: list[str], field_name: str) -> str | None:
    prefix = f"{field_name} "
    for idx, line in enumerate(lines):
        stripped = line.strip()
        if not stripped.startswith(field_name):
            continue
        if stripped == field_name and idx + 1 < len(lines):
            next_line = lines[idx + 1].rstrip()
            if next_line.startswith(";"):
                collected: list[str] = []
                for follow in lines[idx + 2 :]:
                    if follow.startswith(";"):
                        break
                    collected.append(follow.rstrip())
                return "".join(collected).replace(" ", "").replace("\n", "")
            return normalize_token(next_line)

        value = stripped[len(field_name) :].strip()
        if value.startswith(";"):
            collected = [value[1:].rstrip()]
            for follow in lines[idx + 1 :]:
                if follow.startswith(";"):
                    break
                collected.append(follow.rstrip())
            return "".join(collected).replace(" ", "").replace("\n", "")

        tokens = tokenize_cif_line(stripped[len(field_name) :].strip())
        if not tokens:
            return None
        return normalize_token(tokens[0])
    return None


def parse_loop_rows(lines: list[str], field_prefix: str) -> tuple[list[str], list[list[str]]]:
    for idx, line in enumerate(lines):
        if line.strip() != "loop_":
            continue

        headers: list[str] = []
        data_start = idx + 1
        while data_start < len(lines) and lines[data_start].strip().startswith("_"):
            headers.append(lines[data_start].strip())
            data_start += 1

        if not headers or not headers[0].startswith(field_prefix):
            continue

        rows: list[list[str]] = []
        buffer = ""
        pointer = data_start
        while pointer < len(lines):
            raw = lines[pointer].rstrip()
            stripped = raw.strip()
            if not stripped:
                pointer += 1
                continue
            if stripped == "#" or stripped == "loop_" or stripped.startswith("_"):
                break

            candidate = f"{buffer} {stripped}".strip() if buffer else stripped
            tokens = tokenize_cif_line(candidate)
            if len(tokens) < len(headers):
                buffer = candidate
                pointer += 1
                continue

            rows.append(tokens[: len(headers)])
            buffer = ""
            pointer += 1

        return headers, rows

    return [], []


def safe_float(value: str | None) -> float | None:
    token = normalize_token(value)
    if token is None:
        return None
    try:
        return float(token)
    except ValueError:
        return None


def safe_int(value: str | None) -> int | None:
    token = normalize_token(value)
    if token is None:
        return None
    try:
        return int(float(token))
    except ValueError:
        return None


def normalize_entity_id(value: object) -> str | None:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    token = normalize_token(str(value))
    if token is None:
        return None
    numeric = safe_int(token)
    if numeric is not None:
        return str(numeric)
    return token


def get_declared_sequence_length(lines: list[str], target_entity_id: str | None = None) -> int | None:
    entity_poly_seq_headers, entity_poly_seq_rows = parse_loop_rows(lines, "_entity_poly_seq.")
    if entity_poly_seq_headers and entity_poly_seq_rows:
        entity_idx = entity_poly_seq_headers.index("_entity_poly_seq.entity_id")
        num_idx = entity_poly_seq_headers.index("_entity_poly_seq.num")
        residue_positions = set()
        for row in entity_poly_seq_rows:
            row_entity = normalize_entity_id(row[entity_idx])
            if target_entity_id and row_entity != target_entity_id:
                continue
            residue_positions.add(safe_int(row[num_idx]))
        return len({value for value in residue_positions if value is not None})

    sequence = parse_single_value(lines, "_entity_poly.pdbx_seq_one_letter_code_can")
    if sequence:
        cleaned = "".join(sequence.split())
        return len(cleaned)
    return None


def extract_atom_dataframe(lines: list[str]) -> pd.DataFrame:
    headers, rows = parse_loop_rows(lines, "_atom_site.")
    if not headers or not rows:
        return pd.DataFrame()

    frame = pd.DataFrame(rows, columns=headers)
    rename_map = {
        "_atom_site.group_PDB": "group_pdb",
        "_atom_site.type_symbol": "type_symbol",
        "_atom_site.label_entity_id": "label_entity_id",
        "_atom_site.label_asym_id": "label_asym_id",
        "_atom_site.label_seq_id": "label_seq_id",
        "_atom_site.label_comp_id": "label_comp_id",
        "_atom_site.auth_asym_id": "auth_asym_id",
        "_atom_site.auth_seq_id": "auth_seq_id",
        "_atom_site.auth_comp_id": "auth_comp_id",
        "_atom_site.Cartn_x": "x",
        "_atom_site.Cartn_y": "y",
        "_atom_site.Cartn_z": "z",
        "_atom_site.occupancy": "occupancy",
        "_atom_site.B_iso_or_equiv": "b_iso",
        "_atom_site.pdbx_PDB_model_num": "model_num",
    }
    available_renames = {src: dst for src, dst in rename_map.items() if src in frame.columns}
    frame = frame.rename(columns=available_renames)

    for col in [
        "group_pdb",
        "type_symbol",
        "label_entity_id",
        "label_asym_id",
        "label_comp_id",
        "auth_asym_id",
        "auth_comp_id",
    ]:
        if col in frame.columns:
            frame[col] = frame[col].map(normalize_token)

    for col in ["label_seq_id", "auth_seq_id", "model_num"]:
        if col in frame.columns:
            frame[col] = frame[col].map(safe_int)

    for col in ["x", "y", "z", "occupancy", "b_iso"]:
        if col in frame.columns:
            frame[col] = frame[col].map(safe_float)

    return frame


def compute_geometric_features(atom_frame: pd.DataFrame) -> dict[str, float | int | None]:
    if atom_frame.empty:
        return {
            "atom_count": 0,
            "heavy_atom_count": 0,
            "hydrogen_atom_count": 0,
            "hetero_atom_count": 0,
            "model_count": 0,
            "unique_chain_count": 0,
            "modeled_residue_count": 0,
            "modeled_residue_position_count": 0,
            "mean_occupancy": None,
            "mean_b_iso_or_equiv": None,
            "std_b_iso_or_equiv": None,
            "centroid_x": None,
            "centroid_y": None,
            "centroid_z": None,
            "span_x": None,
            "span_y": None,
            "span_z": None,
            "bbox_volume": None,
            "radius_of_gyration": None,
            "chain_residue_count_mean": None,
            "chain_residue_count_min": None,
            "chain_residue_count_max": None,
            "mean_atoms_per_residue": None,
        }

    coords = atom_frame[["x", "y", "z"]].dropna().to_numpy(dtype=float)
    centroid = coords.mean(axis=0) if len(coords) else np.array([np.nan, np.nan, np.nan])
    span = coords.max(axis=0) - coords.min(axis=0) if len(coords) else np.array([np.nan, np.nan, np.nan])
    bbox_volume = float(np.prod(span)) if len(coords) else None
    if len(coords):
        centered = coords - centroid
        radius_of_gyration = float(np.sqrt(np.mean(np.sum(centered * centered, axis=1))))
    else:
        radius_of_gyration = None

    group_series = atom_frame.get("group_pdb", pd.Series(dtype=object)).fillna("")
    type_series = atom_frame.get("type_symbol", pd.Series(dtype=object)).fillna("")
    occupancy_series = atom_frame.get("occupancy", pd.Series(dtype=float))
    b_iso_series = atom_frame.get("b_iso", pd.Series(dtype=float))
    model_num_series = atom_frame.get("model_num", pd.Series(dtype=float))

    residue_frame = atom_frame.copy()
    residue_frame["chain_key"] = residue_frame.get("auth_asym_id", residue_frame.get("label_asym_id")).fillna(
        residue_frame.get("label_asym_id")
    )
    seq_series = residue_frame.get("auth_seq_id")
    if seq_series is None:
        seq_series = residue_frame.get("label_seq_id")
    residue_frame["res_seq"] = seq_series.fillna(residue_frame.get("label_seq_id"))
    residue_frame["res_name"] = residue_frame.get("auth_comp_id", residue_frame.get("label_comp_id")).fillna(
        residue_frame.get("label_comp_id")
    )

    residue_atoms = residue_frame[group_series == "ATOM"].copy()
    residue_keys = residue_atoms[["chain_key", "res_seq", "res_name"]].dropna().drop_duplicates()
    residue_position_keys = residue_atoms[["res_seq", "res_name"]].dropna().drop_duplicates()
    chain_counts = residue_keys.groupby("chain_key").size() if not residue_keys.empty else pd.Series(dtype=int)
    modeled_residue_count = int(len(residue_keys))
    modeled_residue_position_count = int(len(residue_position_keys))

    return {
        "atom_count": int(len(atom_frame)),
        "heavy_atom_count": int((type_series != "H").sum()),
        "hydrogen_atom_count": int((type_series == "H").sum()),
        "hetero_atom_count": int((group_series != "ATOM").sum()),
        "model_count": int(model_num_series.dropna().astype(int).nunique()) if not model_num_series.empty else 0,
        "unique_chain_count": int(residue_keys["chain_key"].nunique()) if not residue_keys.empty else 0,
        "modeled_residue_count": modeled_residue_count,
        "modeled_residue_position_count": modeled_residue_position_count,
        "mean_occupancy": float(occupancy_series.dropna().mean()) if not occupancy_series.dropna().empty else None,
        "mean_b_iso_or_equiv": float(b_iso_series.dropna().mean()) if not b_iso_series.dropna().empty else None,
        "std_b_iso_or_equiv": float(b_iso_series.dropna().std(ddof=0)) if not b_iso_series.dropna().empty else None,
        "centroid_x": float(centroid[0]) if len(coords) else None,
        "centroid_y": float(centroid[1]) if len(coords) else None,
        "centroid_z": float(centroid[2]) if len(coords) else None,
        "span_x": float(span[0]) if len(coords) else None,
        "span_y": float(span[1]) if len(coords) else None,
        "span_z": float(span[2]) if len(coords) else None,
        "bbox_volume": bbox_volume,
        "radius_of_gyration": radius_of_gyration,
        "chain_residue_count_mean": float(chain_counts.mean()) if not chain_counts.empty else None,
        "chain_residue_count_min": int(chain_counts.min()) if not chain_counts.empty else None,
        "chain_residue_count_max": int(chain_counts.max()) if not chain_counts.empty else None,
        "mean_atoms_per_residue": float(len(atom_frame) / modeled_residue_count) if modeled_residue_count else None,
    }


def extract_structure_features(
    structure_path: Path,
    structure_source: str,
    structure_id: str,
    target_entity_id: str | None = None,
) -> dict[str, object]:
    lines = read_text_lines(structure_path)
    declared_sequence_length = get_declared_sequence_length(lines, target_entity_id=target_entity_id)
    atom_frame = extract_atom_dataframe(lines)
    if target_entity_id and "label_entity_id" in atom_frame.columns:
        atom_frame = atom_frame[atom_frame["label_entity_id"] == target_entity_id].copy()
    geometry = compute_geometric_features(atom_frame)

    resolution_high = safe_float(parse_single_value(lines, "_reflns.d_resolution_high"))
    experimental_method = parse_single_value(lines, "_exptl.method")
    alphafold_global_confidence = safe_float(parse_single_value(lines, "_ma_qa_metric_global.metric_value"))

    modeled_residue_count = geometry["modeled_residue_count"]
    modeled_residue_position_count = geometry["modeled_residue_position_count"]
    residue_coverage = None
    if declared_sequence_length and modeled_residue_position_count:
        residue_coverage = float(modeled_residue_position_count / declared_sequence_length)
    residue_coverage_capped = min(residue_coverage, 1.0) if residue_coverage is not None else None

    mean_b_iso = geometry["mean_b_iso_or_equiv"]
    estimated_mean_plddt = mean_b_iso if structure_source == "AlphaFold" else None

    return {
        "structure_local_path": str(structure_path),
        "structure_source": structure_source,
        "structure_id": structure_id,
        "feature_target_entity_id": target_entity_id,
        "structure_file_name": structure_path.name,
        "structure_file_size_bytes": int(structure_path.stat().st_size),
        "declared_sequence_length": declared_sequence_length,
        "residue_coverage": residue_coverage,
        "residue_coverage_capped": residue_coverage_capped,
        "pdb_experimental_method": experimental_method,
        "pdb_resolution_high": resolution_high,
        "alphafold_global_confidence": alphafold_global_confidence,
        "estimated_mean_plddt": estimated_mean_plddt,
        **geometry,
    }


def build_basic_structure_feature_tables(
    structure_ready_csv: Path,
    structure_feature_csv: Path,
    sample_feature_csv: Path,
    summary_json: Path,
) -> dict[str, object]:
    ready = pd.read_csv(structure_ready_csv, low_memory=False)
    available = ready[ready["structure_available"] == True].copy()

    structure_index = (
        available[
            [
                "structure_local_path",
                "structure_selected_source",
                "structure_selected_id",
                "pdb_best_entity_id",
            ]
        ]
        .dropna(subset=["structure_local_path", "structure_selected_source", "structure_selected_id"])
        .drop_duplicates()
        .sort_values(["structure_selected_source", "structure_selected_id", "pdb_best_entity_id"])
    )

    feature_rows: list[dict[str, object]] = []
    for row in structure_index.itertuples(index=False):
        target_entity_id = normalize_entity_id(getattr(row, "pdb_best_entity_id", None))
        if str(row.structure_selected_source) != "PDB":
            target_entity_id = None
        feature_rows.append(
            extract_structure_features(
                structure_path=Path(row.structure_local_path),
                structure_source=str(row.structure_selected_source),
                structure_id=str(row.structure_selected_id),
                target_entity_id=target_entity_id,
            )
        )

    available["feature_target_entity_id"] = available["pdb_best_entity_id"].map(normalize_entity_id)
    available.loc[available["structure_selected_source"] != "PDB", "feature_target_entity_id"] = None
    structure_features = pd.DataFrame(feature_rows)
    sample_features = available.merge(
        structure_features,
        left_on=["structure_local_path", "structure_selected_source", "structure_selected_id", "feature_target_entity_id"],
        right_on=["structure_local_path", "structure_source", "structure_id", "feature_target_entity_id"],
        how="left",
    )

    structure_feature_csv.parent.mkdir(parents=True, exist_ok=True)
    sample_feature_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    structure_features.to_csv(structure_feature_csv, index=False, encoding="utf-8-sig")
    sample_features.to_csv(sample_feature_csv, index=False, encoding="utf-8-sig")

    summary = {
        "input_file": structure_ready_csv.name,
        "input_row_count": int(len(ready)),
        "rows_with_local_structure": int(len(available)),
        "unique_structure_file_count": int(len(structure_features)),
        "source_counts": structure_features["structure_source"].value_counts(dropna=False).sort_index().to_dict()
        if not structure_features.empty
        else {},
        "sample_source_counts": sample_features["structure_source"].value_counts(dropna=False).sort_index().to_dict()
        if not sample_features.empty
        else {},
        "feature_non_null_counts": {
            "declared_sequence_length": int(structure_features["declared_sequence_length"].notna().sum())
            if not structure_features.empty
            else 0,
            "pdb_resolution_high": int(structure_features["pdb_resolution_high"].notna().sum())
            if not structure_features.empty
            else 0,
            "alphafold_global_confidence": int(structure_features["alphafold_global_confidence"].notna().sum())
            if not structure_features.empty
            else 0,
            "radius_of_gyration": int(structure_features["radius_of_gyration"].notna().sum())
            if not structure_features.empty
            else 0,
        },
        "sample_receptor_type_counts": sample_features["receptor_type"].value_counts(dropna=False).sort_index().to_dict()
        if not sample_features.empty
        else {},
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Extract first-pass basic structure features from local mmCIF assets.")
    parser.add_argument(
        "--structure-ready-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_ready_metadata.csv"),
    )
    parser.add_argument(
        "--structure-feature-csv",
        type=Path,
        default=Path("data/target/processed/features/iedb_current_human_linear_basic_structure_features.csv"),
    )
    parser.add_argument(
        "--sample-feature-csv",
        type=Path,
        default=Path("data/target/processed/features/iedb_current_human_linear_sample_with_basic_structure_features.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_basic_structure_features_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_basic_structure_feature_tables(
        structure_ready_csv=args.structure_ready_csv,
        structure_feature_csv=args.structure_feature_csv,
        sample_feature_csv=args.sample_feature_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
