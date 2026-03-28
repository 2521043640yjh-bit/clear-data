from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from structure_basic_features import extract_atom_dataframe


ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{entry_id}"
POLYMER_ENTITY_URL = "https://data.rcsb.org/rest/v1/core/polymer_entity/{entry_id}/{entity_id}"
USER_AGENT = "Mozilla/5.0"


def normalize_missing(value: object) -> str | None:
    if value is None:
        return None
    if isinstance(value, float) and pd.isna(value):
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


def fetch_json(url: str, session: requests.Session) -> dict[str, object] | None:
    try:
        response = session.get(url, timeout=(20, 60))
        if response.status_code == 404:
            return None
        response.raise_for_status()
        return response.json()
    except Exception:  # pragma: no cover - live path
        return None


def extract_imgt_labels(polymer_entity_payload: dict[str, object]) -> dict[str, str | None]:
    result = {
        "imgt_receptor_type": None,
        "imgt_receptor_description": None,
        "imgt_protein_name": None,
    }
    for feature in polymer_entity_payload.get("rcsb_polymer_entity_feature", []) or []:
        feature_type = normalize_missing(feature.get("type"))
        name = normalize_missing(feature.get("name"))
        if feature_type == "IMGT_ANTIBODY_RECEPTOR_TYPE":
            result["imgt_receptor_type"] = name
        elif feature_type == "IMGT_ANTIBODY_RECEPTOR_DESCRIPTION":
            result["imgt_receptor_description"] = name
        elif feature_type == "IMGT_ANTIBODY_PROTEIN_NAME":
            result["imgt_protein_name"] = name
    return result


def classify_entity_role(polymer_entity_payload: dict[str, object], entity_description: str | None) -> dict[str, bool]:
    imgt = extract_imgt_labels(polymer_entity_payload)
    imgt_type = normalize_missing(imgt["imgt_receptor_type"])
    description = (entity_description or "").lower()

    is_antibody = imgt_type == "IG" or "fab" in description or "antibody" in description or "immunoglobulin" in description
    is_tcr = imgt_type == "TR" or "t cell receptor" in description or "tcr" in description
    is_mhc = imgt_type == "MH" or "hla" in description or "mhc" in description or "histocompatibility" in description
    is_beta2m = "beta-2 microglobulin" in description or "beta 2 microglobulin" in description
    is_peptide = "peptide" in description

    return {
        "is_antibody_like": bool(is_antibody),
        "is_tcr_like": bool(is_tcr),
        "is_mhc_like": bool(is_mhc),
        "is_beta2m_like": bool(is_beta2m),
        "is_peptide_like": bool(is_peptide),
        **imgt,
    }


def collect_entity_inventory(entry_id: str, session: requests.Session) -> list[dict[str, object]]:
    entry_payload = fetch_json(ENTRY_URL.format(entry_id=entry_id), session)
    if not entry_payload:
        return []

    entity_ids = (
        entry_payload.get("rcsb_entry_container_identifiers", {}) or {}
    ).get("polymer_entity_ids", []) or []

    rows: list[dict[str, object]] = []
    for entity_id in entity_ids:
        entity_payload = fetch_json(POLYMER_ENTITY_URL.format(entry_id=entry_id, entity_id=entity_id), session)
        if not entity_payload:
            continue

        polymer = entity_payload.get("rcsb_polymer_entity", {}) or {}
        container = entity_payload.get("rcsb_polymer_entity_container_identifiers", {}) or {}
        entity_poly = entity_payload.get("entity_poly", {}) or {}
        description = normalize_missing(polymer.get("pdbx_description"))
        role_flags = classify_entity_role(entity_payload, description)
        rows.append(
            {
                "structure_id": entry_id,
                "entity_id": normalize_entity_id(entity_id),
                "entity_description": description,
                "entity_poly_type": normalize_missing(entity_poly.get("type")),
                "entity_polymer_type": normalize_missing(entity_poly.get("rcsb_entity_polymer_type")),
                "chain_ids": "|".join(container.get("asym_ids", []) or []) or None,
                "auth_chain_ids": "|".join(container.get("auth_asym_ids", []) or []) or None,
                "uniprot_ids": "|".join(container.get("uniprot_ids", []) or []) or None,
                **role_flags,
            }
        )
    return rows


def min_contact_distance(target_coords: np.ndarray, partner_coords: np.ndarray, threshold: float = 5.0) -> float | None:
    if len(target_coords) == 0 or len(partner_coords) == 0:
        return None

    best_sq: float | None = None
    chunk = 2000
    threshold_sq = threshold * threshold
    for start in range(0, len(target_coords), chunk):
        target_chunk = target_coords[start : start + chunk]
        diff = target_chunk[:, None, :] - partner_coords[None, :, :]
        sq = np.sum(diff * diff, axis=2)
        local_best = float(np.min(sq))
        if best_sq is None or local_best < best_sq:
            best_sq = local_best
        if local_best <= threshold_sq:
            return float(np.sqrt(local_best))
    return float(np.sqrt(best_sq)) if best_sq is not None else None


def build_complex_candidate_tables(
    structure_ready_csv: Path,
    raw_pdb_dir: Path,
    entity_inventory_csv: Path,
    candidate_csv: Path,
    summary_json: Path,
) -> dict[str, object]:
    ready = pd.read_csv(structure_ready_csv, low_memory=False)
    pdb_ready = ready[ready["structure_selected_source"] == "PDB"].copy()
    unique_structure_ids = sorted(pdb_ready["structure_selected_id"].dropna().astype(str).unique().tolist())

    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})

    inventory_rows: list[dict[str, object]] = []
    for structure_id in unique_structure_ids:
        inventory_rows.extend(collect_entity_inventory(structure_id, session))
    inventory = pd.DataFrame(inventory_rows)

    atom_cache: dict[str, pd.DataFrame] = {}
    candidate_rows: list[dict[str, object]] = []
    for row in pdb_ready.itertuples(index=False):
        structure_id = str(row.structure_selected_id)
        target_entity_id = normalize_entity_id(getattr(row, "pdb_best_entity_id", None))
        receptor_type = normalize_missing(getattr(row, "receptor_type", None)) or "unknown"

        structure_entities = inventory[inventory["structure_id"] == structure_id].copy()
        non_target = structure_entities[structure_entities["entity_id"] != target_entity_id].copy()

        if receptor_type == "Antibody":
            receptor_entities = non_target[non_target["is_antibody_like"].fillna(False)]
        elif receptor_type == "TCR":
            receptor_entities = non_target[non_target["is_tcr_like"].fillna(False)]
        else:
            receptor_entities = non_target.iloc[0:0]

        has_receptor_counterpart = not receptor_entities.empty
        counterpart_entity_ids = receptor_entities["entity_id"].dropna().astype(str).tolist()

        if structure_id not in atom_cache:
            structure_path = Path(row.structure_local_path) if isinstance(row.structure_local_path, str) else raw_pdb_dir / f"{structure_id}.cif"
            if structure_path.exists():
                atom_cache[structure_id] = extract_atom_dataframe(
                    structure_path.read_text(encoding="utf-8", errors="ignore").splitlines()
                )
            else:
                atom_cache[structure_id] = pd.DataFrame()

        atom_frame = atom_cache[structure_id]
        heavy = atom_frame[atom_frame.get("type_symbol", pd.Series(dtype=object)).fillna("") != "H"].copy() if not atom_frame.empty else atom_frame
        target_atoms = (
            heavy[heavy["label_entity_id"].astype(str) == str(target_entity_id)][["x", "y", "z"]].dropna().to_numpy(dtype=float)
            if (not heavy.empty and target_entity_id and "label_entity_id" in heavy.columns)
            else np.empty((0, 3))
        )
        partner_atoms = (
            heavy[heavy["label_entity_id"].astype(str).isin(counterpart_entity_ids)][["x", "y", "z"]].dropna().to_numpy(dtype=float)
            if (not heavy.empty and counterpart_entity_ids and "label_entity_id" in heavy.columns)
            else np.empty((0, 3))
        )
        min_distance = min_contact_distance(target_atoms, partner_atoms, threshold=5.0)
        has_direct_contact = min_distance is not None and min_distance <= 5.0

        reason = "no_counterpart_entity"
        if has_receptor_counterpart and has_direct_contact:
            reason = "counterpart_entity_with_direct_contact"
        elif has_receptor_counterpart:
            reason = "counterpart_entity_without_direct_contact"

        candidate_rows.append(
            {
                **row._asdict(),
                "complex_candidate_flag": bool(has_receptor_counterpart and has_direct_contact),
                "complex_candidate_reason": reason,
                "complex_receptor_entity_count": int(len(receptor_entities)),
                "complex_receptor_entity_ids": "|".join(counterpart_entity_ids) or None,
                "complex_has_antibody_entity": bool(non_target["is_antibody_like"].fillna(False).any()) if not non_target.empty else False,
                "complex_has_tcr_entity": bool(non_target["is_tcr_like"].fillna(False).any()) if not non_target.empty else False,
                "complex_has_mhc_entity": bool(non_target["is_mhc_like"].fillna(False).any()) if not non_target.empty else False,
                "complex_has_beta2m_entity": bool(non_target["is_beta2m_like"].fillna(False).any()) if not non_target.empty else False,
                "complex_has_peptide_entity": bool(non_target["is_peptide_like"].fillna(False).any()) if not non_target.empty else False,
                "complex_min_heavy_atom_distance": min_distance,
            }
        )

    candidates = pd.DataFrame(candidate_rows)

    entity_inventory_csv.parent.mkdir(parents=True, exist_ok=True)
    candidate_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    inventory.to_csv(entity_inventory_csv, index=False, encoding="utf-8-sig")
    candidates.to_csv(candidate_csv, index=False, encoding="utf-8-sig")

    summary = {
        "input_file": structure_ready_csv.name,
        "pdb_row_count": int(len(pdb_ready)),
        "pdb_unique_structure_count": int(len(unique_structure_ids)),
        "entity_inventory_count": int(len(inventory)),
        "complex_candidate_rows": int(candidates["complex_candidate_flag"].fillna(False).sum()) if not candidates.empty else 0,
        "complex_candidate_unique_pdb": int(
            candidates.loc[candidates["complex_candidate_flag"].fillna(False), "structure_selected_id"].nunique()
        )
        if not candidates.empty
        else 0,
        "candidate_reason_counts": candidates["complex_candidate_reason"].fillna("missing").value_counts(dropna=False).sort_index().to_dict()
        if not candidates.empty
        else {},
        "receptor_type_counts": candidates.loc[candidates["complex_candidate_flag"].fillna(False), "receptor_type"]
        .value_counts(dropna=False)
        .sort_index()
        .to_dict()
        if not candidates.empty
        else {},
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build a likely true-complex candidate table using RCSB entity metadata and local coordinates.")
    parser.add_argument(
        "--structure-ready-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_ready_metadata.csv"),
    )
    parser.add_argument(
        "--raw-pdb-dir",
        type=Path,
        default=Path("data/target/raw/pdb"),
    )
    parser.add_argument(
        "--entity-inventory-csv",
        type=Path,
        default=Path("data/target/processed/metadata/pdb_entity_inventory.csv"),
    )
    parser.add_argument(
        "--candidate-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_complex_candidates.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_complex_candidates_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_complex_candidate_tables(
        structure_ready_csv=args.structure_ready_csv,
        raw_pdb_dir=args.raw_pdb_dir,
        entity_inventory_csv=args.entity_inventory_csv,
        candidate_csv=args.candidate_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
