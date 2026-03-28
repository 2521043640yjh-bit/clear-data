from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pandas as pd


MISSING_TOKENS = {"?", ".", ""}

ANTIBODY_RE = re.compile(
    r"\b(fab\d*|antibody|immunoglobulin|nanobody|vhh|scfv|single-chain fv|single chain fv)\b",
    re.IGNORECASE,
)
TCR_RE = re.compile(
    r"\b(tcr|t-cell receptor|t cell receptor|tcr alpha|tcr beta|t cell receptor alpha chain|t cell receptor beta chain)\b",
    re.IGNORECASE,
)
MHC_RE = re.compile(
    r"\b(hla(?:-[a-z0-9]+)?|mhc|histocompatibility antigen|beta-2-microglobulin|class i|class ii|dr alpha|dr beta)\b",
    re.IGNORECASE,
)
PEPTIDE_RE = re.compile(r"\b(peptide|epitope)\b", re.IGNORECASE)
COMPLEX_RE = re.compile(r"\bcomplex\b|bound to|in complex with|complexed with|tcr/", re.IGNORECASE)


def normalize_token(value: str | None) -> str | None:
    if value is None:
        return None
    stripped = value.strip()
    if stripped in MISSING_TOKENS:
        return None
    return stripped


def read_text_lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8", errors="ignore").splitlines()


def parse_single_value(lines: list[str], field_name: str) -> str | None:
    prefix = f"{field_name} "
    for idx, line in enumerate(lines):
        stripped = line.strip()
        if not stripped.startswith(field_name):
            continue

        if stripped == field_name and idx + 1 < len(lines):
            next_line = lines[idx + 1]
            if next_line.startswith(";"):
                collected: list[str] = []
                for follow in lines[idx + 2 :]:
                    if follow.startswith(";"):
                        break
                    collected.append(follow.rstrip())
                return normalize_token(" ".join(collected))
            return normalize_token(next_line)

        value = stripped[len(prefix) :].strip()
        return normalize_token(value.strip("'\""))
    return None


def consume_nonspace(lines: list[str], line_idx: int, col_idx: int) -> tuple[int, int] | None:
    while line_idx < len(lines):
        line = lines[line_idx]
        while col_idx < len(line) and line[col_idx].isspace():
            col_idx += 1
        if col_idx < len(line):
            return line_idx, col_idx
        line_idx += 1
        col_idx = 0
    return None


def consume_value(lines: list[str], line_idx: int, col_idx: int) -> tuple[str | None, int, int]:
    position = consume_nonspace(lines, line_idx, col_idx)
    if position is None:
        return None, len(lines), 0

    line_idx, col_idx = position
    line = lines[line_idx]

    if col_idx == 0:
        stripped = line.strip()
        if stripped == "#" or stripped == "loop_" or stripped.startswith("_"):
            return None, line_idx, col_idx

    char = line[col_idx]
    if col_idx == 0 and char == ";":
        collected: list[str] = []
        line_idx += 1
        while line_idx < len(lines):
            block_line = lines[line_idx]
            if block_line.startswith(";"):
                line_idx += 1
                return "\n".join(collected), line_idx, 0
            collected.append(block_line)
            line_idx += 1
        return "\n".join(collected), line_idx, 0

    if char in {"'", '"'}:
        quote = char
        col_idx += 1
        start = col_idx
        while col_idx < len(line):
            if line[col_idx] == quote:
                return line[start:col_idx], line_idx, col_idx + 1
            col_idx += 1
        # Fall back to the rest of the line if the quote is never closed.
        return line[start:].strip(), line_idx + 1, 0

    start = col_idx
    while col_idx < len(line) and not line[col_idx].isspace():
        col_idx += 1
    return line[start:col_idx], line_idx, col_idx


def parse_loop_rows(lines: list[str], field_prefix: str) -> tuple[list[str], list[list[str]]]:
    pointer = 0
    while pointer < len(lines):
        if lines[pointer].strip() != "loop_":
            pointer += 1
            continue

        headers: list[str] = []
        header_ptr = pointer + 1
        while header_ptr < len(lines) and lines[header_ptr].strip().startswith("_"):
            headers.append(lines[header_ptr].strip())
            header_ptr += 1

        if not headers or not headers[0].startswith(field_prefix):
            pointer = header_ptr
            continue

        rows: list[list[str]] = []
        line_idx = header_ptr
        col_idx = 0
        while True:
            row: list[str] = []
            for _ in headers:
                value, next_line_idx, next_col_idx = consume_value(lines, line_idx, col_idx)
                if value is None:
                    return headers, rows
                row.append(value)
                line_idx = next_line_idx
                col_idx = next_col_idx
            rows.append(row)

    return [], []


def parse_entities(lines: list[str]) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    entity_headers, entity_rows = parse_loop_rows(lines, "_entity.")
    poly_headers, poly_rows = parse_loop_rows(lines, "_entity_poly.")

    poly_by_entity: dict[str, dict[str, object]] = {}
    if poly_headers:
        poly_map = {header: idx for idx, header in enumerate(poly_headers)}
        for row in poly_rows:
            entity_id = normalize_token(row[poly_map["_entity_poly.entity_id"]])
            if not entity_id:
                continue
            strand_ids = []
            raw_strands = normalize_token(row[poly_map.get("_entity_poly.pdbx_strand_id", -1)]) if "_entity_poly.pdbx_strand_id" in poly_map else None
            if raw_strands:
                strand_ids = [part.strip() for part in raw_strands.split(",") if part.strip()]
            poly_by_entity[entity_id] = {
                "poly_type": normalize_token(row[poly_map.get("_entity_poly.type", -1)]) if "_entity_poly.type" in poly_map else None,
                "strand_ids": strand_ids,
            }

    entities: list[dict[str, object]] = []
    if entity_headers:
        entity_map = {header: idx for idx, header in enumerate(entity_headers)}
        for row in entity_rows:
            entity_id = normalize_token(row[entity_map["_entity.id"]])
            if not entity_id:
                continue
            poly_info = poly_by_entity.get(entity_id, {})
            entities.append(
                {
                    "entity_id": entity_id,
                    "entity_type": normalize_token(row[entity_map.get("_entity.type", -1)]) if "_entity.type" in entity_map else None,
                    "description": normalize_token(row[entity_map.get("_entity.pdbx_description", -1)]) if "_entity.pdbx_description" in entity_map else None,
                    "poly_type": poly_info.get("poly_type"),
                    "strand_ids": poly_info.get("strand_ids", []),
                }
            )

    return entities, poly_by_entity.values()


def classify_text(text: str | None) -> dict[str, bool]:
    haystack = text or ""
    return {
        "has_antibody": bool(ANTIBODY_RE.search(haystack)),
        "has_tcr": bool(TCR_RE.search(haystack)),
        "has_mhc": bool(MHC_RE.search(haystack)),
        "has_peptide": bool(PEPTIDE_RE.search(haystack)),
        "has_complex_word": bool(COMPLEX_RE.search(haystack)),
    }


def entity_has_antibody_signal(entity_text: str) -> bool:
    lowered = entity_text.lower()
    has_regex_match = bool(ANTIBODY_RE.search(entity_text))
    has_light_chain = "light chain" in lowered or "light_chain" in lowered
    has_heavy_chain = "heavy chain" in lowered or "heavy_chain" in lowered
    return has_regex_match or has_light_chain or (has_heavy_chain and has_light_chain)


def build_asset_summary(pdb_dir: Path) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for path in sorted(pdb_dir.glob("*.cif")):
        lines = read_text_lines(path)
        title = parse_single_value(lines, "_struct.title")
        entities, _ = parse_entities(lines)

        entity_descriptions = [str(entity["description"]) for entity in entities if entity.get("description")]
        polymer_entities = [entity for entity in entities if entity.get("entity_type") == "polymer"]
        nonpoly_entities = [entity for entity in entities if entity.get("entity_type") == "non-polymer"]
        branched_entities = [entity for entity in entities if entity.get("entity_type") == "branched"]

        chain_ids = sorted(
            {
                chain_id
                for entity in entities
                for chain_id in entity.get("strand_ids", [])
            }
        )

        title_flags = classify_text(title)
        entity_text = " | ".join(entity_descriptions)
        entity_flags = classify_text(entity_text)

        entity_antibody_signal = entity_has_antibody_signal(entity_text)
        antibody_complex_like = title_flags["has_antibody"] or entity_antibody_signal
        tcr_complex_like = (title_flags["has_tcr"] or entity_flags["has_tcr"]) and (
            title_flags["has_mhc"] or entity_flags["has_mhc"]
        )
        mhc_complex_like = (
            not tcr_complex_like
            and (title_flags["has_mhc"] or entity_flags["has_mhc"])
            and (
                title_flags["has_peptide"]
                or entity_flags["has_peptide"]
                or "beta-2-microglobulin" in entity_text.lower()
                or title_flags["has_complex_word"]
            )
        )

        rows.append(
            {
                "pdb_id": path.stem,
                "structure_local_path": str(path),
                "title": title,
                "entity_description_text": entity_text,
                "entity_count": len(entities),
                "polymer_entity_count": len(polymer_entities),
                "nonpolymer_entity_count": len(nonpoly_entities),
                "branched_entity_count": len(branched_entities),
                "polymer_chain_count": len(chain_ids),
                "polymer_chain_ids": ",".join(chain_ids),
                "title_has_antibody": title_flags["has_antibody"],
                "title_has_tcr": title_flags["has_tcr"],
                "title_has_mhc": title_flags["has_mhc"],
                "title_has_peptide": title_flags["has_peptide"],
                "title_has_complex_word": title_flags["has_complex_word"],
                "entity_has_antibody": entity_antibody_signal,
                "entity_has_tcr": entity_flags["has_tcr"],
                "entity_has_mhc": entity_flags["has_mhc"],
                "entity_has_peptide": entity_flags["has_peptide"],
                "entity_has_complex_word": entity_flags["has_complex_word"],
                "title_potential_true_complex": antibody_complex_like or tcr_complex_like or mhc_complex_like,
                "entity_potential_true_complex": entity_antibody_signal
                or (entity_flags["has_tcr"] and entity_flags["has_mhc"])
                or (
                    entity_flags["has_mhc"]
                    and (entity_flags["has_peptide"] or "beta-2-microglobulin" in entity_text.lower())
                ),
                "antibody_complex_like": antibody_complex_like,
                "tcr_complex_like": tcr_complex_like,
                "mhc_complex_like": mhc_complex_like,
            }
        )

    return pd.DataFrame(rows)


def merge_row_level_flags(structure_ready: pd.DataFrame, assets: pd.DataFrame) -> pd.DataFrame:
    pdb_rows = structure_ready[
        (structure_ready["structure_available"] == True) & (structure_ready["structure_selected_source"] == "PDB")
    ].copy()
    return pdb_rows.merge(
        assets,
        left_on="structure_selected_id",
        right_on="pdb_id",
        how="left",
    )


def count_assets_and_rows(asset_frame: pd.DataFrame, row_frame: pd.DataFrame, flag_column: str) -> dict[str, int]:
    asset_subset = asset_frame[asset_frame[flag_column] == True].copy()
    row_subset = row_frame[row_frame[flag_column] == True].copy()
    return {
        "unique_pdb_count": int(asset_subset["pdb_id"].nunique()) if "pdb_id" in asset_subset else 0,
        "row_count": int(len(row_subset)),
    }


def build_summary(assets: pd.DataFrame, row_level: pd.DataFrame, mapping: pd.DataFrame) -> dict[str, object]:
    category_counts = {}
    for category in ["antibody_complex_like", "tcr_complex_like", "mhc_complex_like"]:
        subset_assets = assets[assets[category] == True]
        subset_rows = row_level[row_level[category] == True]
        category_counts[category] = {
            "unique_pdb_count": int(subset_assets["pdb_id"].nunique()),
            "row_count": int(len(subset_rows)),
        }

    title_counts = count_assets_and_rows(assets, row_level, "title_potential_true_complex")
    entity_counts = count_assets_and_rows(assets, row_level, "entity_potential_true_complex")
    union_assets = assets[
        (assets["title_potential_true_complex"] == True) | (assets["entity_potential_true_complex"] == True)
    ].copy()
    union_rows = row_level[
        (row_level["title_potential_true_complex"] == True) | (row_level["entity_potential_true_complex"] == True)
    ].copy()

    receptor_breakdown = (
        union_rows["receptor_type"].value_counts(dropna=False).sort_index().to_dict() if not union_rows.empty else {}
    )

    summary = {
        "local_pdb_asset_count": int(len(assets)),
        "mapping_unique_selected_pdb_count": int(
            mapping.loc[mapping["selected_structure_source"] == "PDB", "selected_structure_id"].nunique()
        ),
        "structure_ready_pdb_row_count": int(len(row_level)),
        "title_heuristic": title_counts,
        "entity_heuristic": entity_counts,
        "title_or_entity_union": {
            "unique_pdb_count": int(union_assets["pdb_id"].nunique()),
            "row_count": int(len(union_rows)),
            "receptor_type_counts": receptor_breakdown,
        },
        "category_counts": category_counts,
    }
    return summary


def run_analysis(
    pdb_dir: Path,
    structure_ready_csv: Path,
    mapping_csv: Path,
    pdb_output_csv: Path,
    row_output_csv: Path,
    summary_json: Path,
) -> dict[str, object]:
    assets = build_asset_summary(pdb_dir)
    structure_ready = pd.read_csv(structure_ready_csv, low_memory=False)
    mapping = pd.read_csv(mapping_csv, low_memory=False)
    row_level = merge_row_level_flags(structure_ready, assets)
    summary = build_summary(assets, row_level, mapping)

    pdb_output_csv.parent.mkdir(parents=True, exist_ok=True)
    row_output_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)

    assets.to_csv(pdb_output_csv, index=False, encoding="utf-8-sig")
    row_level.to_csv(row_output_csv, index=False, encoding="utf-8-sig")
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Analyze local PDB assets for immune-complex-like heuristics.")
    parser.add_argument("--pdb-dir", type=Path, default=Path("data/target/raw/pdb"))
    parser.add_argument(
        "--structure-ready-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_ready_metadata.csv"),
    )
    parser.add_argument(
        "--mapping-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_mapping_enriched.csv"),
    )
    parser.add_argument(
        "--pdb-output-csv",
        type=Path,
        default=Path("data/target/processed/metadata/pdb_complex_heuristic_asset_summary.csv"),
    )
    parser.add_argument(
        "--row-output-csv",
        type=Path,
        default=Path("data/target/processed/metadata/pdb_complex_heuristic_row_summary.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/pdb_complex_heuristic_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = run_analysis(
        pdb_dir=args.pdb_dir,
        structure_ready_csv=args.structure_ready_csv,
        mapping_csv=args.mapping_csv,
        pdb_output_csv=args.pdb_output_csv,
        row_output_csv=args.row_output_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
