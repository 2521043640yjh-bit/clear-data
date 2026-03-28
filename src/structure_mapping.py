from __future__ import annotations

import argparse
import json
import re
import time
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import requests


DEFAULT_HEADERS = {"User-Agent": "Mozilla/5.0"}
RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{entry_id}"
RCSB_POLYMER_ENTITY_URL = "https://data.rcsb.org/rest/v1/core/polymer_entity/{entry_id}/{entity_id}"
ALPHAFOLD_PREDICTION_URLS = (
    "https://alphafold.ebi.ac.uk/api/prediction/{accession}",
    "https://alphafold.com/api/prediction/{accession}",
)
UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search?query={query}&fields=accession,id,protein_name,organism_name&size=5&format=json"
UNIPROT_PATTERN = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)
ACCESSION_EXTRACT_PATTERN = re.compile(r"(?:^|/)([A-Z0-9_]+)(?:\.[0-9]+)?$")


@dataclass
class PdbCandidate:
    entry_id: str
    entity_id: str
    polymer_entity_id: str
    title: str | None
    method: str | None
    resolution: float | None
    entity_sequence_coverage: float | None
    reference_sequence_coverage: float | None
    uniprot_ids: list[str]
    rcsb_url: str
    cif_url: str


def _request_json(
    session: requests.Session,
    method: str,
    url: str,
    *,
    json_payload: dict[str, object] | None = None,
    timeout: int = 60,
) -> dict | list:
    last_error: Exception | None = None
    for verify in (True, False):
        try:
            response = session.request(
                method,
                url,
                json=json_payload,
                timeout=timeout,
                verify=verify,
            )
            response.raise_for_status()
            return response.json()
        except Exception as exc:  # pragma: no cover - exercised in live runs
            last_error = exc
            time.sleep(1)
    raise RuntimeError(f"Request failed for {url}: {last_error}") from last_error


def normalize_antigen_accession(raw_value: object) -> tuple[str | None, str]:
    if pd.isna(raw_value):
        return None, "missing"

    raw_text = str(raw_value).strip()
    if not raw_text:
        return None, "missing"

    match = ACCESSION_EXTRACT_PATTERN.search(raw_text)
    candidate = match.group(1) if match else raw_text
    if UNIPROT_PATTERN.match(candidate):
        return candidate, "uniprot_like"
    return candidate, "non_uniprot_accession"


def resolve_via_uniprot_search(
    session: requests.Session,
    accession: str,
) -> dict[str, object]:
    query = requests.utils.quote(accession, safe="")
    payload = _request_json(
        session,
        "GET",
        UNIPROT_SEARCH_URL.format(query=query),
    )
    results = payload.get("results", []) if isinstance(payload, dict) else []
    if len(results) != 1:
        return {
            "uniprot_resolution_status": "no_unique_match" if results else "no_match",
            "resolved_uniprot_accession": None,
            "resolved_uniprot_id": None,
            "resolved_uniprot_organism": None,
            "resolved_uniprot_protein_name": None,
        }

    result = results[0]
    protein_description = result.get("proteinDescription") or {}
    recommended_name = protein_description.get("recommendedName") or {}
    full_name = recommended_name.get("fullName") or {}
    return {
        "uniprot_resolution_status": "resolved",
        "resolved_uniprot_accession": result.get("primaryAccession"),
        "resolved_uniprot_id": result.get("uniProtkbId"),
        "resolved_uniprot_organism": (result.get("organism") or {}).get("scientificName"),
        "resolved_uniprot_protein_name": full_name.get("value"),
    }


def search_pdb_polymer_entities(session: requests.Session, accession: str, max_hits: int = 25) -> list[str]:
    payload = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": accession,
            },
        },
        "return_type": "polymer_entity",
        "request_options": {
            "paginate": {"start": 0, "rows": max_hits},
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}],
        },
    }
    payload_json = _request_json(session, "POST", RCSB_SEARCH_URL, json_payload=payload)
    result_set = payload_json.get("result_set", [])
    return [str(row["identifier"]) for row in result_set]


def fetch_pdb_candidate(session: requests.Session, polymer_entity_identifier: str) -> PdbCandidate | None:
    if "_" not in polymer_entity_identifier:
        return None
    entry_id, entity_id = polymer_entity_identifier.split("_", 1)

    entity_payload = _request_json(
        session,
        "GET",
        RCSB_POLYMER_ENTITY_URL.format(entry_id=entry_id, entity_id=entity_id),
    )
    entry_payload = _request_json(
        session,
        "GET",
        RCSB_ENTRY_URL.format(entry_id=entry_id),
    )

    identifiers = entity_payload.get("rcsb_polymer_entity_container_identifiers", {}) or {}
    reference_identifiers = identifiers.get("reference_sequence_identifiers", []) or []
    best_reference = next(
        (
            item
            for item in reference_identifiers
            if item.get("database_name") == "UniProt"
        ),
        {},
    )
    entry_info = entry_payload.get("rcsb_entry_info", {}) or {}
    resolutions = entry_info.get("resolution_combined") or []
    resolution = resolutions[0] if resolutions else None

    return PdbCandidate(
        entry_id=entry_id,
        entity_id=entity_id,
        polymer_entity_id=polymer_entity_identifier,
        title=(entry_payload.get("struct", {}) or {}).get("title"),
        method=(entry_payload.get("exptl", [{}])[0] or {}).get("method"),
        resolution=float(resolution) if resolution is not None else None,
        entity_sequence_coverage=best_reference.get("entity_sequence_coverage"),
        reference_sequence_coverage=best_reference.get("reference_sequence_coverage"),
        uniprot_ids=list(identifiers.get("uniprot_ids") or []),
        rcsb_url=f"https://www.rcsb.org/structure/{entry_id}",
        cif_url=f"https://files.rcsb.org/download/{entry_id}.cif",
    )


def choose_best_pdb_candidate(candidates: list[PdbCandidate]) -> PdbCandidate | None:
    if not candidates:
        return None

    def method_rank(method: str | None) -> int:
        method_text = (method or "").upper()
        if "X-RAY" in method_text:
            return 0
        if "ELECTRON" in method_text:
            return 1
        if "NMR" in method_text:
            return 2
        return 3

    return sorted(
        candidates,
        key=lambda item: (
            -(item.reference_sequence_coverage or -1.0),
            -(item.entity_sequence_coverage or -1.0),
            method_rank(item.method),
            item.resolution if item.resolution is not None else 999.0,
            item.entry_id,
        ),
    )[0]


def query_best_pdb_match(session: requests.Session, accession: str) -> dict[str, object]:
    identifiers = search_pdb_polymer_entities(session, accession=accession)
    candidates = [candidate for identifier in identifiers if (candidate := fetch_pdb_candidate(session, identifier))]
    best = choose_best_pdb_candidate(candidates)
    if best is None:
        return {
            "pdb_query_status": "no_match",
            "pdb_hit_count": 0,
        }
    return {
        "pdb_query_status": "matched",
        "pdb_hit_count": len(candidates),
        "pdb_best_entry_id": best.entry_id,
        "pdb_best_entity_id": best.entity_id,
        "pdb_best_polymer_entity_id": best.polymer_entity_id,
        "pdb_best_title": best.title,
        "pdb_best_method": best.method,
        "pdb_best_resolution": best.resolution,
        "pdb_best_entity_sequence_coverage": best.entity_sequence_coverage,
        "pdb_best_reference_sequence_coverage": best.reference_sequence_coverage,
        "pdb_best_uniprot_ids": "|".join(best.uniprot_ids),
        "pdb_best_rcsb_url": best.rcsb_url,
        "pdb_best_cif_url": best.cif_url,
    }


def query_alphafold_match(session: requests.Session, accession: str) -> dict[str, object]:
    payload = None
    for url_template in ALPHAFOLD_PREDICTION_URLS:
        try:
            payload = _request_json(
                session,
                "GET",
                url_template.format(accession=accession),
            )
            break
        except Exception:
            continue
    if not payload:
        return {"alphafold_query_status": "query_failed"}

    exact_candidates = [
        item for item in payload
        if item.get("uniprotAccession") == accession
    ]
    if not exact_candidates:
        return {"alphafold_query_status": "no_match"}

    best = sorted(
        exact_candidates,
        key=lambda item: (
            0 if item.get("modelEntityId") == f"AF-{accession}-F1" else 1,
            -(item.get("latestVersion") or 0),
            -(item.get("sequenceEnd") or 0),
            -(item.get("globalMetricValue") or -1.0),
        ),
    )[0]
    return {
        "alphafold_query_status": "matched",
        "alphafold_hit_count": len(exact_candidates),
        "alphafold_model_entity_id": best.get("modelEntityId"),
        "alphafold_entry_id": best.get("entryId"),
        "alphafold_latest_version": best.get("latestVersion"),
        "alphafold_global_metric_value": best.get("globalMetricValue"),
        "alphafold_organism": best.get("organismScientificName"),
        "alphafold_uniprot_description": best.get("uniprotDescription"),
        "alphafold_pdb_url": best.get("pdbUrl"),
        "alphafold_cif_url": best.get("cifUrl"),
        "alphafold_confidence_json_url": best.get("plddtDocUrl"),
    }


def _record_key(antigen_name: object, antigen_id: object) -> tuple[str, str]:
    def normalize(value: object) -> str:
        if pd.isna(value):
            return ""
        return str(value)

    return normalize(antigen_name), normalize(antigen_id)


def load_seed_mapping(seed_mapping_csv: Path | None) -> dict[tuple[str, str], dict[str, object]]:
    if seed_mapping_csv is None or not seed_mapping_csv.exists():
        return {}

    seed_frame = pd.read_csv(seed_mapping_csv, low_memory=False).drop_duplicates(
        subset=["antigen_name", "antigen_id"],
        keep="first",
    )
    seed_lookup: dict[tuple[str, str], dict[str, object]] = {}
    for row in seed_frame.to_dict(orient="records"):
        seed_lookup[_record_key(row.get("antigen_name"), row.get("antigen_id"))] = row
    return seed_lookup


def map_antigens(metadata_csv: Path, seed_mapping_csv: Path | None = None) -> pd.DataFrame:
    source = pd.read_csv(metadata_csv, low_memory=False)
    unique_antigens = source[["antigen_name", "antigen_id"]].drop_duplicates().reset_index(drop=True)
    unique_antigens["normalized_accession"], unique_antigens["accession_kind"] = zip(
        *unique_antigens["antigen_id"].map(normalize_antigen_accession)
    )
    seed_lookup = load_seed_mapping(seed_mapping_csv)

    session = requests.Session()
    session.headers.update(DEFAULT_HEADERS)
    pdb_cache: dict[str, dict[str, object]] = {}
    alphafold_cache: dict[str, dict[str, object]] = {}
    uniprot_resolution_cache: dict[str, dict[str, object]] = {}

    rows: list[dict[str, object]] = []
    for record in unique_antigens.to_dict(orient="records"):
        seed_row = seed_lookup.get(_record_key(record["antigen_name"], record["antigen_id"]))
        if seed_row is not None:
            row = dict(seed_row)
            row["antigen_name"] = record["antigen_name"]
            row["antigen_id"] = record["antigen_id"]
            row["mapping_seed_source"] = str(seed_mapping_csv)
            rows.append(row)
            continue

        row = dict(record)
        row["mapping_seed_source"] = None
        accession = record["normalized_accession"]

        row.update(
            {
                "uniprot_resolution_status": "not_needed" if record["accession_kind"] == "uniprot_like" else "not_attempted",
                "resolved_uniprot_accession": accession if record["accession_kind"] == "uniprot_like" else None,
                "resolved_uniprot_id": None,
                "resolved_uniprot_organism": None,
                "resolved_uniprot_protein_name": None,
            }
        )

        effective_accession = accession
        if accession and record["accession_kind"] == "non_uniprot_accession":
            if accession not in uniprot_resolution_cache:
                try:
                    uniprot_resolution_cache[accession] = resolve_via_uniprot_search(session, accession)
                except Exception:
                    uniprot_resolution_cache[accession] = {
                        "uniprot_resolution_status": "query_failed",
                        "resolved_uniprot_accession": None,
                        "resolved_uniprot_id": None,
                        "resolved_uniprot_organism": None,
                        "resolved_uniprot_protein_name": None,
                    }
            row.update(uniprot_resolution_cache[accession])
            if row.get("resolved_uniprot_accession"):
                effective_accession = row["resolved_uniprot_accession"]
                row["accession_kind"] = "resolved_to_uniprot"

        if effective_accession and row["accession_kind"] in {"uniprot_like", "resolved_to_uniprot"}:
            if effective_accession not in pdb_cache:
                try:
                    pdb_cache[effective_accession] = query_best_pdb_match(session, effective_accession)
                except Exception:
                    pdb_cache[effective_accession] = {"pdb_query_status": "query_failed", "pdb_hit_count": 0}
            if effective_accession not in alphafold_cache:
                try:
                    alphafold_cache[effective_accession] = query_alphafold_match(session, effective_accession)
                except Exception:
                    alphafold_cache[effective_accession] = {"alphafold_query_status": "query_failed"}
            row.update(pdb_cache[effective_accession])
            row.update(alphafold_cache[effective_accession])
        else:
            row.update(
                {
                    "pdb_query_status": "skipped_non_uniprot",
                    "pdb_hit_count": 0,
                    "alphafold_query_status": "skipped_non_uniprot",
                }
            )

        if row.get("pdb_query_status") == "matched":
            row["selected_structure_source"] = "PDB"
            row["selected_structure_id"] = row.get("pdb_best_entry_id")
            row["selected_structure_url"] = row.get("pdb_best_cif_url")
        elif row.get("alphafold_query_status") == "matched":
            row["selected_structure_source"] = "AlphaFold"
            row["selected_structure_id"] = row.get("alphafold_entry_id")
            row["selected_structure_url"] = row.get("alphafold_cif_url")
        else:
            row["selected_structure_source"] = "unresolved"
            row["selected_structure_id"] = None
            row["selected_structure_url"] = None

        rows.append(row)

    return pd.DataFrame(rows)


def build_summary(mapping_frame: pd.DataFrame, metadata_csv: Path, seed_mapping_csv: Path | None = None) -> dict[str, object]:
    return {
        "input_file": metadata_csv.name,
        "unique_antigen_count": int(len(mapping_frame)),
        "seed_mapping_file": seed_mapping_csv.name if seed_mapping_csv else None,
        "seed_reused_count": int(mapping_frame["mapping_seed_source"].notna().sum()) if "mapping_seed_source" in mapping_frame else 0,
        "accession_kind_counts": mapping_frame["accession_kind"].value_counts(dropna=False).sort_index().to_dict(),
        "pdb_query_status_counts": mapping_frame["pdb_query_status"].value_counts(dropna=False).sort_index().to_dict(),
        "alphafold_query_status_counts": mapping_frame["alphafold_query_status"].value_counts(dropna=False).sort_index().to_dict(),
        "selected_structure_source_counts": mapping_frame["selected_structure_source"].value_counts(dropna=False).sort_index().to_dict(),
    }


def run_mapping(
    metadata_csv: Path,
    output_csv: Path,
    summary_json: Path,
    seed_mapping_csv: Path | None = None,
) -> dict[str, object]:
    mapping_frame = map_antigens(metadata_csv, seed_mapping_csv=seed_mapping_csv)
    summary = build_summary(mapping_frame, metadata_csv, seed_mapping_csv=seed_mapping_csv)

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    mapping_frame.to_csv(output_csv, index=False, encoding="utf-8-sig")
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Map antigens to PDB and AlphaFold structures.")
    parser.add_argument(
        "--metadata-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_strict_core_metadata.csv"),
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_mapping.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_mapping_summary.json"),
    )
    parser.add_argument(
        "--seed-mapping-csv",
        type=Path,
        default=None,
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = run_mapping(
        metadata_csv=args.metadata_csv,
        output_csv=args.output_csv,
        summary_json=args.summary_json,
        seed_mapping_csv=args.seed_mapping_csv,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
