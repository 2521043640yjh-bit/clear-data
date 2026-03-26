from __future__ import annotations

import argparse
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import pandas as pd


HIGH_AFFINITY_THRESHOLD_NM = 50.0
LOW_AFFINITY_THRESHOLD_NM = 1000.0


STRICT_ANTIBODY_DIRECT_METHODS = {
    "surface plasmon resonance spr",
    "bio layer interferometry assay",
    "calorimetry",
    "quartz crystal microbalance",
    "binding assay",
}

STRICT_TCR_DIRECT_METHODS = {
    "surface plasmon resonance spr",
    "binding assay",
}

IC50_LIKE_ANTIBODY_METHOD = "inhibition by antigen ic50"

DEDUPLICATION_SUBSET = [
    "epitope_sequence",
    "antigen_name",
    "antigen_id",
    "affinity_measure_type",
    "affinity_relation",
    "affinity_nM",
    "receptor_type",
    "reference_id",
]


UNIT_TO_NM = {
    "nm": 1.0,
    "nanomolar": 1.0,
    "nanomol": 1.0,
    "um": 1000.0,
    "μm": 1000.0,
    "µm": 1000.0,
    "micromolar": 1000.0,
    "mm": 1_000_000.0,
    "millimolar": 1_000_000.0,
    "pm": 0.001,
    "picomolar": 0.001,
    "m": 1_000_000_000.0,
    "molar": 1_000_000_000.0,
}


EXACT_COLUMN_ALIASES: dict[str, tuple[str, ...]] = {
    "epitope_sequence": (
        "epitope sequence",
        "linear sequence",
        "epitope linear sequence",
        "sequence",
        "epitope name",
        "epitope reference name",
    ),
    "antigen_name": (
        "antigen name",
        "source antigen name",
        "antigen",
        "epitope molecule parent",
        "assay antigen molecule parent",
        "assay antigen name",
    ),
    "antigen_id": (
        "uniprot id",
        "antigen uniprot id",
        "source antigen uniprot id",
        "antigen accession",
        "source antigen accession",
        "epitope source molecule iri",
        "epitope molecule parent iri",
        "assay antigen source molecule iri",
        "assay antigen molecule parent iri",
    ),
    "affinity_value_raw": (
        "quantitative measurement",
        "measured response",
        "response value",
        "assay quantitative measurement",
        "assay quantitative measurement",
    ),
    "affinity_unit_raw": (
        "unit",
        "measurement unit",
        "quantitative measurement unit",
        "assay unit",
        "assay units",
    ),
    "assay_descriptor": (
        "assay type",
        "method",
        "qualitative measurement",
        "assay qualitative measurement",
        "measured response type",
        "assay method",
        "assay response measured",
    ),
    "assay_method": (
        "assay method",
        "method",
    ),
    "assay_response_measured": (
        "assay response measured",
        "response measured",
        "measured response",
    ),
    "reference_pmid": (
        "pmid",
        "reference pmid",
        "pubmed id",
    ),
    "reference_doi": (
        "doi",
        "reference doi",
    ),
    "receptor_descriptor": (
        "receptor type",
        "receptor",
        "receptor name",
        "assay antibody antibody name",
        "effector cell tcr name",
    ),
    "antibody_name_raw": (
        "assay antibody antibody name",
        "antibody name",
    ),
    "tcr_name_raw": (
        "effector cell tcr name",
        "tcr name",
    ),
}


CONTAINS_COLUMN_ALIASES: dict[str, tuple[str, ...]] = {
    "epitope_sequence": ("epitope sequence", "linear sequence", "epitope name"),
    "antigen_name": ("antigen name", "molecule parent"),
    "antigen_id": ("uniprot", "accession", "molecule iri"),
    "affinity_value_raw": ("quantitative measurement", "measured response"),
    "affinity_unit_raw": ("unit", "units"),
    "assay_descriptor": ("assay type", "qualitative measurement", "method", "response measured"),
    "assay_method": ("assay method", "method"),
    "assay_response_measured": ("assay response measured", "response measured"),
    "reference_pmid": ("pmid", "pubmed"),
    "reference_doi": ("doi",),
    "receptor_descriptor": ("receptor", "antibody name", "tcr name"),
    "antibody_name_raw": ("antibody name",),
    "tcr_name_raw": ("tcr name",),
}


@dataclass(frozen=True)
class ParsedAffinity:
    relation: str | None
    value: float | None


def normalize_column_name(column_name: str) -> str:
    cleaned = column_name.strip().lower()
    cleaned = cleaned.replace("_", " ")
    cleaned = cleaned.replace("-", " ")
    cleaned = re.sub(r"[^a-z0-9\u00b5\u03bc ]+", " ", cleaned)
    return re.sub(r"\s+", " ", cleaned).strip()


def normalize_search_text(value: str) -> str:
    return normalize_column_name(value)


def build_normalized_columns(frame: pd.DataFrame) -> dict[str, str]:
    return {normalize_column_name(column): column for column in frame.columns}


def resolve_column(frame: pd.DataFrame, canonical_name: str) -> str | None:
    normalized_columns = build_normalized_columns(frame)

    for alias in EXACT_COLUMN_ALIASES.get(canonical_name, ()):
        if alias in normalized_columns:
            return normalized_columns[alias]

    for alias in CONTAINS_COLUMN_ALIASES.get(canonical_name, ()):
        for normalized_name, original_name in normalized_columns.items():
            if alias in normalized_name:
                return original_name

    return None


def first_non_empty(series: pd.Series) -> str | None:
    text = str(series).strip()
    if not text or text.lower() in {"nan", "none", "not available", "na", "n/a"}:
        return None
    return text


def parse_affinity_value(value: str | None) -> ParsedAffinity:
    if value is None:
        return ParsedAffinity(relation=None, value=None)

    raw_text = str(value).strip()
    if not raw_text:
        return ParsedAffinity(relation=None, value=None)

    raw_text = raw_text.replace(",", "")
    relation_match = re.match(r"^\s*(<=|>=|=|<|>)?\s*([0-9]+(?:\.[0-9]+)?)", raw_text)
    if relation_match is None:
        return ParsedAffinity(relation=None, value=None)

    relation = relation_match.group(1) or "="
    numeric_value = float(relation_match.group(2))
    return ParsedAffinity(relation=relation, value=numeric_value)


def normalize_unit(unit: str | None) -> str | None:
    if unit is None:
        return None

    normalized = str(unit).strip().lower()
    normalized = normalized.replace("μ", "μ")
    normalized = normalized.replace("µ", "µ")
    normalized = normalized.replace(" ", "")
    normalized = normalized.replace("[", "").replace("]", "")
    normalized = normalized.replace("(", "").replace(")", "")
    normalized = normalized.replace("kd", "")
    return normalized or None


def extract_accession(value: str | None) -> str | None:
    if value is None:
        return None

    text = str(value).strip()
    if not text:
        return None

    uniprot_match = re.search(r"/uniprot/([A-Z0-9]+)(?:[./]|$)", text, flags=re.IGNORECASE)
    if uniprot_match:
        return uniprot_match.group(1).upper()

    bare_match = re.search(r"\b([A-Z0-9]{1,10})\b", text)
    if bare_match and "http" not in text.lower():
        return bare_match.group(1).upper()

    return text


def convert_to_nm(value: float | None, unit: str | None) -> float | None:
    if value is None or unit is None:
        return None

    factor = UNIT_TO_NM.get(unit)
    if factor is None:
        return None
    return value * factor


def infer_measure_type(
    assay_method: str | None,
    assay_response_measured: str | None,
    affinity_value_column: str | None,
    source_file_name: str,
) -> str | None:
    search_space = normalize_search_text(
        " ".join(
            part
            for part in [
                assay_method or "",
                assay_response_measured or "",
                affinity_value_column or "",
                source_file_name,
            ]
            if part
        )
    )

    if "ic50" in search_space:
        return "IC50"
    if re.search(r"\bkd\b", search_space):
        return "KD"
    return None


def infer_receptor_type(
    antibody_name_raw: str | None,
    tcr_name_raw: str | None,
    receptor_descriptor: str | None,
    assay_method: str | None,
    assay_response_measured: str | None,
    source_file_name: str,
) -> str | None:
    if antibody_name_raw:
        return "Antibody"
    if tcr_name_raw:
        return "TCR"

    search_space = normalize_search_text(
        " ".join(
            part
            for part in [
                receptor_descriptor or "",
                assay_method or "",
                assay_response_measured or "",
                source_file_name,
            ]
            if part
        )
    )

    if "b cell" in search_space or "bcr" in search_space or "antibody" in search_space:
        return "Antibody"
    if "t cell" in search_space or "tcr" in search_space:
        return "TCR"
    return None


def clean_epitope_sequence(sequence: str | None) -> str | None:
    if sequence is None:
        return None

    cleaned = re.sub(r"\s+", "", sequence.upper())
    cleaned = cleaned.replace("-", "")
    if not cleaned:
        return None
    if not re.fullmatch(r"[A-Z]+", cleaned):
        return None
    return cleaned


def classify_affinity(affinity_nm: float | None, relation: str | None) -> str | None:
    if affinity_nm is None:
        return None

    if relation in {"<", "<="} and affinity_nm <= HIGH_AFFINITY_THRESHOLD_NM:
        return "high"
    if relation in {">", ">="} and affinity_nm >= LOW_AFFINITY_THRESHOLD_NM:
        return "low"
    if affinity_nm < HIGH_AFFINITY_THRESHOLD_NM:
        return "high"
    if affinity_nm >= LOW_AFFINITY_THRESHOLD_NM:
        return "low"
    return "medium"


def is_recommended_binary_sample(affinity_bucket: str | None) -> bool:
    return affinity_bucket in {"high", "low"}


def has_explicit_receptor_evidence(row: pd.Series) -> bool:
    receptor_type = row.get("receptor_type")
    if receptor_type == "Antibody":
        return bool(row.get("antibody_name_raw"))
    if receptor_type == "TCR":
        return bool(row.get("tcr_name_raw"))
    return False


def is_strict_direct_binding_method(receptor_type: str | None, assay_method: str | None) -> bool:
    if receptor_type is None or assay_method is None:
        return False

    normalized_method = normalize_search_text(assay_method)
    if receptor_type == "Antibody":
        return normalized_method in STRICT_ANTIBODY_DIRECT_METHODS
    if receptor_type == "TCR":
        return normalized_method in STRICT_TCR_DIRECT_METHODS
    return False


def is_ic50_like_antibody_method(assay_method: str | None) -> bool:
    if assay_method is None:
        return False
    return normalize_search_text(assay_method) == IC50_LIKE_ANTIBODY_METHOD


def iter_csv_files(input_dir: Path) -> Iterable[Path]:
    return sorted(path for path in input_dir.glob("*.csv") if path.is_file())


def source_priority(source_file: str | None) -> int:
    if source_file is None:
        return 99

    normalized = normalize_search_text(source_file)
    if "ic50 like" in normalized:
        return 0
    if "ic50" in normalized:
        return 1
    if "kd" in normalized:
        return 2
    return 3


def deduplicate_combined_frame(frame: pd.DataFrame) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()

    deduped = frame.copy()
    deduped["_source_priority"] = deduped["source_file"].map(source_priority)
    deduped = deduped.sort_values(
        by=DEDUPLICATION_SUBSET + ["_source_priority", "source_file", "source_row_number"],
        na_position="last",
    )
    deduped = deduped.drop_duplicates(subset=DEDUPLICATION_SUBSET, keep="first")
    deduped = deduped.drop(columns=["_source_priority"])
    deduped = deduped.reset_index(drop=True)
    return deduped


def clean_single_export(file_path: Path) -> pd.DataFrame:
    frame = pd.read_csv(file_path, dtype=str, keep_default_na=False)
    if frame.empty:
        return pd.DataFrame()

    epitope_col = resolve_column(frame, "epitope_sequence")
    antigen_name_col = resolve_column(frame, "antigen_name")
    antigen_id_col = resolve_column(frame, "antigen_id")
    affinity_value_col = resolve_column(frame, "affinity_value_raw")
    affinity_unit_col = resolve_column(frame, "affinity_unit_raw")
    assay_descriptor_col = resolve_column(frame, "assay_descriptor")
    assay_method_col = resolve_column(frame, "assay_method")
    assay_response_measured_col = resolve_column(frame, "assay_response_measured")
    receptor_descriptor_col = resolve_column(frame, "receptor_descriptor")
    antibody_name_col = resolve_column(frame, "antibody_name_raw")
    tcr_name_col = resolve_column(frame, "tcr_name_raw")
    pmid_col = resolve_column(frame, "reference_pmid")
    doi_col = resolve_column(frame, "reference_doi")

    records: list[dict[str, object]] = []
    for row_number, (_, row) in enumerate(frame.iterrows(), start=2):
        epitope_sequence = clean_epitope_sequence(
            first_non_empty(row[epitope_col]) if epitope_col else None
        )
        antigen_name = first_non_empty(row[antigen_name_col]) if antigen_name_col else None
        antigen_id = extract_accession(
            first_non_empty(row[antigen_id_col]) if antigen_id_col else None
        )
        affinity_value_raw = first_non_empty(row[affinity_value_col]) if affinity_value_col else None
        affinity_unit_raw = first_non_empty(row[affinity_unit_col]) if affinity_unit_col else None
        assay_descriptor = (
            first_non_empty(row[assay_descriptor_col]) if assay_descriptor_col else None
        )
        assay_method = first_non_empty(row[assay_method_col]) if assay_method_col else None
        assay_response_measured = (
            first_non_empty(row[assay_response_measured_col])
            if assay_response_measured_col
            else None
        )
        receptor_descriptor = (
            first_non_empty(row[receptor_descriptor_col]) if receptor_descriptor_col else None
        )
        antibody_name_raw = first_non_empty(row[antibody_name_col]) if antibody_name_col else None
        tcr_name_raw = first_non_empty(row[tcr_name_col]) if tcr_name_col else None
        reference_pmid = first_non_empty(row[pmid_col]) if pmid_col else None
        reference_doi = first_non_empty(row[doi_col]) if doi_col else None

        parsed_affinity = parse_affinity_value(affinity_value_raw)
        normalized_unit = normalize_unit(affinity_unit_raw)
        affinity_nm = convert_to_nm(parsed_affinity.value, normalized_unit)
        affinity_measure_type = infer_measure_type(
            assay_method=assay_method or assay_descriptor,
            assay_response_measured=assay_response_measured,
            affinity_value_column=affinity_value_col,
            source_file_name=file_path.name,
        )
        receptor_type = infer_receptor_type(
            antibody_name_raw=antibody_name_raw,
            tcr_name_raw=tcr_name_raw,
            receptor_descriptor=receptor_descriptor,
            assay_method=assay_method or assay_descriptor,
            assay_response_measured=assay_response_measured,
            source_file_name=file_path.name,
        )
        affinity_bucket = classify_affinity(affinity_nm, parsed_affinity.relation)

        records.append(
            {
                "epitope_sequence": epitope_sequence,
                "antigen_name": antigen_name,
                "antigen_id": antigen_id,
                "affinity_measure_type": affinity_measure_type,
                "affinity_relation": parsed_affinity.relation,
                "affinity_value_raw": affinity_value_raw,
                "affinity_unit_raw": affinity_unit_raw,
                "affinity_nM": affinity_nm,
                "assay_method": assay_method or assay_descriptor,
                "assay_response_measured": assay_response_measured,
                "receptor_type": receptor_type,
                "antibody_name_raw": antibody_name_raw,
                "tcr_name_raw": tcr_name_raw,
                "reference_pmid": reference_pmid,
                "reference_doi": reference_doi,
                "reference_id": reference_doi or reference_pmid,
                "affinity_bucket": affinity_bucket,
                "recommended_binary_set": is_recommended_binary_sample(affinity_bucket),
                "source_file": file_path.name,
                "source_row_number": row_number,
            }
        )

    cleaned = pd.DataFrame.from_records(records)
    if cleaned.empty:
        return cleaned

    cleaned = cleaned.dropna(subset=["epitope_sequence", "affinity_nM", "receptor_type"])
    cleaned = cleaned.drop_duplicates(
        subset=DEDUPLICATION_SUBSET
    )
    cleaned = cleaned.sort_values(
        by=["receptor_type", "affinity_measure_type", "affinity_nM", "epitope_sequence"],
        na_position="last",
    ).reset_index(drop=True)
    return cleaned


def build_strict_subsets(frame: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    if frame.empty:
        return frame.copy(), frame.copy()

    strict_direct_mask = frame.apply(has_explicit_receptor_evidence, axis=1) & frame.apply(
        lambda row: is_strict_direct_binding_method(row.get("receptor_type"), row.get("assay_method")),
        axis=1,
    )
    strict_direct = frame.loc[strict_direct_mask].copy()
    strict_core = strict_direct.loc[strict_direct["affinity_measure_type"] == "KD"].copy()

    strict_ic50_like_mask = frame.apply(has_explicit_receptor_evidence, axis=1) & frame.apply(
        lambda row: (
            row.get("receptor_type") == "Antibody"
            and row.get("affinity_measure_type") == "IC50"
            and is_ic50_like_antibody_method(row.get("assay_method"))
        ),
        axis=1,
    )
    strict_ic50_like = frame.loc[strict_ic50_like_mask].copy()
    strict_plus_ic50_like = pd.concat(
        [strict_core, strict_ic50_like],
        ignore_index=True,
    )
    strict_plus_ic50_like = deduplicate_combined_frame(strict_plus_ic50_like)

    strict_core = strict_core.sort_values(
        by=["receptor_type", "affinity_measure_type", "affinity_nM", "epitope_sequence"],
        na_position="last",
    ).reset_index(drop=True)
    strict_plus_ic50_like = strict_plus_ic50_like.sort_values(
        by=["receptor_type", "affinity_measure_type", "affinity_nM", "epitope_sequence"],
        na_position="last",
    ).reset_index(drop=True)
    return strict_core, strict_plus_ic50_like


def build_model_ready_frame(frame: pd.DataFrame) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()

    model_ready = frame.copy()
    model_ready = model_ready.loc[model_ready["affinity_nM"] > 0].copy()
    model_ready["affinity_log10_nM"] = model_ready["affinity_nM"].map(lambda value: math.log10(value))
    model_ready["binary_label"] = model_ready["affinity_bucket"].map({"high": 1, "low": 0})
    model_ready = model_ready.sort_values(
        by=["receptor_type", "affinity_measure_type", "affinity_nM", "epitope_sequence"],
        na_position="last",
    ).reset_index(drop=True)
    return model_ready


def build_balanced_binary_frame(
    frame: pd.DataFrame,
    group_columns: list[str],
) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()

    binary = frame.loc[frame["binary_label"].notna()].copy()
    if binary.empty:
        return binary

    if group_columns:
        binary = binary.sort_values(
            by=group_columns + ["affinity_nM", "epitope_sequence", "reference_id"],
            na_position="last",
        )
        counts = binary.groupby(group_columns + ["binary_label"]).size()
        if counts.empty:
            return binary.iloc[0:0].copy()

        target_size = int(counts.groupby(level=group_columns).min().min())
        if target_size <= 0:
            return binary.iloc[0:0].copy()

        balanced = (
            binary.groupby(group_columns + ["binary_label"], group_keys=False)
            .head(target_size)
            .reset_index(drop=True)
        )
    else:
        binary = binary.sort_values(
            by=["binary_label", "affinity_nM", "epitope_sequence", "reference_id"],
            na_position="last",
        )
        counts = binary["binary_label"].value_counts()
        if counts.empty:
            return binary.iloc[0:0].copy()

        target_size = int(counts.min())
        balanced = (
            binary.groupby(["binary_label"], group_keys=False)
            .head(target_size)
            .reset_index(drop=True)
        )
    return balanced


def build_summary(frame: pd.DataFrame, input_files: list[Path]) -> dict[str, object]:
    receptor_counts = (
        frame["receptor_type"].value_counts(dropna=False).sort_index().to_dict()
        if not frame.empty
        else {}
    )
    affinity_bucket_counts = (
        frame["affinity_bucket"].value_counts(dropna=False).sort_index().to_dict()
        if not frame.empty
        else {}
    )
    measure_counts = (
        frame["affinity_measure_type"].value_counts(dropna=False).sort_index().to_dict()
        if not frame.empty
        else {}
    )
    source_file_counts = (
        frame["source_file"].value_counts(dropna=False).sort_index().to_dict()
        if not frame.empty
        else {}
    )

    return {
        "input_file_count": len(input_files),
        "input_files": [path.name for path in input_files],
        "cleaned_record_count": int(len(frame)),
        "recommended_binary_record_count": int(frame["recommended_binary_set"].sum())
        if not frame.empty
        else 0,
        "receptor_type_counts": receptor_counts,
        "affinity_bucket_counts": affinity_bucket_counts,
        "affinity_measure_type_counts": measure_counts,
        "source_file_counts": source_file_counts,
    }


def build_strict_summary(
    relaxed_frame: pd.DataFrame,
    strict_core_frame: pd.DataFrame,
    strict_plus_ic50_like_frame: pd.DataFrame,
    input_files: list[Path],
) -> dict[str, object]:
    return {
        "input_file_count": len(input_files),
        "input_files": [path.name for path in input_files],
        "strict_selection_rules": {
            "shared_rules": [
                "retain rows that already passed the baseline cleaning pipeline",
                "require explicit receptor evidence: antibody name for Antibody rows, TCR name for TCR rows",
                "require direct binding-style assay methods only",
            ],
            "strict_core_kd_only": {
                "allowed_measure_types": ["KD"],
                "allowed_antibody_methods": sorted(STRICT_ANTIBODY_DIRECT_METHODS),
                "allowed_tcr_methods": sorted(STRICT_TCR_DIRECT_METHODS),
            },
            "strict_plus_ic50_like": {
                "allowed_measure_types": ["KD", "IC50"],
                "allowed_extra_antibody_method": IC50_LIKE_ANTIBODY_METHOD,
                "note": "IC50 rows currently come from the B-cell inhibition-by-antigen (~IC50) export because a clean TCR/T-cell IC50 route was not available in IEDB.",
            },
        },
        "relaxed_cleaned_record_count": int(len(relaxed_frame)),
        "strict_core_record_count": int(len(strict_core_frame)),
        "strict_plus_ic50_like_record_count": int(len(strict_plus_ic50_like_frame)),
        "strict_core_summary": build_summary(strict_core_frame, input_files),
        "strict_plus_ic50_like_summary": build_summary(strict_plus_ic50_like_frame, input_files),
    }


def clean_iedb_exports(
    input_dir: Path,
    output_csv: Path,
    output_summary: Path,
    strict_core_output_csv: Path | None = None,
    strict_plus_ic50_like_output_csv: Path | None = None,
    strict_output_summary: Path | None = None,
) -> None:
    input_files = list(iter_csv_files(input_dir))
    if not input_files:
        raise FileNotFoundError(f"No CSV files found in {input_dir}")

    cleaned_frames = [clean_single_export(file_path) for file_path in input_files]
    combined = pd.concat(cleaned_frames, ignore_index=True) if cleaned_frames else pd.DataFrame()
    combined = deduplicate_combined_frame(combined)
    strict_core, strict_plus_ic50_like = build_strict_subsets(combined)

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    output_summary.parent.mkdir(parents=True, exist_ok=True)
    combined.to_csv(output_csv, index=False, encoding="utf-8-sig")

    summary = build_summary(combined, input_files)
    output_summary.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    if strict_core_output_csv is not None:
        strict_core_output_csv.parent.mkdir(parents=True, exist_ok=True)
        strict_core.to_csv(strict_core_output_csv, index=False, encoding="utf-8-sig")

    if strict_plus_ic50_like_output_csv is not None:
        strict_plus_ic50_like_output_csv.parent.mkdir(parents=True, exist_ok=True)
        strict_plus_ic50_like.to_csv(
            strict_plus_ic50_like_output_csv,
            index=False,
            encoding="utf-8-sig",
        )

    if strict_output_summary is not None:
        strict_output_summary.parent.mkdir(parents=True, exist_ok=True)
        strict_output_summary.write_text(
            json.dumps(
                build_strict_summary(
                    relaxed_frame=combined,
                    strict_core_frame=strict_core,
                    strict_plus_ic50_like_frame=strict_plus_ic50_like,
                    input_files=input_files,
                ),
                ensure_ascii=False,
                indent=2,
            ),
            encoding="utf-8",
        )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Clean IEDB export CSV files and normalize affinity values to nM."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path("data/raw/iedb"),
        help="Directory containing raw IEDB CSV exports.",
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=Path("data/processed/iedb/iedb_affinity_cleaned.csv"),
        help="Path for the cleaned CSV output.",
    )
    parser.add_argument(
        "--output-summary",
        type=Path,
        default=Path("data/processed/iedb/iedb_affinity_summary.json"),
        help="Path for the JSON summary output.",
    )
    parser.add_argument(
        "--strict-core-output-csv",
        type=Path,
        default=Path("data/processed/iedb/iedb_affinity_strict_core.csv"),
        help="Path for the strict KD-only direct-binding CSV output.",
    )
    parser.add_argument(
        "--strict-plus-ic50-like-output-csv",
        type=Path,
        default=Path("data/processed/iedb/iedb_affinity_strict_plus_ic50_like.csv"),
        help="Path for the strict direct-binding CSV output including IC50-like antibody rows.",
    )
    parser.add_argument(
        "--strict-output-summary",
        type=Path,
        default=Path("data/processed/iedb/iedb_affinity_strict_summary.json"),
        help="Path for the strict-dataset JSON summary output.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    clean_iedb_exports(
        input_dir=args.input_dir,
        output_csv=args.output_csv,
        output_summary=args.output_summary,
        strict_core_output_csv=args.strict_core_output_csv,
        strict_plus_ic50_like_output_csv=args.strict_plus_ic50_like_output_csv,
        strict_output_summary=args.strict_output_summary,
    )
    print(f"Cleaned IEDB data written to: {args.output_csv}")
    print(f"Summary written to: {args.output_summary}")
    print(f"Strict core data written to: {args.strict_core_output_csv}")
    print(f"Strict-plus data written to: {args.strict_plus_ic50_like_output_csv}")
    print(f"Strict summary written to: {args.strict_output_summary}")


if __name__ == "__main__":
    main()
