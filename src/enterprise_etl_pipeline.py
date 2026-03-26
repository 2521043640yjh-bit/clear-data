from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from iedb_affinity.clean_iedb import (
    build_strict_subsets,
    clean_single_export,
    deduplicate_combined_frame,
    iter_csv_files,
)


TARGET_DIRS = (
    "data/target/raw/iedb",
    "data/target/raw/vdjdb",
    "data/target/raw/mcpas",
    "data/target/processed/tier1_large_scale",
    "data/target/processed/tier2_high_quality",
    "data/target/processed/features",
    "data/target/processed/labels",
    "data/target/processed/metadata",
    "data/target/logs",
)

CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
DEFAULT_HEADERS = {"User-Agent": "Mozilla/5.0"}
VDJDB_LATEST_RELEASE_API = "https://api.github.com/repos/antigenomics/vdjdb-db/releases/latest"
MCPAS_DOWNLOAD_URL = "https://friedmanlab.weizmann.ac.il/McPAS-TCR.csv"


def ensure_directories(project_root: Path) -> None:
    for relative_dir in TARGET_DIRS:
        (project_root / relative_dir).mkdir(parents=True, exist_ok=True)


def add_sample_ids(frame: pd.DataFrame, dataset_name: str, variant_name: str) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()

    sample_prefix = f"{dataset_name}_{variant_name}".upper().replace("-", "_")
    enriched = frame.reset_index(drop=True).copy()
    enriched["Sample_ID"] = [
        f"{sample_prefix}_{index:06d}"
        for index in range(len(enriched))
    ]
    return enriched


def compute_label(affinity_bucket: str | None) -> int | None:
    if affinity_bucket == "high":
        return 1
    if affinity_bucket == "low":
        return 0
    return None


def assign_group_split(group_key: str) -> str:
    digest = hashlib.md5(group_key.encode("utf-8")).hexdigest()
    bucket = int(digest[:8], 16) % 10
    if bucket in {0, 1}:
        return "test"
    if bucket == 2:
        return "val"
    return "train"


def normalize_sequence(value: object) -> str | None:
    if pd.isna(value):
        return None

    sequence = "".join(str(value).strip().upper().split())
    if not sequence:
        return None

    return sequence if set(sequence) <= CANONICAL_AA else None


def parse_reference_pmid(reference_value: object) -> str | None:
    if pd.isna(reference_value):
        return None

    reference_text = str(reference_value).strip()
    if not reference_text:
        return None

    if reference_text.startswith("PMID:"):
        pmid = reference_text.split(":", 1)[1]
        return pmid or None

    if reference_text.isdigit():
        return reference_text

    return None


def get_json_with_retry(
    url: str,
    *,
    headers: dict[str, str] | None = None,
    attempts: int = 3,
    timeout: int = 30,
) -> dict[str, object]:
    final_headers = dict(DEFAULT_HEADERS)
    if headers:
        final_headers.update(headers)

    last_error: Exception | None = None
    for verify in (True, False):
        for attempt in range(1, attempts + 1):
            try:
                response = requests.get(
                    url,
                    headers=final_headers,
                    timeout=timeout,
                    verify=verify,
                )
                response.raise_for_status()
                return response.json()
            except Exception as exc:  # pragma: no cover - exercised in live runs
                last_error = exc
                if attempt < attempts:
                    time.sleep(attempt)

    raise RuntimeError(f"Failed to fetch JSON from {url}: {last_error}") from last_error


def download_file_with_retry(
    url: str,
    output_path: Path,
    *,
    headers: dict[str, str] | None = None,
    attempts: int = 3,
    timeout: tuple[int, int] = (30, 300),
) -> Path:
    if output_path.exists() and output_path.stat().st_size > 0:
        return output_path

    final_headers = dict(DEFAULT_HEADERS)
    if headers:
        final_headers.update(headers)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    temp_path = output_path.with_suffix(output_path.suffix + ".part")
    last_error: Exception | None = None

    for verify in (True, False):
        for attempt in range(1, attempts + 1):
            try:
                with requests.get(
                    url,
                    headers=final_headers,
                    timeout=timeout,
                    stream=True,
                    verify=verify,
                ) as response:
                    response.raise_for_status()
                    with temp_path.open("wb") as handle:
                        for chunk in response.iter_content(chunk_size=1024 * 1024):
                            if chunk:
                                handle.write(chunk)

                temp_path.replace(output_path)
                return output_path
            except Exception as exc:  # pragma: no cover - exercised in live runs
                last_error = exc
                if temp_path.exists():
                    temp_path.unlink()
                if attempt < attempts:
                    time.sleep(attempt)

    raise RuntimeError(f"Failed to download {url}: {last_error}") from last_error


def build_iedb_dataframe(input_dir: Path) -> tuple[pd.DataFrame, list[Path]]:
    input_files = list(iter_csv_files(input_dir))
    if not input_files:
        raise FileNotFoundError(f"No CSV files found in {input_dir}")

    cleaned_frames = [clean_single_export(file_path) for file_path in input_files]
    combined = pd.concat(cleaned_frames, ignore_index=True) if cleaned_frames else pd.DataFrame()
    combined = deduplicate_combined_frame(combined)
    return combined, input_files


def build_unified_tier2_dataset(
    frame: pd.DataFrame,
    dataset_name: str,
    variant_name: str,
    comparison_group: str,
) -> pd.DataFrame:
    dataset = add_sample_ids(frame, dataset_name=dataset_name, variant_name=variant_name)
    if dataset.empty:
        return dataset

    dataset["Receptor_Seq"] = pd.NA
    dataset["Affinity_Value"] = dataset["affinity_nM"]
    dataset["pIC50"] = dataset["Affinity_Value"].map(
        lambda value: -math.log10(value) if pd.notna(value) and value > 0 else pd.NA
    )
    dataset["Label"] = dataset["affinity_bucket"].map(compute_label)
    dataset["Data_Tier"] = "Tier_2_Quantitative"
    dataset["Source"] = "IEDB"
    dataset["Dataset_Name"] = dataset_name
    dataset["Dataset_Variant"] = variant_name
    dataset["Comparison_Group"] = comparison_group
    dataset["Epitope_Seq"] = dataset["epitope_sequence"]
    dataset["Receptor_Type"] = dataset["receptor_type"]
    dataset["Antigen_Name"] = dataset["antigen_name"]
    dataset["Antigen_ID"] = dataset["antigen_id"]
    dataset["Affinity_Measure_Type"] = dataset["affinity_measure_type"]
    dataset["Affinity_Unit"] = "nM"
    dataset["Affinity_Bucket"] = dataset["affinity_bucket"]
    dataset["Reference_ID"] = dataset["reference_id"]
    dataset["Reference_PMID"] = dataset["reference_pmid"]
    dataset["Reference_DOI"] = dataset["reference_doi"]

    ordered_columns = [
        "Sample_ID",
        "Epitope_Seq",
        "Receptor_Seq",
        "Affinity_Value",
        "pIC50",
        "Label",
        "Data_Tier",
        "Source",
        "Dataset_Name",
        "Dataset_Variant",
        "Comparison_Group",
        "Receptor_Type",
        "Antigen_Name",
        "Antigen_ID",
        "Affinity_Measure_Type",
        "Affinity_Unit",
        "Affinity_Bucket",
        "Reference_ID",
        "Reference_PMID",
        "Reference_DOI",
    ]
    return dataset[ordered_columns].copy()


def build_tier2_metadata_frame(
    frame: pd.DataFrame,
    dataset_name: str,
    variant_name: str,
    comparison_group: str,
) -> pd.DataFrame:
    metadata = add_sample_ids(frame, dataset_name=dataset_name, variant_name=variant_name)
    if metadata.empty:
        return metadata

    metadata["Dataset_Name"] = dataset_name
    metadata["Dataset_Variant"] = variant_name
    metadata["Comparison_Group"] = comparison_group
    metadata["Receptor_Seq_Status"] = "missing_allowed"
    metadata["Epitope_Type"] = "Linear peptide"
    metadata["Host_Filter"] = "Human_only_pending_regrab" if comparison_group == "baseline" else "Human_only"
    metadata["Processing_Status"] = "strict_cleaned"

    ordered_columns = [
        "Sample_ID",
        "Dataset_Name",
        "Dataset_Variant",
        "Comparison_Group",
        "Processing_Status",
        "Epitope_Type",
        "Host_Filter",
        "Receptor_Seq_Status",
        "epitope_sequence",
        "receptor_type",
        "antigen_name",
        "antigen_id",
        "affinity_measure_type",
        "affinity_relation",
        "affinity_value_raw",
        "affinity_unit_raw",
        "affinity_nM",
        "affinity_bucket",
        "assay_method",
        "assay_response_measured",
        "reference_id",
        "reference_pmid",
        "reference_doi",
        "source_file",
        "source_row_number",
    ]
    return metadata[ordered_columns].copy()


def build_labels_frame(unified_dataset: pd.DataFrame) -> pd.DataFrame:
    if unified_dataset.empty:
        return unified_dataset.copy()

    labels = unified_dataset[
        ["Sample_ID", "Label", "Affinity_Bucket", "Affinity_Measure_Type", "Receptor_Type"]
    ].copy()
    labels["Binary_Eligible"] = labels["Label"].notna()
    return labels


def build_tier2_split_frame(unified_dataset: pd.DataFrame) -> pd.DataFrame:
    if unified_dataset.empty:
        return unified_dataset.copy()

    split = unified_dataset[
        ["Sample_ID", "Antigen_ID", "Antigen_Name", "Label", "Receptor_Type"]
    ].copy()
    split["Group_Key"] = split["Antigen_ID"].fillna("").astype(str)
    missing_group_mask = split["Group_Key"].eq("")
    split.loc[missing_group_mask, "Group_Key"] = (
        split.loc[missing_group_mask, "Antigen_Name"].fillna("unknown_antigen").astype(str)
    )
    split["Set"] = split["Group_Key"].map(assign_group_split)
    return split


def build_tier2_summary(
    unified_dataset: pd.DataFrame,
    labels_frame: pd.DataFrame,
    split_frame: pd.DataFrame,
    input_files: list[Path],
    dataset_name: str,
    variant_name: str,
    comparison_group: str,
) -> dict[str, object]:
    return {
        "dataset_name": dataset_name,
        "dataset_variant": variant_name,
        "comparison_group": comparison_group,
        "input_file_count": len(input_files),
        "input_files": [path.name for path in input_files],
        "record_count": int(len(unified_dataset)),
        "binary_eligible_count": int(labels_frame["Binary_Eligible"].sum()) if not labels_frame.empty else 0,
        "label_counts": labels_frame["Label"].value_counts(dropna=False).sort_index().to_dict()
        if not labels_frame.empty
        else {},
        "affinity_bucket_counts": unified_dataset["Affinity_Bucket"].value_counts(dropna=False).sort_index().to_dict()
        if not unified_dataset.empty
        else {},
        "receptor_type_counts": unified_dataset["Receptor_Type"].value_counts(dropna=False).sort_index().to_dict()
        if not unified_dataset.empty
        else {},
        "affinity_measure_type_counts": unified_dataset["Affinity_Measure_Type"].value_counts(dropna=False).sort_index().to_dict()
        if not unified_dataset.empty
        else {},
        "set_counts": split_frame["Set"].value_counts(dropna=False).sort_index().to_dict()
        if not split_frame.empty
        else {},
    }


def write_tier2_variant_outputs(
    project_root: Path,
    unified_dataset: pd.DataFrame,
    metadata_frame: pd.DataFrame,
    labels_frame: pd.DataFrame,
    split_frame: pd.DataFrame,
    summary: dict[str, object],
    dataset_name: str,
    variant_name: str,
) -> None:
    slug = f"{dataset_name}_{variant_name}"
    processed_root = project_root / "data/target/processed"

    unified_dataset.to_csv(
        processed_root / "tier2_high_quality" / f"{slug}_unified_dataset.csv",
        index=False,
        encoding="utf-8-sig",
    )
    labels_frame.to_csv(
        processed_root / "labels" / f"{slug}_labels.csv",
        index=False,
        encoding="utf-8-sig",
    )
    metadata_frame.to_csv(
        processed_root / "metadata" / f"{slug}_metadata.csv",
        index=False,
        encoding="utf-8-sig",
    )
    split_frame.to_csv(
        processed_root / "metadata" / f"{slug}_data_split.csv",
        index=False,
        encoding="utf-8-sig",
    )
    (processed_root / "metadata" / f"{slug}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )


def run_iedb_tier2_pipeline(
    project_root: Path,
    input_dir: Path,
    dataset_name: str,
    comparison_group: str,
) -> dict[str, dict[str, object]]:
    ensure_directories(project_root)
    combined, input_files = build_iedb_dataframe(input_dir)
    strict_core, strict_plus = build_strict_subsets(combined)

    results: dict[str, dict[str, object]] = {}
    for variant_name, variant_frame in {
        "strict_core": strict_core,
        "strict_plus": strict_plus,
    }.items():
        unified_dataset = build_unified_tier2_dataset(
            variant_frame,
            dataset_name=dataset_name,
            variant_name=variant_name,
            comparison_group=comparison_group,
        )
        metadata_frame = build_tier2_metadata_frame(
            variant_frame,
            dataset_name=dataset_name,
            variant_name=variant_name,
            comparison_group=comparison_group,
        )
        labels_frame = build_labels_frame(unified_dataset)
        split_frame = build_tier2_split_frame(unified_dataset)
        summary = build_tier2_summary(
            unified_dataset=unified_dataset,
            labels_frame=labels_frame,
            split_frame=split_frame,
            input_files=input_files,
            dataset_name=dataset_name,
            variant_name=variant_name,
            comparison_group=comparison_group,
        )
        write_tier2_variant_outputs(
            project_root=project_root,
            unified_dataset=unified_dataset,
            metadata_frame=metadata_frame,
            labels_frame=labels_frame,
            split_frame=split_frame,
            summary=summary,
            dataset_name=dataset_name,
            variant_name=variant_name,
        )
        results[variant_name] = summary

    return results


def prepare_vdjdb_raw_data(project_root: Path) -> tuple[Path, dict[str, object]]:
    raw_dir = project_root / "data/target/raw/vdjdb"
    raw_dir.mkdir(parents=True, exist_ok=True)

    release_payload = get_json_with_retry(
        VDJDB_LATEST_RELEASE_API,
        headers={"Accept": "application/vnd.github+json"},
    )
    assets = release_payload.get("assets") or []
    if not assets:
        raise RuntimeError("VDJdb latest release does not contain downloadable assets.")

    asset = assets[0]
    asset_name = str(asset.get("name") or "vdjdb_latest.zip")
    asset_url = str(asset.get("browser_download_url") or "")
    if not asset_url:
        raise RuntimeError("VDJdb latest release asset is missing browser_download_url.")

    zip_path = raw_dir / asset_name
    download_file_with_retry(asset_url, zip_path)

    release_summary = {
        "tag_name": release_payload.get("tag_name"),
        "release_name": release_payload.get("name"),
        "published_at": release_payload.get("published_at"),
        "html_url": release_payload.get("html_url"),
        "asset_name": asset_name,
        "asset_url": asset_url,
        "asset_size": asset.get("size"),
    }
    (raw_dir / "latest_release.json").write_text(
        json.dumps(release_summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    (raw_dir / "source.md").write_text(
        "\n".join(
            [
                "# VDJdb Raw Source",
                "",
                f"- Release tag: `{release_summary['tag_name']}`",
                f"- Release page: {release_summary['html_url']}",
                f"- Asset: `{asset_name}`",
                f"- Asset URL: {asset_url}",
            ]
        ),
        encoding="utf-8",
    )

    return zip_path, release_summary


def prepare_mcpas_raw_data(project_root: Path) -> tuple[Path, dict[str, object]]:
    raw_dir = project_root / "data/target/raw/mcpas"
    raw_dir.mkdir(parents=True, exist_ok=True)

    csv_path = raw_dir / "McPAS-TCR.csv"
    download_file_with_retry(MCPAS_DOWNLOAD_URL, csv_path)

    source_summary = {
        "download_url": MCPAS_DOWNLOAD_URL,
        "file_name": csv_path.name,
    }
    (raw_dir / "source.json").write_text(
        json.dumps(source_summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    (raw_dir / "source.md").write_text(
        "\n".join(
            [
                "# McPAS-TCR Raw Source",
                "",
                f"- Download URL: {MCPAS_DOWNLOAD_URL}",
                f"- File: `{csv_path.name}`",
            ]
        ),
        encoding="utf-8",
    )

    return csv_path, source_summary


def load_vdjdb_positive_pairs(vdjdb_zip_path: Path) -> tuple[pd.DataFrame, dict[str, int]]:
    with zipfile.ZipFile(vdjdb_zip_path) as archive:
        with archive.open("vdjdb_full.txt") as handle:
            raw = pd.read_csv(handle, sep="\t", low_memory=False)

    cleaned = pd.DataFrame(
        {
            "Epitope_Seq": raw["antigen.epitope"].map(normalize_sequence),
            "Receptor_Seq": raw["cdr3.beta"].map(normalize_sequence),
            "Receptor_Type": "TCR",
            "Receptor_Seq_Type": "TCR_beta_CDR3",
            "Antigen_Name": raw["antigen.gene"],
            "Antigen_ID": pd.NA,
            "Antigen_Species": raw["antigen.species"],
            "Host_Species": raw["species"],
            "Reference_ID": raw["reference.id"],
            "Reference_PMID": raw["reference.id"].map(parse_reference_pmid),
            "MHC_A": raw["mhc.a"],
            "MHC_B": raw["mhc.b"],
            "MHC_Class": raw["mhc.class"],
            "Source_Quality_Score": pd.to_numeric(raw["vdjdb.score"], errors="coerce"),
            "Source": "VDJdb",
            "Source_File": "vdjdb_full.txt",
            "Source_Row_Number": raw.index + 2,
        }
    )

    keep_mask = (
        cleaned["Host_Species"].eq("HomoSapiens")
        & cleaned["Epitope_Seq"].notna()
        & cleaned["Receptor_Seq"].notna()
    )
    kept = cleaned.loc[keep_mask].reset_index(drop=True)

    stats = {
        "raw_record_count": int(len(raw)),
        "human_valid_record_count": int(len(kept)),
    }
    return kept, stats


def load_mcpas_positive_pairs(mcpas_csv_path: Path) -> tuple[pd.DataFrame, dict[str, int]]:
    raw = pd.read_csv(mcpas_csv_path, low_memory=False)

    cleaned = pd.DataFrame(
        {
            "Epitope_Seq": raw["Epitope.peptide"].map(normalize_sequence),
            "Receptor_Seq": raw["CDR3.beta.aa"].map(normalize_sequence),
            "Receptor_Type": "TCR",
            "Receptor_Seq_Type": "TCR_beta_CDR3",
            "Antigen_Name": raw["Antigen.protein"],
            "Antigen_ID": raw["Protein.ID"],
            "Antigen_Species": raw["Category"],
            "Host_Species": raw["Species"],
            "Reference_ID": raw["PubMed.ID"].map(lambda value: f"PMID:{int(value)}" if pd.notna(value) else pd.NA),
            "Reference_PMID": raw["PubMed.ID"].map(lambda value: str(int(value)) if pd.notna(value) else pd.NA),
            "MHC_A": raw["MHC"],
            "MHC_B": pd.NA,
            "MHC_Class": pd.NA,
            "Source_Quality_Score": pd.NA,
            "Source": "McPAS-TCR",
            "Source_File": mcpas_csv_path.name,
            "Source_Row_Number": raw.index + 2,
        }
    )

    keep_mask = (
        cleaned["Host_Species"].eq("Human")
        & cleaned["Epitope_Seq"].notna()
        & cleaned["Receptor_Seq"].notna()
    )
    kept = cleaned.loc[keep_mask].reset_index(drop=True)

    stats = {
        "raw_record_count": int(len(raw)),
        "human_valid_record_count": int(len(kept)),
    }
    return kept, stats


def deduplicate_tier1_positive_pairs(positive_frame: pd.DataFrame) -> pd.DataFrame:
    if positive_frame.empty:
        return positive_frame.copy()

    working = positive_frame.copy()
    working["Source_Priority"] = working["Source"].map({"VDJdb": 0, "McPAS-TCR": 1}).fillna(99)
    working["Source_Quality_Sort"] = pd.to_numeric(
        working["Source_Quality_Score"],
        errors="coerce",
    ).fillna(-1)
    working = working.sort_values(
        by=["Source_Priority", "Source_Quality_Sort", "Source_Row_Number"],
        ascending=[True, False, True],
        kind="stable",
    )

    group_columns = ["Epitope_Seq", "Receptor_Seq"]
    deduplicated = working.drop_duplicates(subset=group_columns, keep="first").copy()
    source_stats = (
        working.groupby(group_columns, dropna=False)
        .agg(
            Source_List=("Source", lambda values: "|".join(sorted({str(value) for value in values if pd.notna(value)}))),
            Source_Record_Count=("Source", "size"),
        )
        .reset_index()
    )

    deduplicated = deduplicated.merge(source_stats, on=group_columns, how="left")
    return deduplicated.drop(columns=["Source_Priority", "Source_Quality_Sort"])


def build_negative_receptor_assignments(
    positive_pairs: pd.DataFrame,
    *,
    random_seed: int = 42,
    max_random_attempts: int = 128,
) -> list[str]:
    if len(positive_pairs) < 2:
        raise ValueError("Need at least two positive Tier 1 pairs to generate mismatched negatives.")

    epitopes = positive_pairs["Epitope_Seq"].tolist()
    receptors = positive_pairs["Receptor_Seq"].tolist()
    positive_by_epitope: dict[str, set[str]] = {}
    for epitope, receptor in zip(epitopes, receptors):
        positive_by_epitope.setdefault(epitope, set()).add(receptor)

    unique_receptors = np.asarray(sorted(set(receptors)), dtype=object)
    if len(unique_receptors) < 2:
        raise RuntimeError("Tier 1 negative sampling requires at least two unique receptors.")

    rng = np.random.default_rng(random_seed)
    used_negative_pairs: set[tuple[str, str]] = set()
    assignments: list[str] = []

    for epitope, original_receptor in zip(epitopes, receptors):
        blocked_receptors = positive_by_epitope[epitope]
        chosen: str | None = None

        for _ in range(max_random_attempts):
            candidate = str(unique_receptors[rng.integers(len(unique_receptors))])
            if candidate == original_receptor:
                continue
            if candidate in blocked_receptors:
                continue
            if (epitope, candidate) in used_negative_pairs:
                continue
            chosen = candidate
            break

        if chosen is None:
            available_unique = [
                str(candidate)
                for candidate in unique_receptors
                if candidate != original_receptor
                and candidate not in blocked_receptors
                and (epitope, str(candidate)) not in used_negative_pairs
            ]
            if available_unique:
                chosen = str(rng.choice(available_unique))
            else:
                reusable_candidates = [
                    str(candidate)
                    for candidate in unique_receptors
                    if candidate != original_receptor and candidate not in blocked_receptors
                ]
                if not reusable_candidates:
                    raise RuntimeError("Unable to construct collision-free Tier 1 mismatched negatives.")
                chosen = str(rng.choice(reusable_candidates))

        assignments.append(chosen)
        used_negative_pairs.add((epitope, chosen))

    return assignments


def build_tier1_positive_only_dataset(positive_frame: pd.DataFrame, dataset_name: str) -> pd.DataFrame:
    dataset = add_sample_ids(
        positive_frame,
        dataset_name=dataset_name,
        variant_name="positive_pairs",
    )
    if dataset.empty:
        return dataset

    dataset["Affinity_Value"] = pd.NA
    dataset["pIC50"] = pd.NA
    dataset["Label"] = 1
    dataset["Data_Tier"] = "Tier_1_Qualitative"
    dataset["Dataset_Name"] = dataset_name
    dataset["Dataset_Variant"] = "positive_pairs"
    dataset["Comparison_Group"] = "current"
    dataset["Negative_Sampling_Method"] = pd.NA

    ordered_columns = [
        "Sample_ID",
        "Epitope_Seq",
        "Receptor_Seq",
        "Affinity_Value",
        "pIC50",
        "Label",
        "Data_Tier",
        "Source",
        "Dataset_Name",
        "Dataset_Variant",
        "Comparison_Group",
        "Receptor_Type",
        "Receptor_Seq_Type",
        "Antigen_Name",
        "Antigen_ID",
        "Antigen_Species",
        "Host_Species",
        "Reference_ID",
        "Reference_PMID",
        "MHC_A",
        "MHC_B",
        "MHC_Class",
        "Source_Quality_Score",
        "Source_List",
        "Source_Record_Count",
        "Negative_Sampling_Method",
    ]
    return dataset[ordered_columns].copy()


def build_tier1_balanced_dataset(positive_frame: pd.DataFrame, dataset_name: str) -> pd.DataFrame:
    if positive_frame.empty:
        return positive_frame.copy()

    positive_dataset = positive_frame.copy()
    positive_dataset["Affinity_Value"] = pd.NA
    positive_dataset["pIC50"] = pd.NA
    positive_dataset["Label"] = 1
    positive_dataset["Data_Tier"] = "Tier_1_Qualitative"
    positive_dataset["Dataset_Name"] = dataset_name
    positive_dataset["Dataset_Variant"] = "balanced_binary"
    positive_dataset["Comparison_Group"] = "current"
    positive_dataset["Negative_Sampling_Method"] = pd.NA

    negative_dataset = positive_dataset.copy()
    negative_dataset["Receptor_Seq"] = build_negative_receptor_assignments(positive_frame)
    negative_dataset["Label"] = 0
    negative_dataset["Source"] = "Synthetic_Mismatch"
    negative_dataset["Reference_ID"] = pd.NA
    negative_dataset["Reference_PMID"] = pd.NA
    negative_dataset["Source_Quality_Score"] = pd.NA
    negative_dataset["Negative_Sampling_Method"] = "random_receptor_mismatch"

    balanced_dataset = pd.concat(
        [positive_dataset, negative_dataset],
        ignore_index=True,
    )
    balanced_dataset = balanced_dataset.sample(frac=1.0, random_state=42).reset_index(drop=True)
    balanced_dataset = add_sample_ids(
        balanced_dataset,
        dataset_name=dataset_name,
        variant_name="balanced_binary",
    )

    ordered_columns = [
        "Sample_ID",
        "Epitope_Seq",
        "Receptor_Seq",
        "Affinity_Value",
        "pIC50",
        "Label",
        "Data_Tier",
        "Source",
        "Dataset_Name",
        "Dataset_Variant",
        "Comparison_Group",
        "Receptor_Type",
        "Receptor_Seq_Type",
        "Antigen_Name",
        "Antigen_ID",
        "Antigen_Species",
        "Host_Species",
        "Reference_ID",
        "Reference_PMID",
        "MHC_A",
        "MHC_B",
        "MHC_Class",
        "Source_Quality_Score",
        "Source_List",
        "Source_Record_Count",
        "Negative_Sampling_Method",
    ]
    return balanced_dataset[ordered_columns].copy()


def build_tier1_metadata_frame(unified_dataset: pd.DataFrame) -> pd.DataFrame:
    if unified_dataset.empty:
        return unified_dataset.copy()

    metadata = unified_dataset.copy()
    metadata["Binary_Eligible"] = True
    return metadata


def build_tier1_labels_frame(unified_dataset: pd.DataFrame) -> pd.DataFrame:
    if unified_dataset.empty:
        return unified_dataset.copy()

    labels = unified_dataset[["Sample_ID", "Label", "Source", "Negative_Sampling_Method"]].copy()
    labels["Binary_Eligible"] = True
    return labels


def build_tier1_split_frame(unified_dataset: pd.DataFrame) -> pd.DataFrame:
    if unified_dataset.empty:
        return unified_dataset.copy()

    split = unified_dataset[
        ["Sample_ID", "Antigen_Name", "Antigen_ID", "Antigen_Species", "Label", "Source"]
    ].copy()
    split["Group_Key"] = split["Antigen_ID"].fillna("").astype(str)
    missing_group_mask = split["Group_Key"].eq("")
    split.loc[missing_group_mask, "Group_Key"] = (
        split.loc[missing_group_mask, "Antigen_Name"].fillna("unknown_antigen").astype(str)
        + "|"
        + split.loc[missing_group_mask, "Antigen_Species"].fillna("unknown_species").astype(str)
    )
    split["Set"] = split["Group_Key"].map(assign_group_split)
    return split


def build_tier1_summary(
    positive_frame: pd.DataFrame,
    positive_only_dataset: pd.DataFrame,
    balanced_dataset: pd.DataFrame,
    split_frame: pd.DataFrame,
    raw_stats: dict[str, dict[str, int]],
    vdjdb_release: dict[str, object] | None,
) -> dict[str, object]:
    positive_source_counts = positive_frame["Source"].value_counts(dropna=False).sort_index().to_dict()
    balanced_label_counts = balanced_dataset["Label"].value_counts(dropna=False).sort_index().to_dict()

    return {
        "dataset_name": str(positive_only_dataset["Dataset_Name"].iloc[0]) if not positive_only_dataset.empty else None,
        "dataset_variant": "balanced_binary",
        "comparison_group": "current",
        "raw_source_stats": raw_stats,
        "vdjdb_release": vdjdb_release or {},
        "positive_pair_count": int(len(positive_frame)),
        "positive_source_counts": positive_source_counts,
        "balanced_record_count": int(len(balanced_dataset)),
        "balanced_label_counts": balanced_label_counts,
        "receptor_seq_type_counts": balanced_dataset["Receptor_Seq_Type"].value_counts(dropna=False).sort_index().to_dict()
        if not balanced_dataset.empty
        else {},
        "set_counts": split_frame["Set"].value_counts(dropna=False).sort_index().to_dict()
        if not split_frame.empty
        else {},
    }


def write_tier1_outputs(
    project_root: Path,
    dataset_name: str,
    positive_only_dataset: pd.DataFrame,
    balanced_dataset: pd.DataFrame,
    metadata_frame: pd.DataFrame,
    labels_frame: pd.DataFrame,
    split_frame: pd.DataFrame,
    summary: dict[str, object],
) -> None:
    processed_root = project_root / "data/target/processed"

    positive_only_dataset.to_csv(
        processed_root / "tier1_large_scale" / f"{dataset_name}_positive_pairs.csv",
        index=False,
        encoding="utf-8-sig",
    )
    balanced_dataset.to_csv(
        processed_root / "tier1_large_scale" / f"{dataset_name}_unified_dataset.csv",
        index=False,
        encoding="utf-8-sig",
    )
    labels_frame.to_csv(
        processed_root / "labels" / f"{dataset_name}_labels.csv",
        index=False,
        encoding="utf-8-sig",
    )
    metadata_frame.to_csv(
        processed_root / "metadata" / f"{dataset_name}_metadata.csv",
        index=False,
        encoding="utf-8-sig",
    )
    split_frame.to_csv(
        processed_root / "metadata" / f"{dataset_name}_data_split.csv",
        index=False,
        encoding="utf-8-sig",
    )
    (processed_root / "metadata" / f"{dataset_name}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )


def run_tier1_pipeline(
    project_root: Path,
    dataset_name: str = "tier1_human_tcr_large_scale",
    vdjdb_zip_path: Path | None = None,
    mcpas_csv_path: Path | None = None,
) -> dict[str, object]:
    ensure_directories(project_root)

    vdjdb_release: dict[str, object] | None = None
    if vdjdb_zip_path is None:
        vdjdb_zip_path, vdjdb_release = prepare_vdjdb_raw_data(project_root)
    if mcpas_csv_path is None:
        mcpas_csv_path, _ = prepare_mcpas_raw_data(project_root)

    vdjdb_frame, vdjdb_stats = load_vdjdb_positive_pairs(vdjdb_zip_path)
    mcpas_frame, mcpas_stats = load_mcpas_positive_pairs(mcpas_csv_path)

    combined_positive = pd.concat([vdjdb_frame, mcpas_frame], ignore_index=True)
    deduplicated_positive = deduplicate_tier1_positive_pairs(combined_positive)

    positive_only_dataset = build_tier1_positive_only_dataset(
        deduplicated_positive,
        dataset_name=dataset_name,
    )
    balanced_dataset = build_tier1_balanced_dataset(
        deduplicated_positive,
        dataset_name=dataset_name,
    )
    metadata_frame = build_tier1_metadata_frame(balanced_dataset)
    labels_frame = build_tier1_labels_frame(balanced_dataset)
    split_frame = build_tier1_split_frame(balanced_dataset)
    summary = build_tier1_summary(
        positive_frame=deduplicated_positive,
        positive_only_dataset=positive_only_dataset,
        balanced_dataset=balanced_dataset,
        split_frame=split_frame,
        raw_stats={
            "VDJdb": vdjdb_stats,
            "McPAS-TCR": mcpas_stats,
        },
        vdjdb_release=vdjdb_release,
    )
    write_tier1_outputs(
        project_root=project_root,
        dataset_name=dataset_name,
        positive_only_dataset=positive_only_dataset,
        balanced_dataset=balanced_dataset,
        metadata_frame=metadata_frame,
        labels_frame=labels_frame,
        split_frame=split_frame,
        summary=summary,
    )

    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run the enterprise ETL pipeline for Tier 1 and Tier 2 data.")
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path.cwd(),
        help="Project root directory.",
    )
    parser.add_argument(
        "--iedb-input-dir",
        type=Path,
        default=Path("data/raw/iedb"),
        help="Directory containing raw IEDB CSV exports.",
    )
    parser.add_argument(
        "--dataset-name",
        type=str,
        default="iedb_baseline_all_species",
        help="Tier 2 dataset name used in output filenames and sample IDs.",
    )
    parser.add_argument(
        "--comparison-group",
        type=str,
        default="baseline",
        help="Tier 2 comparison group label such as baseline or current.",
    )
    parser.add_argument(
        "--run-tier1",
        action="store_true",
        help="Run the Tier 1 human TCR large-scale pipeline.",
    )
    parser.add_argument(
        "--run-tier2",
        action="store_true",
        help="Run the Tier 2 IEDB quantitative pipeline.",
    )
    parser.add_argument(
        "--tier1-dataset-name",
        type=str,
        default="tier1_human_tcr_large_scale",
        help="Tier 1 dataset name used in output filenames and sample IDs.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    project_root = args.project_root

    results: dict[str, object] = {}
    run_tier1 = args.run_tier1
    run_tier2 = args.run_tier2 or not args.run_tier1

    if run_tier1:
        results["tier1"] = run_tier1_pipeline(
            project_root=project_root,
            dataset_name=args.tier1_dataset_name,
        )

    if run_tier2:
        input_dir = args.iedb_input_dir
        if not input_dir.is_absolute():
            input_dir = project_root / input_dir

        results["tier2"] = run_iedb_tier2_pipeline(
            project_root=project_root,
            input_dir=input_dir,
            dataset_name=args.dataset_name,
            comparison_group=args.comparison_group,
        )

    print(json.dumps(results, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
