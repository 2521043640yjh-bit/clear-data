from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import pandas as pd


KYTE_DOOLITTLE = {
    "A": 1.8,
    "C": 2.5,
    "D": -3.5,
    "E": -3.5,
    "F": 2.8,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "K": -3.9,
    "L": 3.8,
    "M": 1.9,
    "N": -3.5,
    "P": -1.6,
    "Q": -3.5,
    "R": -4.5,
    "S": -0.8,
    "T": -0.7,
    "V": 4.2,
    "W": -0.9,
    "Y": -1.3,
}


PLACEHOLDER_COLUMNS = [
    "feature_surface_curvature_mean",
    "feature_surface_curvature_gaussian",
    "feature_surface_curvature_multiscale_0_5A",
    "feature_surface_curvature_multiscale_1_0A",
    "feature_surface_curvature_multiscale_1_5A",
    "feature_electrostatic_potential_mean",
    "feature_shape_complementarity",
    "feature_hbond_count",
    "feature_hydrophobic_match_count",
    "feature_delta_sasa",
    "feature_interface_network_density",
    "feature_interface_network_centrality",
    "feature_evolutionary_conservation",
]


def compute_epitope_hydrophobicity(sequence: str | float | None) -> float | None:
    if sequence is None or (isinstance(sequence, float) and math.isnan(sequence)):
        return None
    seq = str(sequence).strip().upper()
    values = [KYTE_DOOLITTLE[aa] for aa in seq if aa in KYTE_DOOLITTLE]
    if not values:
        return None
    return float(sum(values) / len(values))


def compute_pic50_from_nm(value_nm: float | int | str | None) -> float | None:
    try:
        value = float(value_nm)
    except (TypeError, ValueError):
        return None
    if value <= 0:
        return None
    return float(9.0 - math.log10(value))


def build_v1_delivery_package(
    structure_ready_csv: Path,
    sample_feature_csv: Path,
    split_csv: Path,
    epitope_mapping_csv: Path,
    complex_candidate_csv: Path,
    output_features_csv: Path,
    output_labels_csv: Path,
    output_metadata_csv: Path,
    output_split_csv: Path,
    output_summary_json: Path,
) -> dict[str, object]:
    structure_ready = pd.read_csv(structure_ready_csv, low_memory=False)
    sample_features = pd.read_csv(sample_feature_csv, low_memory=False)
    split = pd.read_csv(split_csv, low_memory=False)
    epitope_mapping = pd.read_csv(epitope_mapping_csv, low_memory=False)
    complex_candidates = pd.read_csv(complex_candidate_csv, low_memory=False)

    feature_only_columns = [
        "Sample_ID",
        "declared_sequence_length",
        "residue_coverage",
        "residue_coverage_capped",
        "pdb_resolution_high",
        "alphafold_global_confidence",
        "estimated_mean_plddt",
        "atom_count",
        "heavy_atom_count",
        "hydrogen_atom_count",
        "hetero_atom_count",
        "model_count",
        "unique_chain_count",
        "modeled_residue_count",
        "modeled_residue_position_count",
        "mean_occupancy",
        "mean_b_iso_or_equiv",
        "std_b_iso_or_equiv",
        "centroid_x",
        "centroid_y",
        "centroid_z",
        "span_x",
        "span_y",
        "span_z",
        "bbox_volume",
        "radius_of_gyration",
        "chain_residue_count_mean",
        "chain_residue_count_min",
        "chain_residue_count_max",
        "mean_atoms_per_residue",
    ]
    available_feature_columns = [col for col in feature_only_columns if col in sample_features.columns]
    feature_frame = sample_features[available_feature_columns].copy()

    df = structure_ready.merge(feature_frame, on="Sample_ID", how="left")
    df = df.merge(split[["Sample_ID", "Set"]], on="Sample_ID", how="left")
    df = df.merge(
        epitope_mapping[
            [
                "Sample_ID",
                "sequence_accession",
                "antigen_sequence_length",
                "epitope_match_status",
                "epitope_match_count",
                "epitope_match_start",
                "epitope_match_end",
            ]
        ],
        on="Sample_ID",
        how="left",
    )
    df = df.merge(
        complex_candidates[
            [
                "Sample_ID",
                "complex_candidate_flag",
                "complex_candidate_reason",
                "complex_receptor_entity_count",
                "complex_receptor_entity_ids",
                "complex_has_antibody_entity",
                "complex_has_tcr_entity",
                "complex_has_mhc_entity",
                "complex_has_beta2m_entity",
                "complex_has_peptide_entity",
                "complex_min_heavy_atom_distance",
            ]
        ],
        on="Sample_ID",
        how="left",
    )

    df = df[df["affinity_bucket"].isin(["high", "low"])].copy()
    df["Label"] = df["affinity_bucket"].map({"high": 1, "low": 0}).astype(int)
    df["feature_affinity_pIC50"] = df["affinity_nM"].map(compute_pic50_from_nm)
    df["feature_epitope_length"] = df["epitope_sequence"].astype(str).str.len()
    df["feature_epitope_hydrophobicity_mean"] = df["epitope_sequence"].map(compute_epitope_hydrophobicity)
    df["feature_structure_available"] = df["structure_available"].fillna(False).astype(int)
    df["feature_is_pdb"] = (df["structure_selected_source"] == "PDB").astype(int)
    df["feature_is_alphafold"] = (df["structure_selected_source"] == "AlphaFold").astype(int)
    df["feature_epitope_unique_match"] = (df["epitope_match_status"] == "unique_match").astype(int)
    df["feature_epitope_match_count"] = pd.to_numeric(df["epitope_match_count"], errors="coerce")
    df["feature_epitope_start"] = pd.to_numeric(df["epitope_match_start"], errors="coerce")
    df["feature_epitope_end"] = pd.to_numeric(df["epitope_match_end"], errors="coerce")
    df["feature_complex_candidate"] = df["complex_candidate_flag"].eq(True).astype(int)
    df["feature_complex_receptor_entity_count"] = pd.to_numeric(df["complex_receptor_entity_count"], errors="coerce")
    df["feature_complex_min_heavy_atom_distance"] = pd.to_numeric(df["complex_min_heavy_atom_distance"], errors="coerce")

    for placeholder in PLACEHOLDER_COLUMNS:
        df[placeholder] = pd.NA

    feature_columns = [
        "Sample_ID",
        "feature_epitope_length",
        "feature_epitope_hydrophobicity_mean",
        "feature_affinity_pIC50",
        "feature_structure_available",
        "feature_is_pdb",
        "feature_is_alphafold",
        "feature_epitope_unique_match",
        "feature_epitope_match_count",
        "feature_epitope_start",
        "feature_epitope_end",
        "feature_complex_candidate",
        "feature_complex_receptor_entity_count",
        "feature_complex_min_heavy_atom_distance",
        "declared_sequence_length",
        "residue_coverage",
        "residue_coverage_capped",
        "pdb_resolution_high",
        "alphafold_global_confidence",
        "estimated_mean_plddt",
        "atom_count",
        "heavy_atom_count",
        "hydrogen_atom_count",
        "hetero_atom_count",
        "model_count",
        "unique_chain_count",
        "modeled_residue_count",
        "modeled_residue_position_count",
        "mean_occupancy",
        "mean_b_iso_or_equiv",
        "std_b_iso_or_equiv",
        "centroid_x",
        "centroid_y",
        "centroid_z",
        "span_x",
        "span_y",
        "span_z",
        "bbox_volume",
        "radius_of_gyration",
        "chain_residue_count_mean",
        "chain_residue_count_min",
        "chain_residue_count_max",
        "mean_atoms_per_residue",
        *PLACEHOLDER_COLUMNS,
    ]
    all_features = df[feature_columns].sort_values("Sample_ID").reset_index(drop=True)

    metadata_columns = [
        "Sample_ID",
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
        "Label",
        "sequence_accession",
        "antigen_sequence_length",
        "epitope_match_status",
        "epitope_match_count",
        "epitope_match_start",
        "epitope_match_end",
        "assay_method",
        "assay_response_measured",
        "reference_id",
        "reference_pmid",
        "reference_doi",
        "structure_selected_source",
        "structure_selected_id",
        "structure_available",
        "structure_mapping_status",
        "structure_local_path",
        "complex_candidate_flag",
        "complex_candidate_reason",
        "complex_receptor_entity_count",
        "complex_receptor_entity_ids",
        "complex_has_antibody_entity",
        "complex_has_tcr_entity",
        "complex_has_mhc_entity",
        "complex_has_beta2m_entity",
        "complex_has_peptide_entity",
        "complex_min_heavy_atom_distance",
        "pdb_best_entry_id",
        "pdb_best_entity_id",
        "pdb_best_title",
        "pdb_best_method",
        "pdb_best_resolution",
        "alphafold_entry_id",
        "alphafold_global_metric_value",
    ]
    available_metadata_columns = [col for col in metadata_columns if col in df.columns]
    metadata = df[available_metadata_columns].sort_values("Sample_ID").reset_index(drop=True)

    data_split = (
        df[["Sample_ID", "Set"]]
        .rename(columns={"Set": "set"})
        .sort_values("Sample_ID")
        .reset_index(drop=True)
    )

    labels = df[["Sample_ID", "Label"]].sort_values("Sample_ID").reset_index(drop=True)

    output_features_csv.parent.mkdir(parents=True, exist_ok=True)
    output_labels_csv.parent.mkdir(parents=True, exist_ok=True)
    output_metadata_csv.parent.mkdir(parents=True, exist_ok=True)
    output_split_csv.parent.mkdir(parents=True, exist_ok=True)
    output_summary_json.parent.mkdir(parents=True, exist_ok=True)

    all_features.to_csv(output_features_csv, index=False, encoding="utf-8-sig")
    labels["Label"].to_csv(output_labels_csv, index=False, header=False, encoding="utf-8-sig")
    metadata.to_csv(output_metadata_csv, index=False, encoding="utf-8-sig")
    data_split.to_csv(output_split_csv, index=False, encoding="utf-8-sig")

    summary = {
        "input_structure_ready_file": structure_ready_csv.name,
        "input_sample_feature_file": sample_feature_csv.name,
        "input_epitope_mapping_file": epitope_mapping_csv.name,
        "input_complex_candidate_file": complex_candidate_csv.name,
        "row_count": int(len(df)),
        "label_counts": labels["Label"].value_counts(dropna=False).sort_index().to_dict(),
        "set_counts": data_split["set"].value_counts(dropna=False).sort_index().to_dict(),
        "receptor_type_counts": df["receptor_type"].value_counts(dropna=False).sort_index().to_dict(),
        "structure_available_count": int(df["structure_available"].fillna(False).sum()),
        "epitope_unique_match_count": int((df["epitope_match_status"] == "unique_match").sum()),
        "complex_candidate_count": int(df["complex_candidate_flag"].eq(True).sum()),
        "structure_source_counts": df["structure_selected_source"].value_counts(dropna=False).sort_index().to_dict(),
        "feature_null_fraction": all_features.isna().mean().sort_values(ascending=False).head(15).to_dict(),
        "placeholder_feature_count": len(PLACEHOLDER_COLUMNS),
    }
    output_summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build V1 delivery package from current project outputs.")
    parser.add_argument(
        "--structure-ready-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_ready_metadata.csv"),
    )
    parser.add_argument(
        "--sample-feature-csv",
        type=Path,
        default=Path("data/target/processed/features/iedb_current_human_linear_sample_with_basic_structure_features.csv"),
    )
    parser.add_argument(
        "--split-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_strict_core_data_split.csv"),
    )
    parser.add_argument(
        "--epitope-mapping-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_epitope_antigen_mapping.csv"),
    )
    parser.add_argument(
        "--complex-candidate-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_complex_candidates.csv"),
    )
    parser.add_argument(
        "--output-features-csv",
        type=Path,
        default=Path("data/target/processed/features/all_features.csv"),
    )
    parser.add_argument(
        "--output-labels-csv",
        type=Path,
        default=Path("data/target/processed/labels/all_labels.csv"),
    )
    parser.add_argument(
        "--output-metadata-csv",
        type=Path,
        default=Path("data/target/processed/metadata/metadata.csv"),
    )
    parser.add_argument(
        "--output-split-csv",
        type=Path,
        default=Path("data/target/processed/metadata/data_split.csv"),
    )
    parser.add_argument(
        "--output-summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/v1_delivery_package_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_v1_delivery_package(
        structure_ready_csv=args.structure_ready_csv,
        sample_feature_csv=args.sample_feature_csv,
        split_csv=args.split_csv,
        epitope_mapping_csv=args.epitope_mapping_csv,
        complex_candidate_csv=args.complex_candidate_csv,
        output_features_csv=args.output_features_csv,
        output_labels_csv=args.output_labels_csv,
        output_metadata_csv=args.output_metadata_csv,
        output_split_csv=args.output_split_csv,
        output_summary_json=args.output_summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
