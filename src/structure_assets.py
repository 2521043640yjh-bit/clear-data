from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd
import requests


DEFAULT_HEADERS = {"User-Agent": "Mozilla/5.0"}


def download_file(url: str, output_path: Path, session: requests.Session) -> str:
    if output_path.exists() and output_path.stat().st_size > 0:
        return "already_exists"

    output_path.parent.mkdir(parents=True, exist_ok=True)
    temp_path = output_path.with_suffix(output_path.suffix + ".part")
    last_error: Exception | None = None

    for verify in (True, False):
        try:
            with session.get(url, timeout=(30, 300), stream=True, verify=verify) as response:
                response.raise_for_status()
                with temp_path.open("wb") as handle:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            handle.write(chunk)
            temp_path.replace(output_path)
            return "downloaded"
        except Exception as exc:  # pragma: no cover - exercised in live runs
            last_error = exc
            if temp_path.exists():
                temp_path.unlink()

    return f"failed: {last_error}"


def build_output_path(project_root: Path, source: str, structure_id: str) -> Path:
    if source == "PDB":
        return project_root / "data/target/raw/pdb" / f"{structure_id}.cif"
    return project_root / "data/target/raw/alphafold" / f"{structure_id}.cif"


def run_downloads(mapping_csv: Path, project_root: Path, manifest_csv: Path, summary_json: Path) -> dict[str, object]:
    mapping = pd.read_csv(mapping_csv, low_memory=False)
    resolved = mapping[mapping["selected_structure_source"].isin(["PDB", "AlphaFold"])].copy()

    session = requests.Session()
    session.headers.update(DEFAULT_HEADERS)

    manifest_rows: list[dict[str, object]] = []
    for row in resolved.itertuples(index=False):
        source = row.selected_structure_source
        structure_id = row.selected_structure_id
        url = row.selected_structure_url
        if pd.isna(structure_id) or pd.isna(url):
            status = "skipped_missing_url"
            local_path = None
        else:
            local_file = build_output_path(project_root, source, str(structure_id))
            status = download_file(str(url), local_file, session)
            local_path = str(local_file)

        manifest_rows.append(
            {
                "antigen_name": row.antigen_name,
                "antigen_id": row.antigen_id,
                "normalized_accession": row.normalized_accession,
                "resolved_uniprot_accession": getattr(row, "resolved_uniprot_accession", None),
                "selected_structure_source": source,
                "selected_structure_id": structure_id,
                "selected_structure_url": url,
                "download_status": status,
                "local_path": local_path,
            }
        )

    manifest = pd.DataFrame(manifest_rows)
    manifest_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(manifest_csv, index=False, encoding="utf-8-sig")

    summary = {
        "mapping_file": mapping_csv.name,
        "resolved_count": int(len(resolved)),
        "download_status_counts": manifest["download_status"].value_counts(dropna=False).sort_index().to_dict()
        if not manifest.empty
        else {},
        "source_counts": manifest["selected_structure_source"].value_counts(dropna=False).sort_index().to_dict()
        if not manifest.empty
        else {},
    }
    summary_json.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Download resolved PDB and AlphaFold structure assets.")
    parser.add_argument(
        "--mapping-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_mapping.csv"),
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path.cwd(),
    )
    parser.add_argument(
        "--manifest-csv",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_download_manifest.csv"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/target/processed/metadata/iedb_current_human_linear_structure_download_summary.json"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = run_downloads(
        mapping_csv=args.mapping_csv,
        project_root=args.project_root,
        manifest_csv=args.manifest_csv,
        summary_json=args.summary_json,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
