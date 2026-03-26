from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from structure_assets import build_output_path


def test_build_output_path_for_pdb() -> None:
    project_root = Path("D:/tmp/project")
    path = build_output_path(project_root, "PDB", "7EAM")
    assert path == project_root / "data/target/raw/pdb/7EAM.cif"


def test_build_output_path_for_alphafold() -> None:
    project_root = Path("D:/tmp/project")
    path = build_output_path(project_root, "AlphaFold", "AF-Q27325-F1")
    assert path == project_root / "data/target/raw/alphafold/AF-Q27325-F1.cif"
