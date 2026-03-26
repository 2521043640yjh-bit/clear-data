from __future__ import annotations

import json
import zipfile
from pathlib import Path

import pandas as pd

from enterprise_etl_pipeline import run_tier1_pipeline


def _write_vdjdb_zip(path: Path) -> None:
    rows = [
        {
            "cdr3.alpha": "",
            "v.alpha": "",
            "j.alpha": "",
            "cdr3.beta": "CASSAAAAEQYF",
            "v.beta": "TRBV1*01",
            "d.beta": "",
            "j.beta": "TRBJ1*01",
            "species": "HomoSapiens",
            "mhc.a": "HLA-A*02:01",
            "mhc.b": "B2M",
            "mhc.class": "MHCI",
            "antigen.epitope": "GILGFVFTL",
            "antigen.gene": "M1",
            "antigen.species": "InfluenzaA",
            "reference.id": "PMID:1001",
            "method.identification": "tetramer",
            "method.frequency": "",
            "method.singlecell": "",
            "method.sequencing": "",
            "method.verification": "",
            "meta.study.id": "",
            "meta.cell.subset": "",
            "meta.subject.cohort": "",
            "meta.subject.id": "",
            "meta.replica.id": "",
            "meta.clone.id": "",
            "meta.epitope.id": "",
            "meta.tissue": "",
            "meta.donor.MHC": "",
            "meta.donor.MHC.method": "",
            "meta.structure.id": "",
            "cdr3fix.alpha": "",
            "cdr3fix.beta": "",
            "vdjdb.score": 3,
            "TCR_hash": "",
        },
        {
            "cdr3.alpha": "",
            "v.alpha": "",
            "j.alpha": "",
            "cdr3.beta": "CASSDDDDEQYF",
            "v.beta": "TRBV2*01",
            "d.beta": "",
            "j.beta": "TRBJ2*01",
            "species": "HomoSapiens",
            "mhc.a": "HLA-A*02:01",
            "mhc.b": "B2M",
            "mhc.class": "MHCI",
            "antigen.epitope": "NLVPMVATV",
            "antigen.gene": "pp65",
            "antigen.species": "CMV",
            "reference.id": "PMID:1002",
            "method.identification": "tetramer",
            "method.frequency": "",
            "method.singlecell": "",
            "method.sequencing": "",
            "method.verification": "",
            "meta.study.id": "",
            "meta.cell.subset": "",
            "meta.subject.cohort": "",
            "meta.subject.id": "",
            "meta.replica.id": "",
            "meta.clone.id": "",
            "meta.epitope.id": "",
            "meta.tissue": "",
            "meta.donor.MHC": "",
            "meta.donor.MHC.method": "",
            "meta.structure.id": "",
            "cdr3fix.alpha": "",
            "cdr3fix.beta": "",
            "vdjdb.score": 2,
            "TCR_hash": "",
        },
        {
            "cdr3.alpha": "",
            "v.alpha": "",
            "j.alpha": "",
            "cdr3.beta": "CASSINVALID*",
            "v.beta": "TRBV3*01",
            "d.beta": "",
            "j.beta": "TRBJ2*07",
            "species": "HomoSapiens",
            "mhc.a": "HLA-A*02:01",
            "mhc.b": "B2M",
            "mhc.class": "MHCI",
            "antigen.epitope": "BADSEQ*",
            "antigen.gene": "bad",
            "antigen.species": "BadVirus",
            "reference.id": "PMID:1003",
            "method.identification": "tetramer",
            "method.frequency": "",
            "method.singlecell": "",
            "method.sequencing": "",
            "method.verification": "",
            "meta.study.id": "",
            "meta.cell.subset": "",
            "meta.subject.cohort": "",
            "meta.subject.id": "",
            "meta.replica.id": "",
            "meta.clone.id": "",
            "meta.epitope.id": "",
            "meta.tissue": "",
            "meta.donor.MHC": "",
            "meta.donor.MHC.method": "",
            "meta.structure.id": "",
            "cdr3fix.alpha": "",
            "cdr3fix.beta": "",
            "vdjdb.score": 1,
            "TCR_hash": "",
        },
    ]
    dataframe = pd.DataFrame(rows)
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("vdjdb_full.txt", dataframe.to_csv(sep="\t", index=False))


def _write_mcpas_csv(path: Path) -> None:
    rows = [
        {
            "CDR3.alpha.aa": "",
            "CDR3.beta.aa": "CASSAAAAEQYF",
            "Species": "Human",
            "Category": "Pathogens",
            "Pathology": "Influenza",
            "Pathology.Mesh.ID": "D1",
            "Additional.study.details": "",
            "Antigen.identification.method": 1,
            "Single.cell": "Yes",
            "NGS": "No",
            "Antigen.protein": "M1",
            "Protein.ID": "P11111",
            "Epitope.peptide": "GILGFVFTL",
            "Epitope.ID": 1,
            "MHC": "HLA-A*02:01",
            "Tissue": "PBMC",
            "T.Cell.Type": "CD8",
            "T.cell.characteristics": "",
            "CDR3.alpha.nt": "",
            "TRAV": "",
            "TRAJ": "",
            "TRBV": "TRBV1",
            "TRBD": "",
            "TRBJ": "TRBJ1",
            "Reconstructed.J.annotation": "",
            "CDR3.beta.nt": "",
            "Mouse.strain": "",
            "PubMed.ID": 2001,
            "Remarks": "",
        },
        {
            "CDR3.alpha.aa": "",
            "CDR3.beta.aa": "CASSCCCCEQYF",
            "Species": "Human",
            "Category": "Pathogens",
            "Pathology": "EBV",
            "Pathology.Mesh.ID": "D2",
            "Additional.study.details": "",
            "Antigen.identification.method": 1,
            "Single.cell": "Yes",
            "NGS": "No",
            "Antigen.protein": "EBNA3",
            "Protein.ID": "P22222",
            "Epitope.peptide": "GLCTLVAML",
            "Epitope.ID": 2,
            "MHC": "HLA-A*02:01",
            "Tissue": "PBMC",
            "T.Cell.Type": "CD8",
            "T.cell.characteristics": "",
            "CDR3.alpha.nt": "",
            "TRAV": "",
            "TRAJ": "",
            "TRBV": "TRBV2",
            "TRBD": "",
            "TRBJ": "TRBJ2",
            "Reconstructed.J.annotation": "",
            "CDR3.beta.nt": "",
            "Mouse.strain": "",
            "PubMed.ID": 2002,
            "Remarks": "",
        },
        {
            "CDR3.alpha.aa": "",
            "CDR3.beta.aa": "CASSMOUSEEQYF",
            "Species": "Mouse",
            "Category": "Pathogens",
            "Pathology": "LCMV",
            "Pathology.Mesh.ID": "D3",
            "Additional.study.details": "",
            "Antigen.identification.method": 1,
            "Single.cell": "Yes",
            "NGS": "No",
            "Antigen.protein": "GP",
            "Protein.ID": "P33333",
            "Epitope.peptide": "KAVYNFATC",
            "Epitope.ID": 3,
            "MHC": "H-2Db",
            "Tissue": "Spleen",
            "T.Cell.Type": "CD8",
            "T.cell.characteristics": "",
            "CDR3.alpha.nt": "",
            "TRAV": "",
            "TRAJ": "",
            "TRBV": "TRBV3",
            "TRBD": "",
            "TRBJ": "TRBJ3",
            "Reconstructed.J.annotation": "",
            "CDR3.beta.nt": "",
            "Mouse.strain": "C57BL/6",
            "PubMed.ID": 2003,
            "Remarks": "",
        },
    ]
    pd.DataFrame(rows).to_csv(path, index=False)


def test_run_tier1_pipeline_with_local_raw_files(tmp_path: Path) -> None:
    project_root = tmp_path
    vdjdb_zip = project_root / "vdjdb_test.zip"
    mcpas_csv = project_root / "mcpas_test.csv"
    _write_vdjdb_zip(vdjdb_zip)
    _write_mcpas_csv(mcpas_csv)

    summary = run_tier1_pipeline(
        project_root=project_root,
        dataset_name="tier1_test",
        vdjdb_zip_path=vdjdb_zip,
        mcpas_csv_path=mcpas_csv,
    )

    positive_csv = project_root / "data/target/processed/tier1_large_scale/tier1_test_positive_pairs.csv"
    balanced_csv = project_root / "data/target/processed/tier1_large_scale/tier1_test_unified_dataset.csv"
    labels_csv = project_root / "data/target/processed/labels/tier1_test_labels.csv"
    summary_json = project_root / "data/target/processed/metadata/tier1_test_summary.json"

    positive = pd.read_csv(positive_csv)
    balanced = pd.read_csv(balanced_csv)
    labels = pd.read_csv(labels_csv)
    summary_payload = json.loads(summary_json.read_text(encoding="utf-8"))

    assert summary["positive_pair_count"] == 3
    assert summary_payload["balanced_record_count"] == 6
    assert len(positive) == 3
    assert len(balanced) == 6
    assert labels["Label"].value_counts().to_dict() == {1: 3, 0: 3}

    duplicate_row = positive.loc[positive["Epitope_Seq"] == "GILGFVFTL"].iloc[0]
    assert duplicate_row["Source_List"] == "McPAS-TCR|VDJdb"
    assert int(duplicate_row["Source_Record_Count"]) == 2

    positive_pairs = {
        (row.Epitope_Seq, row.Receptor_Seq)
        for row in balanced.loc[balanced["Label"] == 1].itertuples()
    }
    negative_pairs = {
        (row.Epitope_Seq, row.Receptor_Seq)
        for row in balanced.loc[balanced["Label"] == 0].itertuples()
    }

    assert positive_pairs.isdisjoint(negative_pairs)
    assert set(balanced["Data_Tier"]) == {"Tier_1_Qualitative"}
    assert set(balanced["Receptor_Seq_Type"]) == {"TCR_beta_CDR3"}
