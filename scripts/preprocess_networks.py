#!/usr/bin/env python3
"""Clean the network-medicine input files for the CDiH assignment.

Reads the three teacher-provided files (PPI, disease-gene, drug-target),
applies the preprocessing required by the assignment brief, and writes
small compressed outputs to ``data/part3/network/``.

Usage:
    python scripts/preprocess_networks.py
    python scripts/preprocess_networks.py --raw-dir path/to/rawData
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = PROJECT_ROOT / "data" / "part3" / "network"

RAW_DIR_CANDIDATES = (
    PROJECT_ROOT / "0-ressources" / "rawData",
    PROJECT_ROOT / "ressources" / "rawData",
    PROJECT_ROOT / "ressources" / "slides_etc" / "Data-20261027",
)


def find_raw_dir(explicit: str | None) -> Path:
    if explicit:
        path = Path(explicit).expanduser().resolve()
        if not path.is_dir():
            raise SystemExit(f"Raw directory not found: {path}")
        return path

    for candidate in RAW_DIR_CANDIDATES:
        if candidate.is_dir():
            return candidate

    for ppi in PROJECT_ROOT.rglob("PPI.csv"):
        folder = ppi.parent
        if (folder / "disease_gene.tsv").is_file() and (
            folder / "drug_target.csv"
        ).is_file():
            return folder

    raise SystemExit(
        "Could not locate the raw files. Put PPI.csv, disease_gene.tsv and "
        "drug_target.csv in 0-ressources/rawData/ or pass --raw-dir."
    )


def strip_strings(frame: pd.DataFrame) -> pd.DataFrame:
    for column in frame.columns:
        frame[column] = frame[column].str.strip()
    return frame


def clean_disease_gene(raw_dir: Path) -> tuple[pd.DataFrame, dict]:
    frame = pd.read_csv(raw_dir / "disease_gene.tsv", sep="\t", dtype=str)
    input_rows = len(frame)
    frame = strip_strings(frame)

    frame["diseaseNameLower"] = frame["diseaseName"].str.lower()

    allowed = ~frame["diseaseType"].str.lower().isin(["group", "phenotype"])
    frame = frame[allowed].copy()

    gene_counts = frame.groupby("diseaseNameLower")["geneId"].nunique()
    kept_diseases = gene_counts[gene_counts >= 10].index
    frame = frame[frame["diseaseNameLower"].isin(kept_diseases)].copy()

    frame = frame.sort_values(
        ["diseaseNameLower", "geneSymbol", "diseaseId"], kind="stable"
    )

    ad_genes = frame.loc[frame["diseaseId"] == "C0002395", "geneId"].nunique()
    summary = {
        "input_rows": input_rows,
        "output_rows": len(frame),
        "diseases_kept": int(frame["diseaseNameLower"].nunique()),
        "alzheimer_genes": int(ad_genes),
    }
    return frame, summary


def clean_drug_target(raw_dir: Path) -> tuple[pd.DataFrame, dict]:
    frame = pd.read_csv(raw_dir / "drug_target.csv", dtype=str)
    input_rows = len(frame)
    frame = strip_strings(frame)

    frame = frame[frame["organism"].str.lower() == "humans"].copy()

    frame = frame.rename(columns={"name": "Target_Name"})
    columns = [
        "ID",
        "Name",
        "ATC",
        "State",
        "Approved",
        "Gene_Target",
        "Target_Name",
        "organism",
        "Type",
        "known_action",
    ]
    frame = frame[[column for column in columns if column in frame.columns]]
    frame = frame.drop_duplicates()
    frame = frame.sort_values(["Name", "Gene_Target"], kind="stable")

    summary = {
        "input_rows": input_rows,
        "output_rows": len(frame),
        "unique_drugs": int(frame["Name"].nunique()),
    }
    return frame, summary


def clean_ppi(raw_dir: Path) -> tuple[pd.DataFrame, dict]:
    frame = pd.read_csv(raw_dir / "PPI.csv", dtype=str)
    input_rows = len(frame)
    frame = strip_strings(frame)

    frame["GeneA_ID"] = pd.to_numeric(frame["GeneA_ID"], errors="coerce")
    frame["GeneB_ID"] = pd.to_numeric(frame["GeneB_ID"], errors="coerce")
    frame = frame.dropna(subset=["GeneA_ID", "GeneB_ID"]).copy()
    frame[["GeneA_ID", "GeneB_ID"]] = frame[["GeneA_ID", "GeneB_ID"]].astype("int64")

    self_loops = int((frame["GeneA_ID"] == frame["GeneB_ID"]).sum())
    frame = frame[frame["GeneA_ID"] != frame["GeneB_ID"]].copy()

    swap = frame["GeneA_ID"] > frame["GeneB_ID"]
    frame.loc[swap, ["GeneA_ID", "GeneB_ID"]] = frame.loc[
        swap, ["GeneB_ID", "GeneA_ID"]
    ].values
    frame.loc[swap, ["Symbol_A", "Symbol_B"]] = frame.loc[
        swap, ["Symbol_B", "Symbol_A"]
    ].values

    before_dedupe = len(frame)
    frame = frame.drop_duplicates(subset=["GeneA_ID", "GeneB_ID"]).copy()
    duplicates = before_dedupe - len(frame)

    frame = frame.sort_values(["GeneA_ID", "GeneB_ID"], kind="stable")
    frame = frame[["GeneA_ID", "GeneB_ID", "Symbol_A", "Symbol_B"]]

    summary = {
        "input_rows": input_rows,
        "output_rows": len(frame),
        "self_loops_removed": self_loops,
        "duplicate_edges_removed": duplicates,
    }
    return frame, summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw-dir",
        help="Folder containing PPI.csv, disease_gene.tsv and drug_target.csv",
    )
    args = parser.parse_args()

    raw_dir = find_raw_dir(args.raw_dir)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    disease_gene, disease_summary = clean_disease_gene(raw_dir)
    drug_target, drug_summary = clean_drug_target(raw_dir)
    ppi, ppi_summary = clean_ppi(raw_dir)

    disease_gene.to_csv(
        OUTPUT_DIR / "disease_gene_clean.tsv.gz", sep="\t", index=False
    )
    drug_target.to_csv(OUTPUT_DIR / "drug_target_human.csv.gz", index=False)
    ppi.to_csv(OUTPUT_DIR / "ppi_clean.csv.gz", index=False)

    summary = {
        "raw_dir": str(raw_dir.relative_to(PROJECT_ROOT)),
        "disease_gene": disease_summary,
        "drug_target": drug_summary,
        "ppi": ppi_summary,
    }
    (OUTPUT_DIR / "preprocessing_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    print(f"Raw data: {raw_dir}")
    print(f"Disease-gene: {disease_summary}")
    print(f"Drug-target:  {drug_summary}")
    print(f"PPI:          {ppi_summary}")
    print(f"Outputs written to {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
