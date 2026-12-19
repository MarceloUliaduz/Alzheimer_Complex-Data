#!/usr/bin/env python3
"""Part 2.1 - build the Alzheimer's disease gene list and fetch one gene FASTA.

Reads the cleaned disease-gene table, keeps the Alzheimer's disease rows
(UMLS CUI C0002395), and downloads the RefSeq mRNA FASTA of APP from NCBI.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import requests

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CLEAN_DISEASE_GENE = (
    PROJECT_ROOT / "data" / "part3" / "network" / "disease_gene_clean.tsv.gz"
)
GENES_DIR = PROJECT_ROOT / "data" / "part2" / "genes"
OUTPUT_GENES = GENES_DIR / "ad_genes.csv"
OUTPUT_FASTA = GENES_DIR / "APP_NM_000484.fasta"
AD_CUI = "C0002395"
APP_NUCCORE_ID = "NM_000484.4"
EUTILS_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def build_gene_list() -> pd.DataFrame:
    frame = pd.read_csv(CLEAN_DISEASE_GENE, sep="\t", dtype=str)
    ad = frame.loc[frame["diseaseId"] == AD_CUI].copy()

    for column in ("score", "EI", "NofPmids", "NofSnps"):
        if column in ad.columns:
            ad[column] = pd.to_numeric(ad[column], errors="coerce")

    columns = [
        "geneId",
        "geneSymbol",
        "diseaseId",
        "diseaseName",
        "score",
        "EI",
        "NofPmids",
        "NofSnps",
        "source",
    ]
    ad = ad[[column for column in columns if column in ad.columns]]
    ad = ad.sort_values(
        ["score", "NofPmids", "geneSymbol"], ascending=[False, False, True], kind="stable"
    )
    return ad.reset_index(drop=True)


def fetch_app_fasta() -> str:
    response = requests.get(
        EUTILS_EFETCH,
        params={
            "db": "nuccore",
            "id": APP_NUCCORE_ID,
            "rettype": "fasta",
            "retmode": "text",
        },
        timeout=60,
    )
    response.raise_for_status()
    text = response.text
    if not text.startswith(">"):
        raise RuntimeError(f"Unexpected FASTA response: {text[:200]!r}")
    return text


def main() -> None:
    GENES_DIR.mkdir(parents=True, exist_ok=True)
    genes = build_gene_list()
    genes.to_csv(OUTPUT_GENES, index=False)

    fasta = fetch_app_fasta()
    OUTPUT_FASTA.write_text(fasta, encoding="utf-8")

    sequence = "".join(
        line.strip() for line in fasta.splitlines() if not line.startswith(">")
    )
    print(f"AD genes: {len(genes)} -> {OUTPUT_GENES}")
    print(f"APP FASTA: {APP_NUCCORE_ID}, {len(sequence)} nt -> {OUTPUT_FASTA}")


if __name__ == "__main__":
    main()
