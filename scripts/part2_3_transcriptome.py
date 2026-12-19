#!/usr/bin/env python3
"""Part 2.3 - Transcriptome: GSE1297 AD hippocampus vs control.

Pipeline:
1. Download GSE1297 series matrix + GPL96 annotation from NCBI GEO.
2. Parse sample metadata (group, MMSE, Braak, NFT, age, sex, PMI).
3. log2-transform, QC and quantile-normalise across arrays.
4. Filter low-expression probes and map probes to gene symbols (GPL96).
5. Differential expression (Welch t-test + Benjamini-Hochberg FDR),
   AD (Incipient + Moderate + Severe) vs Control.
6. Enrichment of nominally significant genes with Enrichr
   (GO Biological Process 2023 and KEGG 2021 Human).
7. Save tables and figures (QC, volcano, heatmap, enrichment bars).
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data" / "part2" / "transcriptome"
FIGURES_DIR = PROJECT_ROOT / "figures"
RAW_DIR_CANDIDATES = (
    PROJECT_ROOT / "0-ressources" / "rawData" / "geo",
    PROJECT_ROOT / "ressources" / "rawData" / "geo",
)

GSE = "GSE1297"
GPL = "GPL96"
SERIES_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE1nnn/GSE1297/matrix/"
    "GSE1297_series_matrix.txt.gz"
)
ANNOT_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz"
)
GROUPS = ["Control", "Incipient", "Moderate", "Severe"]
MEAN_LOG2_MIN = 5.0
LOG2FC_MIN = 0.5
P_NOMINAL = 0.05
ENRICHR_ADD = "https://maayanlab.cloud/Enrichr/addList"
ENRICHR_ENRICH = "https://maayanlab.cloud/Enrichr/enrich"
ENRICHR_DBS = ["GO_Biological_Process_2023", "KEGG_2021_Human"]


def find_raw_dir() -> Path:
    for candidate in RAW_DIR_CANDIDATES:
        if candidate.is_dir():
            return candidate
    candidate = RAW_DIR_CANDIDATES[0]
    candidate.mkdir(parents=True, exist_ok=True)
    return candidate


def download(url: str, destination: Path) -> None:
    if destination.exists() and destination.stat().st_size > 0:
        return
    response = requests.get(url, timeout=180)
    response.raise_for_status()
    destination.write_bytes(response.content)


def parse_metadata(series_path: Path) -> pd.DataFrame:
    gsms: list[str] = []
    titles: list[str] = []
    characteristic_lines: list[list[str]] = []
    series_title = ""

    with gzip.open(series_path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Series_title"):
                series_title = line.split("\t", 1)[1].strip().strip('"')
                continue
            if line.startswith("!Sample_geo_accession"):
                gsms = [v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                values = [
                    v.strip().strip('"')
                    for v in line.rstrip("\n").split("\t")[1:]
                ]
                characteristic_lines.append(values)

    records = []
    for index, gsm in enumerate(gsms):
        record: dict[str, object] = {
            "gsm": gsm,
            "title": titles[index] if index < len(titles) else "",
        }
        for values in characteristic_lines:
            if index >= len(values):
                continue
            value = values[index]
            if ":" not in value:
                continue
            key, val = value.split(":", 1)
            key = key.replace("#", "").strip().lower().replace(" ", "_")
            record[key] = val.strip()
        records.append(record)

    metadata = pd.DataFrame(records).set_index("gsm")
    for column in ("ref", "nft", "braak", "age", "mmse", "pmi"):
        if column in metadata.columns:
            metadata[column] = pd.to_numeric(metadata[column], errors="coerce")
    metadata.attrs["series_title"] = series_title
    return metadata


def read_annotation(annot_path: Path) -> pd.DataFrame:
    header_row = None
    with gzip.open(annot_path, "rt", errors="replace") as handle:
        for index, line in enumerate(handle):
            if line.startswith("ID\t"):
                header_row = index
                break
    if header_row is None:
        raise RuntimeError("Could not find the GPL annotation table header")

    annot = pd.read_csv(
        annot_path, sep="\t", skiprows=header_row, dtype=str, low_memory=False
    )
    annot = annot[
        annot["ID"].notna() & ~annot["ID"].str.startswith("!")
    ].copy()
    annot["gene_symbol"] = (
        annot["Gene symbol"].fillna("").str.split("///").str[0].str.strip()
    )
    annot["gene_title"] = (
        annot["Gene title"].fillna("").str.split("///").str[0].str.strip()
    )
    return annot[["ID", "gene_symbol", "gene_title"]]


def quantile_normalize(frame: pd.DataFrame) -> pd.DataFrame:
    values = frame.to_numpy(dtype=float)
    order = np.argsort(values, axis=0)
    sorted_values = np.take_along_axis(values, order, axis=0)
    mean_sorted = sorted_values.mean(axis=1)
    normalized = np.empty_like(values)
    for column in range(values.shape[1]):
        normalized[order[:, column], column] = mean_sorted
    return pd.DataFrame(normalized, index=frame.index, columns=frame.columns)


def differential_expression(
    expression: pd.DataFrame,
    annotation: pd.DataFrame,
    metadata: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    ad_mask = metadata["group"].isin(["Incipient", "Moderate", "Severe"])
    control_mask = metadata["group"] == "Control"
    ad = expression.loc[:, ad_mask.to_numpy()]
    control = expression.loc[:, control_mask.to_numpy()]

    t_stat, p_value = stats.ttest_ind(
        ad.to_numpy(), control.to_numpy(), axis=1, equal_var=False, nan_policy="omit"
    )
    log2fc = ad.mean(axis=1).to_numpy() - control.mean(axis=1).to_numpy()
    adjusted = multipletests(p_value, method="fdr_bh")[1]

    results = pd.DataFrame(
        {
            "probe_id": expression.index,
            "mean_AD": ad.mean(axis=1).to_numpy(),
            "mean_Control": control.mean(axis=1).to_numpy(),
            "log2FC": log2fc,
            "t_stat": t_stat,
            "p_value": p_value,
            "adj_p_value": adjusted,
        }
    )
    results = results.merge(
        annotation, left_on="probe_id", right_on="ID", how="left"
    ).drop(columns=["ID"])
    results["direction"] = np.where(results["log2FC"] >= 0, "up", "down")
    results["significant_nominal"] = (
        (results["p_value"] < P_NOMINAL)
        & (results["log2FC"].abs() >= LOG2FC_MIN)
        & (results["gene_symbol"].fillna("") != "")
    )
    results["significant_fdr"] = results["adj_p_value"] < 0.05
    results = results.dropna(subset=["p_value"]).sort_values("p_value")
    results["rank"] = np.arange(1, len(results) + 1)
    results = results[
        [
            "rank",
            "probe_id",
            "gene_symbol",
            "gene_title",
            "mean_AD",
            "mean_Control",
            "log2FC",
            "t_stat",
            "p_value",
            "adj_p_value",
            "direction",
            "significant_nominal",
            "significant_fdr",
        ]
    ]

    gene_level = (
        results[results["gene_symbol"].fillna("") != ""]
        .sort_values("p_value")
        .drop_duplicates(subset="gene_symbol", keep="first")
        .reset_index(drop=True)
    )
    return results, gene_level


def enrichr(
    gene_sets: dict[str, list[str]], database: str
) -> pd.DataFrame:
    rows: list[dict] = []
    for set_name, genes in gene_sets.items():
        if not genes:
            continue
        response = requests.post(
            ENRICHR_ADD,
            files={
                "list": (None, "\n".join(genes)),
                "description": (None, f"{GSE} AD vs Control {set_name}"),
            },
            timeout=60,
        )
        response.raise_for_status()
        user_list_id = response.json()["userListId"]
        result = requests.get(
            ENRICHR_ENRICH,
            params={"userListId": user_list_id, "backgroundType": database},
            timeout=60,
        )
        result.raise_for_status()
        terms = result.json().get(database, [])
        for entry in terms[:20]:
            rows.append(
                {
                    "gene_set": set_name,
                    "database": database,
                    "rank": entry[0],
                    "term": entry[1],
                    "p_value": entry[2],
                    "combined_score": entry[4],
                    "genes": ";".join(entry[5]),
                    "adj_p_value": entry[6],
                }
            )
    if not rows:
        return pd.DataFrame()
    frame = pd.DataFrame(rows).sort_values(
        ["gene_set", "adj_p_value", "p_value"]
    )
    return frame


def plot_qc(
    log2_raw: pd.DataFrame, log2_normalized: pd.DataFrame, output: Path
) -> None:
    columns = list(log2_raw.columns)
    figure, axes = plt.subplots(1, 2, figsize=(13, 4), sharey=True)
    axes[0].boxplot(
        [log2_raw[column].to_numpy() for column in columns],
        showfliers=False,
        widths=0.6,
    )
    axes[0].set_title("log2 intensity before quantile normalisation")
    axes[1].boxplot(
        [log2_normalized[column].to_numpy() for column in columns],
        showfliers=False,
        widths=0.6,
    )
    axes[1].set_title("log2 intensity after quantile normalisation")
    for axis in axes:
        axis.set_xlabel(f"{len(columns)} samples (GSE1297)")
        axis.set_xticks([])
    axes[0].set_ylabel("log2(intensity + 1)")
    figure.tight_layout()
    figure.savefig(output, dpi=160)
    plt.close(figure)


def plot_volcano(gene_level: pd.DataFrame, output: Path) -> None:
    frame = gene_level[gene_level["gene_symbol"].fillna("") != ""].copy()
    frame["neg_log10_p"] = -np.log10(frame["p_value"].clip(lower=1e-300))
    significant = frame["significant_nominal"]
    up = significant & (frame["log2FC"] > 0)
    down = significant & (frame["log2FC"] < 0)

    figure, axis = plt.subplots(figsize=(9, 6))
    axis.scatter(
        frame.loc[~significant, "log2FC"],
        frame.loc[~significant, "neg_log10_p"],
        s=8,
        color="#bdbdbd",
        alpha=0.6,
        label="not significant",
    )
    axis.scatter(
        frame.loc[down, "log2FC"],
        frame.loc[down, "neg_log10_p"],
        s=14,
        color="#1f77b4",
        alpha=0.8,
        label="down in AD",
    )
    axis.scatter(
        frame.loc[up, "log2FC"],
        frame.loc[up, "neg_log10_p"],
        s=14,
        color="#d62728",
        alpha=0.8,
        label="up in AD",
    )
    axis.axvline(LOG2FC_MIN, color="grey", linestyle="--", linewidth=0.8)
    axis.axvline(-LOG2FC_MIN, color="grey", linestyle="--", linewidth=0.8)
    axis.axhline(-np.log10(P_NOMINAL), color="grey", linestyle="--", linewidth=0.8)

    top = frame.nsmallest(10, "p_value")["gene_symbol"].tolist()
    ad_genes = {"APP", "APOE", "MAPT", "PSEN1", "TREM2", "GFAP", "CLU"}
    labels = set(top) | (
        set(frame.loc[frame["gene_symbol"].isin(ad_genes) & (frame["p_value"] < 0.05), "gene_symbol"])
    )
    offsets = [(-0.9, 4), (0.95, -7), (-0.9, 8), (0.95, 9), (-0.9, -4)]
    labelled = frame[frame["gene_symbol"].isin(labels)].sort_values("p_value")
    for index, (_, row) in enumerate(labelled.iterrows()):
        dx, dy = offsets[index % len(offsets)]
        axis.annotate(
            row["gene_symbol"],
            (row["log2FC"], row["neg_log10_p"]),
            xytext=(dx * 8, dy),
            textcoords="offset points",
            fontsize=7,
            color="#333333",
        )

    axis.set_xlabel("log2 fold change (AD vs Control)")
    axis.set_ylabel("-log10(p-value)")
    axis.set_title(
        f"{GSE}: AD vs Control (nominal p<{P_NOMINAL}, |log2FC|>={LOG2FC_MIN})"
    )
    axis.legend(fontsize=8, loc="upper right")
    figure.tight_layout()
    figure.savefig(output, dpi=160)
    plt.close(figure)


def plot_heatmap(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    gene_level: pd.DataFrame,
    output: Path,
) -> None:
    significant = gene_level[gene_level["significant_nominal"]]
    selected = significant.nsmallest(30, "p_value")
    if selected.empty:
        selected = gene_level.nsmallest(30, "p_value")
    selected_symbols = selected["gene_symbol"].tolist()
    probe_by_symbol = dict(zip(selected["gene_symbol"], selected["probe_id"]))

    order = [
        gsm
        for group in GROUPS
        for gsm in metadata.index[metadata["group"] == group]
    ]
    columns = [gsm for gsm in order if gsm in expression.columns]
    rows = [probe_by_symbol[symbol] for symbol in selected_symbols]

    heatmap_values = expression.loc[rows, columns].to_numpy()
    means = heatmap_values.mean(axis=1, keepdims=True)
    stds = heatmap_values.std(axis=1, keepdims=True)
    stds[stds == 0] = 1.0
    zscores = (heatmap_values - means) / stds

    group_colors = {
        "Control": "#7fbf7b",
        "Incipient": "#ffe08a",
        "Moderate": "#f4a261",
        "Severe": "#d62828",
    }
    color_index = {group: index for index, group in enumerate(GROUPS)}
    annotation = np.array(
        [color_index[metadata.loc[gsm, "group"]] for gsm in columns]
    ).reshape(1, -1)
    cmap_groups = ListedColormap([group_colors[group] for group in GROUPS])

    figure, axis = plt.subplots(figsize=(11, 9))
    image = axis.imshow(
        zscores, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2, interpolation="nearest"
    )
    axis.imshow(
        annotation,
        aspect="auto",
        cmap=cmap_groups,
        vmin=-0.5,
        vmax=len(GROUPS) - 0.5,
        extent=(-0.5, len(columns) - 0.5, -1.2, -0.2),
    )
    axis.set_yticks(range(len(selected_symbols)))
    axis.set_yticklabels(selected_symbols, fontsize=8)
    axis.set_xticks(range(len(columns)))
    axis.set_xticklabels(
        [metadata.loc[gsm, "group"][0] for gsm in columns], fontsize=7
    )
    axis.set_title("Top 30 nominally significant genes (AD vs Control), z-scored")
    figure.colorbar(image, ax=axis, label="row z-score", fraction=0.03, pad=0.02)
    legend_handles = [
        Patch(facecolor=group_colors[group], label=group) for group in GROUPS
    ]
    axis.legend(
        handles=legend_handles,
        title="Donor group",
        loc="upper right",
        fontsize=8,
        title_fontsize=8,
        framealpha=0.9,
    )
    figure.tight_layout()
    figure.savefig(output, dpi=160)
    plt.close(figure)


def plot_enrichment(enrichment: pd.DataFrame, output: Path) -> None:
    if enrichment.empty:
        return
    subset = enrichment[enrichment["gene_set"] == "all"].copy()
    if subset.empty:
        return
    subset = subset.nsmallest(10, "adj_p_value")
    subset["neg_log10_adj_p"] = -np.log10(subset["adj_p_value"].clip(lower=1e-300))
    figure, axis = plt.subplots(figsize=(10, 5))
    axis.barh(
        subset["term"][::-1],
        subset["neg_log10_adj_p"][::-1],
        color="#4c78a8",
    )
    axis.set_xlabel("-log10(adjusted p-value)")
    axis.set_title(
        "Enrichr enrichment of nominally significant DE genes (GO BP and KEGG)"
    )
    figure.tight_layout()
    figure.savefig(output, dpi=160)
    plt.close(figure)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    raw_dir = find_raw_dir()
    series_path = raw_dir / f"{GSE}_series_matrix.txt.gz"
    annot_path = raw_dir / f"{GPL}.annot.gz"
    download(SERIES_URL, series_path)
    download(ANNOT_URL, annot_path)

    metadata = parse_metadata(series_path)
    series_title = metadata.attrs.get("series_title", "")
    metadata.to_csv(DATA_DIR / "geo_sample_metadata.csv")

    matrix = pd.read_csv(series_path, sep="\t", comment="!", index_col=0)
    matrix = matrix[metadata.index.intersection(matrix.columns)]
    matrix = matrix.astype(float)
    log2_raw = np.log2(matrix + 1)

    qc = metadata.copy()
    qc["median_log2_before_qn"] = log2_raw.median(axis=0)
    qc["iqr_log2_before_qn"] = log2_raw.quantile(0.75) - log2_raw.quantile(0.25)
    log2_normalized = quantile_normalize(log2_raw)
    qc["median_log2_after_qn"] = log2_normalized.median(axis=0)
    qc["iqr_log2_after_qn"] = log2_normalized.quantile(0.75) - log2_normalized.quantile(0.25)
    qc.to_csv(DATA_DIR / "geo_qc_summary.csv")
    plot_qc(log2_raw, log2_normalized, FIGURES_DIR / "geo_qc_normalization.png")

    annotation = read_annotation(annot_path)
    annotation = annotation[annotation["gene_symbol"] != ""]

    filtered = log2_normalized[
        (log2_normalized.mean(axis=1) >= MEAN_LOG2_MIN)
        & (log2_normalized.index.isin(annotation["ID"]))
    ]
    results, gene_level = differential_expression(filtered, annotation, metadata)
    results.to_csv(DATA_DIR / "geo_de_results.csv", index=False)
    gene_level.to_csv(DATA_DIR / "geo_de_genes.csv", index=False)

    plot_volcano(gene_level, FIGURES_DIR / "volcano_ad_vs_control.png")
    plot_heatmap(
        filtered, metadata, gene_level, FIGURES_DIR / "heatmap_top_de_genes.png"
    )

    significant = results[results["significant_nominal"]]
    gene_sets = {
        "all": sorted(set(significant["gene_symbol"])),
        "up": sorted(set(significant.loc[significant["direction"] == "up", "gene_symbol"])),
        "down": sorted(
            set(significant.loc[significant["direction"] == "down", "gene_symbol"])
        ),
    }

    enrichment_frames = []
    enrichment_errors = {}
    for database in ENRICHR_DBS:
        try:
            frame = enrichr(gene_sets, database)
            if not frame.empty:
                enrichment_frames.append(frame)
        except Exception as error:  # keep DE outputs even if the API is down
            enrichment_errors[database] = repr(error)
    if enrichment_frames:
        enrichment = pd.concat(enrichment_frames, ignore_index=True)
        enrichment.to_csv(DATA_DIR / "geo_enrichment.csv", index=False)
        for database, name in [
            ("GO_Biological_Process_2023", "geo_enrichment_go_bp.csv"),
            ("KEGG_2021_Human", "geo_enrichment_kegg.csv"),
        ]:
            subset = enrichment[enrichment["database"] == database]
            if not subset.empty:
                subset.to_csv(DATA_DIR / name, index=False)
        plot_enrichment(enrichment, FIGURES_DIR / "enrichment_top_terms.png")
    else:
        enrichment = pd.DataFrame()

    summary = {
        "dataset": GSE,
        "series_title": series_title,
        "platform": GPL,
        "contrast": "AD (Incipient+Moderate+Severe) vs Control",
        "group_counts": metadata["group"].value_counts().to_dict(),
        "samples": int(len(metadata)),
        "probes_after_filter": int(len(filtered)),
        "genes_tested": int(gene_level.shape[0]),
        "thresholds": {
            "mean_log2_min": MEAN_LOG2_MIN,
            "nominal_p": P_NOMINAL,
            "abs_log2fc_min": LOG2FC_MIN,
            "fdr": 0.05,
        },
        "counts": {
            "nominal_significant_probes": int(results["significant_nominal"].sum()),
            "nominal_significant_genes": int(
                gene_level["significant_nominal"].sum()
            ),
            "up_genes": int(len(gene_sets["up"])),
            "down_genes": int(len(gene_sets["down"])),
            "fdr_significant_probes": int(results["significant_fdr"].sum()),
            "min_adj_p_value": float(results["adj_p_value"].min()),
        },
        "top_genes_by_p": gene_level.nsmallest(15, "p_value")[
            ["gene_symbol", "log2FC", "p_value", "adj_p_value"]
        ].to_dict(orient="records"),
        "selected_ad_genes": gene_level[
            gene_level["gene_symbol"].isin(
                ["APP", "PSEN1", "PSEN2", "APOE", "MAPT", "TREM2", "CLU", "BACE1", "GFAP", "BDNF"]
            )
        ][["gene_symbol", "log2FC", "p_value", "adj_p_value"]].to_dict(orient="records"),
        "enrichment_errors": enrichment_errors,
    }
    if not enrichment.empty:
        top_terms = {}
        for (gene_set, database), group in enrichment.groupby(["gene_set", "database"]):
            top = group.nsmallest(5, "adj_p_value")[
                ["term", "adj_p_value", "genes"]
            ].to_dict(orient="records")
            top_terms[f"{gene_set}|{database}"] = top
        summary["top_enrichment_terms"] = top_terms
    (DATA_DIR / "geo_de_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    print(f"Dataset: {GSE} - {series_title}")
    print(f"Samples: {summary['group_counts']}")
    print(
        f"Probes after filter: {summary['probes_after_filter']}, "
        f"genes: {summary['genes_tested']}"
    )
    print(
        f"Nominal significant probes/genes: "
        f"{summary['counts']['nominal_significant_probes']}/"
        f"{summary['counts']['nominal_significant_genes']} "
        f"(up {summary['counts']['up_genes']}, down {summary['counts']['down_genes']})"
    )
    print(
        f"FDR<0.05 probes: {summary['counts']['fdr_significant_probes']}, "
        f"min adj p={summary['counts']['min_adj_p_value']:.3g}"
    )
    if enrichment_errors:
        print(f"Enrichment errors: {enrichment_errors}")


if __name__ == "__main__":
    main()
