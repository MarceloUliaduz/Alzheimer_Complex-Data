#!/usr/bin/env python3
"""Part 2.2 - APP protein: sequence, PDB structures and AlphaFold comparison.

Downloads:
- UniProt P05067 FASTA + metadata
- AlphaFold DB model AF-P05067-F1 (v6)
- two experimental APP domain structures from RCSB PDB (4PWQ E1, 3UMH E2)

Then compares experimental coverage and CA geometry with the AlphaFold model,
summarises the PDB methods available for APP and writes a pLDDT figure.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import requests

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data" / "part2" / "protein"
FIGURES_DIR = PROJECT_ROOT / "figures"
ACCESSION = "P05067"
ALPHAFOLD_URL = f"https://alphafold.ebi.ac.uk/api/prediction/{ACCESSION}"
UNIPROT_JSON_URL = f"https://rest.uniprot.org/uniprotkb/{ACCESSION}.json"
UNIPROT_FASTA_URL = f"https://rest.uniprot.org/uniprotkb/{ACCESSION}.fasta"
EXPERIMENTAL_STRUCTURES = ("4PWQ", "3UMH")


def download(url: str, destination: Path, force: bool = False) -> None:
    if destination.exists() and destination.stat().st_size > 0 and not force:
        return
    response = requests.get(url, timeout=120)
    response.raise_for_status()
    destination.write_bytes(response.content)


def fetch_uniprot(force: bool) -> dict:
    json_path = DATA_DIR / f"{ACCESSION}_uniprot.json"
    download(UNIPROT_JSON_URL, json_path, force)
    download(UNIPROT_FASTA_URL, DATA_DIR / f"{ACCESSION}.fasta", force)

    raw = json.loads(json_path.read_text(encoding="utf-8"))
    function = ""
    for comment in raw.get("comments", []):
        if comment.get("commentType") == "FUNCTION":
            function = " ".join(
                text.get("value", "") for text in comment.get("texts", [])
            )
            break
    pdbs = [
        ref
        for ref in raw.get("uniProtKBCrossReferences", [])
        if ref.get("database") == "PDB"
    ]

    info = {
        "accession": ACCESSION,
        "protein_name": raw["proteinDescription"]["recommendedName"]["fullName"][
            "value"
        ],
        "gene": raw.get("genes", [{}])[0].get("geneName", {}).get("value"),
        "length": raw["sequence"]["length"],
        "function": function,
        "pdb_count": len(pdbs),
    }
    (DATA_DIR / f"{ACCESSION}_uniprot_info.json").write_text(
        json.dumps(info, indent=2) + "\n", encoding="utf-8"
    )

    rows = []
    for ref in pdbs:
        props = {prop["key"]: prop["value"] for prop in ref.get("properties", [])}
        rows.append(
            {
                "pdb_id": ref["id"],
                "method": props.get("Method"),
                "resolution": props.get("Resolution"),
                "chains": props.get("Chains"),
            }
        )
    pdbs_frame = pd.DataFrame(rows).sort_values("pdb_id")
    pdbs_frame.to_csv(DATA_DIR / "app_pdb_structures.csv", index=False)
    return info, pdbs_frame


def fetch_alphafold(force: bool) -> Path:
    prediction = requests.get(ALPHAFOLD_URL, timeout=60).json()[0]
    pdb_url = prediction["pdbUrl"]
    destination = DATA_DIR / "AF-P05067-F1-model_v6.pdb"
    download(pdb_url, destination, force)
    (DATA_DIR / "app_alphafold_info.json").write_text(
        json.dumps(
            {
                "entry_id": prediction["entryId"],
                "version": prediction["latestVersion"],
                "global_plddt": prediction["globalMetricValue"],
                "fraction_very_low": prediction["fractionPlddtVeryLow"],
                "fraction_low": prediction["fractionPlddtLow"],
                "fraction_confident": prediction["fractionPlddtConfident"],
                "fraction_very_high": prediction["fractionPlddtVeryHigh"],
                "model_created": prediction["modelCreatedDate"],
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return destination


def parse_dbref(path: Path) -> dict[str, tuple[int, int, int, int]]:
    """Return chain -> (pdb_begin, pdb_end, uniprot_begin, uniprot_end)."""
    mapping: dict[str, tuple[int, int, int, int]] = {}
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith("DBREF "):
                continue
            parts = line.split()
            if len(parts) < 10 or parts[5] != "UNP" or parts[6] != ACCESSION:
                continue
            chain = parts[2]
            mapping[chain] = (
                int(parts[3]),
                int(parts[4]),
                int(parts[8]),
                int(parts[9]),
            )
    return mapping


def parse_ca_atoms(path: Path) -> dict[str, dict[tuple[int, str], dict]]:
    """Return chain -> {(resSeq, iCode): {'xyz': ..., 'bfactor': ...}}."""
    atoms: dict[str, dict[tuple[int, str], dict]] = {}
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue
            if line[12:16].strip() != "CA":
                continue
            chain = line[21]
            resseq = int(line[22:26])
            icode = line[26].strip()
            xyz = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            )
            bfactor = float(line[60:66])
            atoms.setdefault(chain, {})[(resseq, icode)] = {
                "xyz": xyz,
                "bfactor": bfactor,
            }
    return atoms


def experimental_uniprot_positions(
    path: Path, atoms: dict[str, dict[tuple[int, str], dict]]
) -> tuple[set[int], list[dict]]:
    mapping = parse_dbref(path)
    covered: set[int] = set()
    chains: list[dict] = []
    for chain, residues in atoms.items():
        if chain not in mapping:
            continue
        pdb_begin, pdb_end, unp_begin, unp_end = mapping[chain]
        mapped = []
        for (resseq, _icode) in residues:
            if pdb_begin <= resseq <= pdb_end:
                unp = unp_begin + (resseq - pdb_begin)
                if unp_begin <= unp <= unp_end:
                    mapped.append(unp)
        covered.update(mapped)
        chains.append(
            {
                "chain": chain,
                "dbref_pdb": [pdb_begin, pdb_end],
                "dbref_uniprot": [unp_begin, unp_end],
                "observed_residues": len(mapped),
                "observed_range": [min(mapped), max(mapped)] if mapped else None,
            }
        )
    return covered, chains


def kabsch_rmsd(
    pdb_atoms: dict[tuple[int, str], dict],
    af_atoms: dict[tuple[int, str], dict],
    chain_shift: int,
) -> tuple[int, float | None]:
    """RMSD over shared CA atoms; missing residues are skipped."""
    pdb_by_pos = {
        resseq + chain_shift: value["xyz"]
        for (resseq, _icode), value in pdb_atoms.items()
    }
    af_by_pos = {resseq: value["xyz"] for (resseq, _icode), value in af_atoms.items()}
    shared = sorted(set(pdb_by_pos) & set(af_by_pos))
    if len(shared) < 3:
        return len(shared), None

    p = np.array([pdb_by_pos[pos] for pos in shared])
    q = np.array([af_by_pos[pos] for pos in shared])
    p_centered = p - p.mean(axis=0)
    q_centered = q - q.mean(axis=0)
    covariance = p_centered.T @ q_centered
    u, _s, vt = np.linalg.svd(covariance)
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1.0, 1.0, sign]) @ u.T
    p_rotated = p_centered @ rotation.T
    rmsd = float(np.sqrt(np.mean(np.sum((p_rotated - q_centered) ** 2, axis=1))))
    return len(shared), rmsd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true", help="Re-download files")
    args = parser.parse_args()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    uniprot, pdbs_frame = fetch_uniprot(args.force)
    af_path = fetch_alphafold(args.force)
    af_info = json.loads(
        (DATA_DIR / "app_alphafold_info.json").read_text(encoding="utf-8")
    )
    af_atoms_all = parse_ca_atoms(af_path)
    af_chain = sorted(af_atoms_all)[0]
    af_atoms = af_atoms_all[af_chain]
    af_plddt = {
        resseq: value["bfactor"]
        for (resseq, _icode), value in af_atoms.items()
    }

    plddt_table = pd.DataFrame(
        {
            "position": sorted(af_plddt),
            "plddt": [af_plddt[pos] for pos in sorted(af_plddt)],
        }
    )
    plddt_table.to_csv(DATA_DIR / "app_alphafold_plddt.csv", index=False)

    comparisons = []
    coverage: dict[str, set[int]] = {}
    for pdb_id in EXPERIMENTAL_STRUCTURES:
        pdb_path = DATA_DIR / f"{pdb_id}.pdb"
        download(
            f"https://files.rcsb.org/download/{pdb_id}.pdb", pdb_path, args.force
        )
        atoms = parse_ca_atoms(pdb_path)
        covered, chains = experimental_uniprot_positions(pdb_path, atoms)
        coverage[pdb_id] = covered

        # Use the first chain with a DBREF mapping for the RMSD check.
        dbref = parse_dbref(pdb_path)
        chain = sorted(chains, key=lambda c: c["chain"])[0]["chain"] if chains else None
        shift = 0
        if chain is not None:
            pdb_begin, _pdb_end, unp_begin, _unp_end = dbref[chain]
            shift = unp_begin - pdb_begin
        shared, rmsd = (
            kabsch_rmsd(atoms[chain], af_atoms, shift)
            if chain is not None
            else (0, None)
        )
        plddt_values = [af_plddt[pos] for pos in sorted(covered) if pos in af_plddt]
        comparison = {
            "pdb_id": pdb_id,
            "mapped_chains": chains,
            "covered_uniprot_residues": len(covered),
            "coverage_percent": round(100 * len(covered) / uniprot["length"], 1),
            "coverage_ranges": _ranges(covered),
            "mean_plddt_in_covered_region": round(
                float(np.mean(plddt_values)), 2
            )
            if plddt_values
            else None,
            "fraction_covered_plddt_ge_70": round(
                float(np.mean([value >= 70 for value in plddt_values])), 3
            )
            if plddt_values
            else None,
            "chain_used_for_rmsd": chain,
            "shared_ca_atoms": shared,
            "ca_rmsd_angstrom": round(rmsd, 3) if rmsd is not None else None,
        }
        comparisons.append(comparison)

    method_counts = (
        pdbs_frame["method"].fillna("unknown").value_counts().to_dict()
    )
    summary = {
        "uniprot": uniprot,
        "pdb_methods": method_counts,
        "experimental_comparisons": comparisons,
    }
    (DATA_DIR / "app_structure_comparison.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    # Figure: AlphaFold pLDDT profile + coverage of the experimental domains.
    fig, ax = plt.subplots(figsize=(11, 4))
    ax.plot(
        plddt_table["position"],
        plddt_table["plddt"],
        color="#1f77b4",
        linewidth=1.0,
        label="AlphaFold pLDDT",
    )
    ax.axhline(90, color="#2ca02c", linestyle="--", linewidth=0.8)
    ax.axhline(70, color="#ff7f0e", linestyle="--", linewidth=0.8)
    ax.axhline(50, color="#d62728", linestyle="--", linewidth=0.8)
    ax.text(1, 91, "very high (90)", color="#2ca02c", fontsize=7)
    ax.text(1, 71, "confident (70)", color="#ff7f0e", fontsize=7)
    ax.text(1, 51, "low (50)", color="#d62728", fontsize=7)

    y_positions = [-12, -22]
    for pdb_id, y in zip(EXPERIMENTAL_STRUCTURES, y_positions):
        for start, end in _ranges(coverage[pdb_id]):
            ax.plot(
                [start, end],
                [y, y],
                linewidth=7,
                solid_capstyle="butt",
                label=f"PDB {pdb_id} resolved",
            )
    ax.set_xlim(0, uniprot["length"] + 1)
    ax.set_ylim(-30, 105)
    ax.set_yticks([0, 50, 70, 90, 100])
    ax.set_xlabel("APP residue position (UniProt P05067)")
    ax.set_ylabel("pLDDT")
    ax.set_title(
        f"AlphaFold model AF-P05067-F1 (global pLDDT {af_info['global_plddt']}) "
        "and experimental domain coverage"
    )
    handles, labels = ax.get_legend_handles_labels()
    unique = dict(zip(labels, handles))
    ax.legend(unique.values(), unique.keys(), loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "app_alphafold_plddt_coverage.png", dpi=160)
    plt.close(fig)

    print(f"UniProt: {uniprot['protein_name']} ({uniprot['length']} aa)")
    print(f"PDB entries: {uniprot['pdb_count']} methods={method_counts}")
    for item in comparisons:
        print(
            f"  {item['pdb_id']}: {item['covered_uniprot_residues']} aa "
            f"({item['coverage_percent']}%), "
            f"mean pLDDT={item['mean_plddt_in_covered_region']}, "
            f"RMSD={item['ca_rmsd_angstrom']} A over {item['shared_ca_atoms']} CA"
        )
    print(f"Figure: {FIGURES_DIR / 'app_alphafold_plddt_coverage.png'}")


def _ranges(positions: set[int]) -> list[list[int]]:
    if not positions:
        return []
    ordered = sorted(positions)
    ranges = [[ordered[0], ordered[0]]]
    for pos in ordered[1:]:
        if pos == ranges[-1][1] + 1:
            ranges[-1][1] = pos
        else:
            ranges.append([pos, pos])
    return ranges


if __name__ == "__main__":
    main()
