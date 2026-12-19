#!/usr/bin/env python3
"""Convert an AlphaFold Server mmCIF model into a simple PDB file."""

from __future__ import annotations

import argparse
import shlex
from pathlib import Path


def atom_name_field(name: str, element: str) -> str:
    name = name.strip()
    element = element.strip()
    if len(name) >= 4:
        return name[:4]
    if len(element) == 2:
        return name.ljust(4)
    return (" " + name.ljust(3))[:4]


def read_atom_rows(cif_path: Path) -> tuple[list[str], list[list[str]]]:
    lines = cif_path.read_text(encoding="utf-8", errors="replace").splitlines()
    in_atom_loop = False
    columns: list[str] = []
    rows: list[list[str]] = []
    for line in lines:
        stripped = line.strip()
        if stripped == "loop_":
            if columns:
                break
            continue
        if stripped.startswith("_atom_site."):
            in_atom_loop = True
            columns.append(stripped.split(".", 1)[1])
            continue
        if in_atom_loop and columns:
            if stripped.startswith(("#", "_", "loop_")):
                break
            if not stripped:
                continue
            values = shlex.split(line)
            if len(values) == len(columns):
                rows.append(values)
    if not columns or not rows:
        raise RuntimeError(f"No _atom_site loop found in {cif_path}")
    return columns, rows


def convert(cif_path: Path, pdb_path: Path) -> None:
    columns, rows = read_atom_rows(cif_path)
    index = {name: position for position, name in enumerate(columns)}

    def value(row: list[str], column: str, fallback: str = "") -> str:
        if column not in index:
            return fallback
        return row[index[column]]

    output_lines = []
    serial = 0
    residue_count = 0
    previous_residue = None
    previous_chain = None
    previous_residue_name = "UNK"
    previous_residue_number = 0
    previous_insertion = " "
    for row in rows:
        group = value(row, "group_PDB", "ATOM")
        atom = value(row, "label_atom_id")
        element = value(row, "type_symbol")
        altloc = value(row, "label_alt_id", ".")
        altloc = " " if altloc in (".", "?") else altloc[0]
        residue_name = value(row, "label_comp_id", "UNK")
        chain = value(row, "auth_asym_id") or value(row, "label_asym_id", "A")
        chain = chain[:1]
        residue_number = int(value(row, "auth_seq_id") or value(row, "label_seq_id"))
        insertion = value(row, "pdbx_PDB_ins_code", "?")
        insertion = " " if insertion in (".", "?") else insertion[0]
        x = float(value(row, "Cartn_x"))
        y = float(value(row, "Cartn_y"))
        z = float(value(row, "Cartn_z"))
        occupancy = float(value(row, "occupancy", "1.0") or "1.0")
        bfactor = float(value(row, "B_iso_or_equiv", "0.0") or "0.0")

        if previous_residue != (chain, residue_number, insertion):
            residue_count += 1
            previous_residue = (chain, residue_number, insertion)
        if previous_chain is not None and chain != previous_chain:
            output_lines.append(
                f"TER   {serial:5d}      {previous_residue_name:>3s} {previous_chain}"
                f"{previous_residue_number:4d}{previous_insertion:1s}"
            )
        previous_chain = chain
        previous_residue_name = residue_name
        previous_residue_number = residue_number
        previous_insertion = insertion

        serial += 1
        output_lines.append(
            f"{group:<6s}{serial:5d} {atom_name_field(atom, element)}{altloc}"
            f"{residue_name:>3s} {chain}{residue_number:4d}{insertion:1s}   "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{bfactor:6.2f}"
            f"{'':10s}{element:>2s}{'':2s}"
        )

    output_lines.append(
        f"TER   {serial + 1:5d}      {previous_residue_name:>3s} {previous_chain}"
        f"{previous_residue_number:4d}{previous_insertion:1s}"
    )
    output_lines.append("END")
    pdb_path.write_text("\n".join(output_lines) + "\n", encoding="utf-8")
    print(
        f"{cif_path.name}: {serial} atoms, {residue_count} residues, "
        f"chain {chain} -> {pdb_path}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path, help="Input mmCIF file")
    parser.add_argument("pdb", type=Path, help="Output PDB file")
    arguments = parser.parse_args()
    convert(arguments.cif, arguments.pdb)


if __name__ == "__main__":
    main()
