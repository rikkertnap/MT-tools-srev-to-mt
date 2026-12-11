#!/usr/bin/env python3
"""Restore MT atom ordering in extended XYZ histone residues.

Only atom-record ordering is changed. Coordinates, species, site IDs, metadata,
and all other fields are preserved verbatim.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
from pathlib import Path
import sys

# Effective order expected by the MT reader (after its CA/N handling).
ATOM_ORDER = {
    "PRO": ("N", "CA", "C", "O", "CB", "CG", "CD"),
    "GLU": ("N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"),
    "ALY": ("N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ", "CH", "OH", "CH3"),
}

# Extended XYZ columns in the current MT_mixed_sites format.
ATOM_COL = 5
RESNAME_COL = 6
COMPONENT_COL = 7
REGION_COL = 8
MOLECULE_COL = 9
RESID_COL = 10
NUCLEOSOME_COL = 13
HISTONE_COL = 15


def parse_record(line: str, line_number: int):
    fields = line.split()
    if len(fields) < 16:
        raise ValueError(
            f"Line {line_number}: expected at least 16 fields in MT extended XYZ, "
            f"found {len(fields)}"
        )
    return fields


def residue_key(fields):
    # Include nucleosome and histone identifiers to avoid accidental collisions.
    return (fields[MOLECULE_COL], fields[RESID_COL], fields[RESNAME_COL],
            fields[NUCLEOSOME_COL], fields[HISTONE_COL])


def reorder_xyz(input_path: Path, output_path: Path, overwrite: bool = False):
    if input_path.resolve() == output_path.resolve():
        raise ValueError("Input and output paths must be different; use a new output file.")
    if output_path.exists() and not overwrite:
        raise FileExistsError(f"Output exists: {output_path} (use --overwrite to replace it)")

    with input_path.open("r", encoding="utf-8") as stream:
        count_line = stream.readline()
        header_line = stream.readline()
        if not count_line or not header_line:
            raise ValueError("Input is too short to be an XYZ file.")
        try:
            declared_count = int(count_line.strip())
        except ValueError as exc:
            raise ValueError("First XYZ line must be the integer atom count.") from exc
        lines = stream.readlines()

    if len(lines) != declared_count:
        raise ValueError(
            f"XYZ atom count mismatch: header declares {declared_count}, "
            f"but file contains {len(lines)} atom records."
        )

    groups = defaultdict(list)
    fields_by_index = {}
    for i, line in enumerate(lines):
        fields = parse_record(line, i + 3)
        fields_by_index[i] = fields
        if fields[COMPONENT_COL] == "protein" and fields[REGION_COL] == "histone":
            residue_name = fields[RESNAME_COL]
            if residue_name in ATOM_ORDER:
                groups[residue_key(fields)].append(i)

    # Validate every targeted residue before writing anything.
    ordered_groups = {}
    for key, indices in groups.items():
        residue_name = key[2]
        expected = ATOM_ORDER[residue_name]
        atom_to_index = {}
        for i in indices:
            atom = fields_by_index[i][ATOM_COL]
            if atom in atom_to_index:
                raise ValueError(f"Duplicate {atom} atom in {residue_name} residue {key}")
            atom_to_index[atom] = i
        missing = [atom for atom in expected if atom not in atom_to_index]
        extra = [atom for atom in atom_to_index if atom not in expected]
        if missing or extra:
            raise ValueError(
                f"Unexpected atom inventory in {residue_name} residue {key}: "
                f"missing={missing}, extra={extra}. No output written."
            )
        ordered_groups[key] = [atom_to_index[atom] for atom in expected]

    # Rebuild at the first occurrence of each targeted residue. This also brings
    # the ALY CH/OH/CH3 records (which may be stored at file end) back beside NZ.
    first_index = {key: min(indices) for key, indices in groups.items()}
    key_at_index = {}
    for key, indices in groups.items():
        for i in indices:
            key_at_index[i] = key

    output_lines = []
    emitted = set()
    for i, line in enumerate(lines):
        key = key_at_index.get(i)
        if key is None:
            output_lines.append(line)
            continue
        if key not in emitted:
            output_lines.extend(lines[j] for j in ordered_groups[key])
            emitted.add(key)
        # All original records belonging to this residue are emitted together above.

    if len(output_lines) != declared_count:
        raise RuntimeError(
            f"Internal error: output has {len(output_lines)} records, expected {declared_count}"
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as stream:
        stream.write(count_line)
        stream.write(header_line)
        stream.writelines(output_lines)

    changed_residues = sum(
        1 for key, indices in groups.items()
        if indices != ordered_groups[key]
    )
    print(f"Input:             {input_path}")
    print(f"Output:            {output_path}")
    print(f"Atom records:      {declared_count}")
    print(f"Target residues:   {len(groups)}")
    print(f"Reordered groups:  {changed_residues}")
    for name in ATOM_ORDER:
        n = sum(key[2] == name for key in groups)
        print(f"  {name}: {n}")


def main():
    parser = argparse.ArgumentParser(
        description="Correct PRO, GLU and ALY atom-record ordering in MT extended XYZ files."
    )
    parser.add_argument("input", type=Path, help="Input MT extended XYZ file")
    parser.add_argument("output", type=Path, help="New corrected XYZ output file")
    parser.add_argument("--overwrite", action="store_true", help="Allow replacing output file")
    args = parser.parse_args()
    try:
        reorder_xyz(args.input, args.output, args.overwrite)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
