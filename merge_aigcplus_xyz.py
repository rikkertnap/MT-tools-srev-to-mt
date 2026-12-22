#!/usr/bin/env python3
"""Merge two AIGCPlus/MT extended-XYZ configurations by translating the second.

The first configuration is unchanged. The second is translated along one
Cartesian direction so the two axis-aligned bounding boxes have at least the
requested gap. Positive IDs in selected fields are offset to avoid collisions.

Default renumbered fields: site_id,molecule_id,nucleosome
residue_id, bp, strand and linker are left unchanged by default because they
are commonly local identifiers/attributes; molecule_id distinguishes chains.
"""
import argparse
import math
import shlex
import sys
from pathlib import Path


def read_xyz(filename):
    with open(filename, encoding="utf-8") as f:
        first = f.readline()
        if not first:
            raise ValueError(f"{filename}: empty file")
        try:
            natoms = int(first.strip())
        except ValueError as e:
            raise ValueError(f"{filename}: first line is not an atom count") from e
        comment = f.readline()
        if not comment:
            raise ValueError(f"{filename}: missing comment/Properties header")

        prop_text = None
        for token in shlex.split(comment.strip()):
            if token.startswith("Properties="):
                prop_text = token.split("=", 1)[1]
                break
        if not prop_text:
            raise ValueError(f"{filename}: missing Properties= in extended-XYZ header")
        spec = prop_text.split(":")
        if len(spec) % 3:
            raise ValueError(f"{filename}: malformed Properties= specification")

        columns, ncols = {}, 0
        for i in range(0, len(spec), 3):
            name, kind, n = spec[i:i+3]
            if name in columns:
                raise ValueError(f"{filename}: duplicate property {name}")
            count = int(n)
            if count < 1:
                raise ValueError(f"{filename}: invalid count for property {name}")
            columns[name] = (ncols, count, kind)
            ncols += count
        for name in ("pos", "site_id", "molecule_id", "nucleosome"):
            if name not in columns:
                raise ValueError(f"{filename}: required property {name} is missing")
        if columns["pos"][1] != 3:
            raise ValueError(f"{filename}: pos must have three components")

        rows = []
        for lineno, line in enumerate(f, 3):
            if not line.strip():
                continue
            row = line.split()
            if len(row) != ncols:
                raise ValueError(f"{filename}:{lineno}: expected {ncols} fields, found {len(row)}")
            rows.append(row)
    if len(rows) != natoms:
        raise ValueError(f"{filename}: header says {natoms} atoms, read {len(rows)}")
    return {"path": Path(filename), "natoms": natoms,
            "comment": comment if comment.endswith("\n") else comment+"\n",
            "columns": columns, "ncols": ncols, "rows": rows,
            "properties": spec}


def coords(data):
    start = data["columns"]["pos"][0]
    result = []
    for i, row in enumerate(data["rows"], 1):
        try:
            xyz = tuple(float(row[start+j]) for j in range(3))
        except ValueError as e:
            raise ValueError(f"{data['path']}: invalid position in atom record {i}") from e
        if not all(math.isfinite(v) for v in xyz):
            raise ValueError(f"{data['path']}: non-finite position in atom record {i}")
        result.append(xyz)
    if not result:
        raise ValueError(f"{data['path']}: no atom records")
    return result


def values(data, field):
    start, count, _ = data["columns"][field]
    if count != 1:
        raise ValueError(f"{field} must be a scalar property")
    try:
        return [int(row[start]) for row in data["rows"]]
    except ValueError as e:
        raise ValueError(f"{data['path']}: {field} contains a non-integer value") from e


def id_offset(first, second, field):
    a = [v for v in values(first, field) if v > 0]
    b = [v for v in values(second, field) if v > 0]
    return max(a) - min(b) + 1 if a and b else 0


def translation(c1, c2, direction, gap):
    axis = {"x": 0, "y": 1, "z": 2}[direction[-1]]
    positive = direction[0] == "+"
    lo1, hi1 = min(p[axis] for p in c1), max(p[axis] for p in c1)
    lo2, hi2 = min(p[axis] for p in c2), max(p[axis] for p in c2)
    shift = (hi1 + gap - lo2) if positive else (lo1 - gap - hi2)
    vec = [0.0, 0.0, 0.0]
    vec[axis] = shift
    return tuple(vec)


def main():
    ap = argparse.ArgumentParser(description="Translate and merge two AIGCPlus extended-XYZ configurations.")
    ap.add_argument("first_xyz", help="First configuration; retained in its original position")
    ap.add_argument("second_xyz", help="Second configuration; translated before appending")
    ap.add_argument("-o", "--output", required=True, help="Merged output XYZ")
    ap.add_argument("--direction", choices=["+x", "-x", "+y", "-y", "+z", "-z"], default="+x")
    ap.add_argument("--gap", type=float, default=0.0,
                    help="Minimum bounding-box gap in coordinate units (normally nm); default 0")
    ap.add_argument("--renumber", default="site_id,molecule_id,nucleosome",
                    help="Comma-separated integer properties to offset in second file")
    ap.add_argument("--overwrite", action="store_true", help="Permit replacing an existing output")
    args = ap.parse_args()

    if args.gap < 0 or not math.isfinite(args.gap):
        ap.error("--gap must be finite and non-negative")
    p1, p2, po = map(Path, (args.first_xyz, args.second_xyz, args.output))
    if not p1.is_file() or not p2.is_file():
        ap.error("Both input XYZ files must exist")
    if p1.resolve() == p2.resolve() or po.resolve() in (p1.resolve(), p2.resolve()):
        ap.error("Inputs must be different and output must not overwrite either input")
    if po.exists() and not args.overwrite:
        ap.error(f"{po} already exists; use --overwrite to replace it")
    fields = [x.strip() for x in args.renumber.split(",") if x.strip()]
    if len(fields) != len(set(fields)):
        ap.error("--renumber contains duplicate field names")

    try:
        a, b = read_xyz(p1), read_xyz(p2)
        if a["properties"] != b["properties"]:
            raise ValueError("The two files must have identical Properties= definitions and property order")
        c1, c2 = coords(a), coords(b)
        shift = translation(c1, c2, args.direction, args.gap)
        rows2 = [r.copy() for r in b["rows"]]

        # Translate positions in the second configuration only.
        pos = b["columns"]["pos"][0]
        for row in rows2:
            for j in range(3):
                row[pos+j] = f"{float(row[pos+j]) + shift[j]:.8f}"

        offsets = {}
        for field in fields:
            if field not in a["columns"]:
                raise ValueError(f"Cannot renumber {field}: property is absent")
            offset = id_offset(a, b, field)
            offsets[field] = offset
            col = b["columns"][field][0]
            for row in rows2:
                old = int(row[col])
                # Zero is retained as the conventional not-applicable value.
                if old > 0:
                    row[col] = str(old + offset)

        combined = a["rows"] + rows2
        # Check that positive identifiers from the two source configurations
        # occupy disjoint ranges. These identifiers repeat across atom records
        # belonging to the same molecule or nucleosome, so row-wise uniqueness
        # would be incorrect (site_id is the exception and is atom-unique).
        for field in fields:
            col = a["columns"][field][0]
            ids1 = {int(r[col]) for r in a["rows"] if int(r[col]) > 0}
            ids2 = {int(r[col]) for r in rows2 if int(r[col]) > 0}
            overlap = ids1.intersection(ids2)
            if overlap:
                raise ValueError(
                    f"Positive {field} identifiers still overlap between inputs: "
                    f"{sorted(overlap)[:10]}"
                )
        # site_id is expected to be unique for every atom record.
        if "site_id" in fields:
            col = a["columns"]["site_id"][0]
            all_site_ids = [int(r[col]) for r in combined if int(r[col]) > 0]
            if len(all_site_ids) != len(set(all_site_ids)):
                raise ValueError("Duplicate positive site_id values remain after merging")

        po.parent.mkdir(parents=True, exist_ok=True)
        with open(po, "w", encoding="utf-8", newline="\n") as out:
            out.write(f"{len(combined)}\n")
            out.write(a["comment"])
            for row in combined:
                out.write(" ".join(row) + "\n")

    except (OSError, ValueError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2

    print("Merge completed")
    print(f"  Atoms:       {a['natoms']:,} + {b['natoms']:,} = {len(combined):,}")
    print(f"  Direction:   {args.direction}")
    print(f"  Translation: ({shift[0]:.6f}, {shift[1]:.6f}, {shift[2]:.6f})")
    print(f"  Requested gap: {args.gap:g}")
    print("  ID offsets:")
    for field, offset in offsets.items():
        print(f"    {field}: +{offset}")
    print(f"  Output: {po}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
