
#!/usr/bin/env python3

import argparse
import math
from pathlib import Path


# ------------------------------------------------------------
# Type mapping for the MT input
# ------------------------------------------------------------

TYPE_MAP = {
    "A": 1, "ALA": 2, "ARG": 3, "ASN": 4, "ASP": 5,
    "C": 6, "CYS": 7, "G": 8, "GLN": 9, "GLU": 10,
    "GLY": 11, "HIS": 12, "ILE": 13, "LEU": 14,
    "LYS": 15, "MET": 16, "P": 17, "PHE": 18,
    "PRO": 19, "S": 20, "SER": 21, "T": 22,
    "THR": 23, "TYR": 24, "VAL": 25 , "ALY" :26
}


# ------------------------------------------------------------
# Canonical histone atom sequences used by the MT reader
# ------------------------------------------------------------
# The Fortran table stores CA before N, but the MT reader swaps
# these two entries. Therefore the effective XYZ order checked here
# is N, CA, C, O, ... . OXT is handled separately because it is
# present only on the terminal residue of each protein chain.

AA_ATOM_ORDER = {
    "ALA": ["N", "CA", "C", "O", "CB"],
    "ARG": ["N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"],
    "ASN": ["N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"],
    "ASP": ["N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"],
    "CYS": ["N", "CA", "C", "O", "CB", "SG"],
    "GLN": ["N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"],
    "GLU": ["N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"],
    "GLY": ["N", "CA", "C", "O"],
    "HIS": ["N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"],
    "ILE": ["N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"],
    "LEU": ["N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"],
    "LYS": ["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"],
    "MET": ["N", "CA", "C", "O", "CB", "CG", "SD", "CE"],
    "PHE": ["N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "PRO": ["N", "CA", "C", "O", "CB", "CG", "CD"],
    "SER": ["N", "CA", "C", "O", "CB", "OG"],
    "THR": ["N", "CA", "C", "O", "CB", "OG1", "CG2"],
    "TYR": ["N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"],
    "VAL": ["N", "CA", "C", "O", "CB", "CG1", "CG2"],
    # Acetyl-lysine atom order; keep synchronized with ALY_seq in dict_mod.f90.
    "ALY": ["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ", "CH", "OH", "CH3"],
}


def validate_histone_atom_order(records, require_oxt=True, verbose=True):
    """Validate histone residue grouping and atom order in the XYZ stream.

    Checks only record identity/grouping/order, not coordinate geometry.
    A protein chain is identified by (nucleosome, molecule_id). Residues
    are examined in the order in which they occur in the XYZ file.

    OXT is allowed only as the final atom of the final residue in a chain.
    With require_oxt=True, every chain must have one terminal OXT.
    """
    from collections import OrderedDict

    errors = []
    protein = [r for r in records
               if r["component"].lower() == "protein"
               and r["region"].lower() == "histone"]

    if not protein:
        msg = "No histone protein records found; atom-order validation was not performed."
        if verbose:
            print("\nWARNING: " + msg)
        return {"ok": False, "errors": [msg], "nchains": 0, "nresidues": 0}

    # First verify that each residue occurs as one uninterrupted block.
    residue_key = lambda r: (r["nucleosome"], r["molecule_id"], r["residue_id"])
    seen_residues = set()
    previous_key = None
    for r in protein:
        key = residue_key(r)
        if key != previous_key:
            if key in seen_residues:
                errors.append(
                    f"Residue block is split/non-contiguous: nucleosome={key[0]}, "
                    f"molecule={key[1]}, residue_id={key[2]}"
                )
            seen_residues.add(key)
            previous_key = key

    # Preserve first-appearance order for chains and residues.
    chains = OrderedDict()
    for r in protein:
        chain_key = (r["nucleosome"], r["molecule_id"])
        chains.setdefault(chain_key, OrderedDict())
        key = residue_key(r)
        chains[chain_key].setdefault(key, []).append(r)

    nresidues = 0
    n_oxt = 0
    for chain_key, residue_groups in chains.items():
        residues = list(residue_groups.items())
        if not residues:
            continue
        for i, (rkey, atoms) in enumerate(residues):
            nresidues += 1
            nuc, mol, resid = rkey
            residue_names = {a["residue_name"].strip().upper() for a in atoms}
            if len(residue_names) != 1:
                errors.append(
                    f"Inconsistent residue_name within group: nucleosome={nuc}, "
                    f"molecule={mol}, residue_id={resid}: {sorted(residue_names)}"
                )
                continue
            resname = next(iter(residue_names))
            observed = [a["atom_name"].strip() for a in atoms]
            terminal = (i == len(residues) - 1)

            if len(observed) != len(set(observed)):
                errors.append(
                    f"Duplicate atom name(s): nucleosome={nuc}, molecule={mol}, "
                    f"residue_id={resid} {resname}: {observed}"
                )

            if resname not in AA_ATOM_ORDER:
                errors.append(
                    f"Unsupported residue type {resname}: nucleosome={nuc}, "
                    f"molecule={mol}, residue_id={resid}. Add its canonical atom "
                    f"sequence before using this residue in MT."
                )
                continue

            expected = list(AA_ATOM_ORDER[resname])
            if terminal and observed == expected + ["OXT"]:
                n_oxt += 1
                continue
            if not terminal and observed == expected:
                continue
            if terminal and observed == expected and not require_oxt:
                continue

            # Report missing/extra atoms separately from ordering mismatch.
            observed_without_oxt = [a for a in observed if a != "OXT"]
            if set(observed_without_oxt) != set(expected) or len(observed_without_oxt) != len(expected):
                errors.append(
                    f"Atom composition mismatch: nucleosome={nuc}, molecule={mol}, "
                    f"residue_id={resid} {resname}; expected={expected}"
                    f"{' + OXT (terminal)' if terminal and require_oxt else ''}; "
                    f"observed={observed}"
                )
            else:
                errors.append(
                    f"Atom ordering mismatch: nucleosome={nuc}, molecule={mol}, "
                    f"residue_id={resid} {resname}; expected={expected}"
                    f"{' + OXT' if terminal else ''}; observed={observed}"
                )

            if "OXT" in observed and not terminal:
                errors.append(
                    f"OXT occurs on a nonterminal residue: nucleosome={nuc}, "
                    f"molecule={mol}, residue_id={resid} {resname}"
                )

        # Explicitly ensure exactly one OXT at chain end, if requested.
        terminal_atoms = [a["atom_name"].strip() for a in residues[-1][1]]
        chain_oxt_count = sum(
            a["atom_name"].strip() == "OXT"
            for _, group in residues for a in group
        )
        if require_oxt and chain_oxt_count != 1:
            errors.append(
                f"Chain must contain exactly one OXT on its terminal residue: "
                f"nucleosome={chain_key[0]}, molecule={chain_key[1]}, "
                f"found {chain_oxt_count}; terminal atoms={terminal_atoms}"
            )

    result = {
        "ok": len(errors) == 0,
        "errors": errors,
        "nchains": len(chains),
        "nresidues": nresidues,
        "noxt": n_oxt,
    }

    if verbose:
        print("\nHistone atom-order/grouping validation:")
        print(f"  Protein chains:  {result['nchains']}")
        print(f"  Residue groups:  {result['nresidues']}")
        print(f"  Terminal OXT:    {result['noxt']}")
        if result["ok"]:
            print("  RESULT: PASS")
        else:
            print(f"  RESULT: FAIL ({len(errors)} issue(s))")
            for number, error in enumerate(errors, 1):
                print(f"  {number:4d}. {error}")
    return result


# ------------------------------------------------------------
# Geometry
# ------------------------------------------------------------

def distance(p, q):
    return math.sqrt(sum((x - y)**2 for x, y in zip(p, q)))


def equilateralness(a, b, c):
    """
    Ratio of the area of a triangle to the area of an
    equilateral triangle having the same perimeter.
    A value of 1 corresponds to an equilateral triangle.
    """
    perimeter = a + b + c

    if perimeter <= 0:
        return 0.0

    s = perimeter / 2.0
    e = perimeter / 3.0

    numerator = (s - a) * (s - b) * (s - c)
    denominator = (s - e)**3

    if numerator <= 0 or denominator <= 0:
        return 0.0

    return math.sqrt(numerator / denominator)


def find_orientation_atoms(histone_atoms, center_xyz):
    """
    histone_atoms: list of dictionaries containing:
        id   : global atom ID (site_id)
        xyz  : Cartesian coordinates

    Returns three global atom IDs:
        1. Atom closest to the nucleosome center
        2. Atom farthest from atom 1
        3. Atom maximizing triangle equilateralness
    """

    if len(histone_atoms) < 3:
        raise ValueError("At least three histone alpha carbons are required.")

    coords = [atom["xyz"] for atom in histone_atoms]
    global_ids = [atom["id"] for atom in histone_atoms]

    # First point: closest atom to the nucleosome center
    idx_com = min(
        range(len(coords)),
        key=lambda i: distance(coords[i], center_xyz)
    )

    # Second point: farthest atom from the first point
    idx_max = max(
        (i for i in range(len(coords)) if i != idx_com),
        key=lambda i: distance(coords[i], coords[idx_com])
    )

    # Third point: maximize equilateralness.
    # Exclude the first and second points.
    best_score = -1.0
    idx_equil = None

    for i in range(len(coords)):
        if i == idx_com or i == idx_max:
            continue

        a = distance(coords[idx_com], coords[idx_max])
        b = distance(coords[idx_com], coords[i])
        c = distance(coords[idx_max], coords[i])

        score = equilateralness(a, b, c)

        if score > best_score:
            best_score = score
            idx_equil = i

    if idx_equil is None:
        raise ValueError("Could not determine the third orientation atom.")

    return (
        global_ids[idx_com],
        global_ids[idx_max],
        global_ids[idx_equil],
        best_score
    )


def find_overall_com_and_orientation(centers, orientation_ids):
    """
    Calculate the overall COM as the arithmetic mean of
    the individual nucleosome centers.

    Find the nucleosome center closest to the overall COM
    and return its orientation triplet.

    Parameters
    ----------
    centers : dict
        {nucleosome_id: (x, y, z)}

    orientation_ids : dict
        {nucleosome_id: (id_com, id_max, id_equil)}

    Returns
    -------
    overall_com : tuple
        Overall center of the conformation.

    closest_nucl : int
        Nucleosome ID closest to the overall COM.

    orientation_triplet : tuple
        Global atom IDs defining its orientation.
    """

    nucl_ids = sorted(centers.keys())
    nnucl = len(nucl_ids)

    if nnucl == 0:
        raise ValueError("No nucleosome centers available.")

    # Overall COM: arithmetic mean of nucleosome centers
    overall_com = tuple(
        sum(centers[n][k] for n in nucl_ids) / nnucl
        for k in range(3)
    )

    # Find the nucleosome center closest to the overall COM
    closest_nucl = min(
        nucl_ids,
        key=lambda n: distance(centers[n], overall_com)
    )

    orientation_triplet = orientation_ids[closest_nucl]

    return overall_com, closest_nucl, orientation_triplet


def find_configuration_com(records):
    """Return the unweighted center of all site coordinates in records."""
    if not records:
        raise ValueError("No atom records available for configuration COM.")

    nrecords = len(records)
    return tuple(
        sum(record["xyz"][axis] for record in records) / nrecords
        for axis in range(3)
    )


def count_dna_content(records):
    """Return the number of distinct DNA base pairs and DNA records."""
    dna_records = [record for record in records if record["component"].lower() == "dna"]
    base_pairs = {
        (record["nucleosome"], record["bp"])
        for record in dna_records
        if record.get("bp") is not None
    }
    return len(base_pairs), len(dna_records)


# ------------------------------------------------------------
# Read extended XYZ files
# ------------------------------------------------------------

def read_sites_xyz(filename):
    """
    Read the extended XYZ source file.

    The original record order is preserved.
    Global atom IDs are taken from the site_id field.
    """

    with open(filename, "r") as f:
        first_line = f.readline()
        try:
            natoms = int(first_line.strip())
        except ValueError:
            # Compact validation-fragment format: one atom per line, no
            # XYZ count/header. This is intended for small hand-inspected
            # regression files such as pro-sequence.xyz.
            f.seek(0)
            records = []
            for line_number, line in enumerate(f, start=1):
                if not line.strip():
                    continue
                fields = line.split()
                if len(fields) < 16:
                    raise ValueError(
                        f"{filename}:{line_number}: expected at least 16 columns "
                        "in headerless validation-fragment format"
                    )
                records.append({
                    "species": fields[0],
                    "xyz": tuple(float(fields[j]) for j in (1, 2, 3)),
                    "id": int(fields[4]),
                    "atom_name": fields[5],
                    "residue_name": fields[6],
                    "component": fields[7],
                    "region": fields[8],
                    "molecule_id": int(fields[9]),
                    "residue_id": int(fields[10]),
                    "bp": int(fields[12]) if len(fields) > 12 else None,
                    "nucleosome": int(fields[13]),
                })
            if not records:
                raise ValueError("No atom records found in input XYZ file.")
            return records

        header = f.readline()

        properties = []
        for item in header.split():
            if item.startswith("Properties="):
                properties = item.split("=", 1)[1].split(":")
                break

        #print("properties=",properties)

        if not properties:
            raise ValueError("Could not find Properties in XYZ header.")

        # Determine the starting column of each property.
        columns = {}
        col = 0
        i = 0

        while i < len(properties):
            name = properties[i]
            count = int(properties[i + 2])
            columns[name] = col
            col += count
            i += 3

        required = [
            "species", "pos", "site_id", "atom_name", "residue_name",
            "component", "region", "nucleosome", "molecule_id", "residue_id"
        ]
        #print("columns=",columns)

        for name in required:
            if name not in columns:
                raise ValueError(f"Missing XYZ property: {name}")

        records = []

        for line_number, line in enumerate(f, start=3):
            if not line.strip():
                continue

            fields = line.split()

            species = fields[columns["species"]]
            xcol = columns["pos"]
            xyz = tuple(float(fields[xcol + j]) for j in range(3))

            record = {
                "species": species,
                "xyz": xyz,
                "id": int(fields[columns["site_id"]]),
                "atom_name": fields[columns["atom_name"]],
                "residue_name": fields[columns["residue_name"]],  # ADD THIS
                "component": fields[columns["component"]],
                "region": fields[columns["region"]],
                "nucleosome": int(fields[columns["nucleosome"]]),
                "molecule_id" : int(fields[columns["molecule_id"]]),
                "residue_id": int(fields[columns["residue_id"]])
            }

            if "bp" in columns:
                record["bp"] = int(fields[columns["bp"]])
            else:
                record["bp"] = None

            records.append(record)

    if len(records) != natoms:
        raise ValueError(
            f"XYZ header specifies {natoms} atoms, "
            f"but {len(records)} records were read."
        )

    return records


def read_centers_xyz(filename):
    """
    Read nucleosome centers.

    The nucleosome ID is taken from the first field.
    Returns a dictionary: nucleosome ID -> (x, y, z).
    """

    centers = {}

    with open(filename, "r") as f:
        nnucl = int(f.readline().strip())
        f.readline()  # Extended XYZ header
        f.readline()  # Extended XYZ header third line 

        for line in f:
            if not line.strip():
                continue

            fields = line.split()

            nucl_id = int(fields[0])
            xyz = tuple(float(fields[i]) for i in range(1, 4))

            if nucl_id in centers:
                raise ValueError(f"Duplicate nucleosome ID: {nucl_id}")

            centers[nucl_id] = xyz

    if len(centers) != nnucl:
        raise ValueError(
            f"Center file specifies {nnucl} nucleosomes, "
            f"but {len(centers)} centers were read."
        )

    return centers

# ------------------------------------------------------------
# lattice dimension estimatation 
# ------------------------------------------------------------

def estimate_lattice_dimensions(records, delta=0.65, padding=5):
    """
    Calculate the spatial extent of the complete conformation
    and estimate the lattice dimensions.

    Parameters
    ----------
    records : list of dictionaries
        All atom records, each containing an xyz coordinate.

    delta : float
        Lattice spacing in nm. Default = 0.65 nm.

    padding : int
        Additional lattice points. Default = 5.

    Returns
    -------
    bounds : dict
        Minimum and maximum coordinates.

    lengths : tuple
        Spatial extents (Lx, Ly, Lz).

    dimensions : tuple
        Estimated lattice dimensions (nx, ny, nz).
    """

    if delta <= 0:
        raise ValueError("Lattice spacing delta must be positive.")

    if not records:
        raise ValueError("No atom coordinates available.")

    x = [r["xyz"][0] for r in records]
    y = [r["xyz"][1] for r in records]
    z = [r["xyz"][2] for r in records]

    xmin, xmax = min(x), max(x)
    ymin, ymax = min(y), max(y)
    zmin, zmax = min(z), max(z)

    Lx = xmax - xmin
    Ly = ymax - ymin
    Lz = zmax - zmin

    nx = math.ceil(Lx / delta + padding)
    ny = math.ceil(Ly / delta + padding)
    nz = math.ceil(Lz / delta + padding)

    bounds = {
        "xmin": xmin, "xmax": xmax,
        "ymin": ymin, "ymax": ymax,
        "zmin": zmin, "zmax": zmax
    }

    return bounds, (Lx, Ly, Lz), (nx, ny, nz)


def make_dict_atom_id_to_segment_id(records):
    """
        Makes a dictonairy mapping the global atom ID to segment ID .
    
        input
        ----------
        records : list of dictionaries
            All atom records, each containing an xyz coordinates
    
        Returns 
        atom_id_to_segment_id : dict
            {global_atom_id: segment_id}

    """  
    atom_id_to_segment_id = {}

    segment_id = 0

    for record in records:
        is_dna = record["component"] == "DNA"

        is_alpha_carbon = (
            record["component"] == "protein"
            and record["region"] == "histone"
            and record["atom_name"] == "CA"
        )

        if is_dna or is_alpha_carbon:
            segment_id += 1
            atom_id_to_segment_id[record["id"]] = segment_id

    return  atom_id_to_segment_id

# ------------------------------------------------------------
# Main conversion
# ------------------------------------------------------------

def convert(input_xyz, centers_xyz, output_dir,delta=0.65, padding=5):
   
    print("padding=",padding)
    

    output_dir = Path(output_dir)

    records = read_sites_xyz(input_xyz)

    validation = validate_histone_atom_order(records, require_oxt=True)
    if not validation["ok"]:
        raise ValueError(
            "Histone atom-order/grouping validation failed. "
            "No MT conversion files were written. Fix the XYZ input first."
        )

    centers = read_centers_xyz(centers_xyz)
    output_dir.mkdir(parents=True, exist_ok=True)
    atom_id_to_segment_id = make_dict_atom_id_to_segment_id(records)

    total_atoms = len(records)
    dna_base_pairs, dna_elements = count_dna_content(records)

    total_AAs = len({
        (record["molecule_id"], record["residue_id"])
        for record in records
        if record["component"] == "protein"
        and record["region"] == "histone"
    })

    # Check that global atom IDs are unique.
    ids = [record["id"] for record in records]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate global atom IDs in source XYZ.")


    # --------------------------------------------------------
    # 1. Write types.in using the original one-bead-per-AA
    #    representation. Preserve DNA and histone CA records.
    # --------------------------------------------------------

    with open(output_dir / "types.in", "w") as ftypes:

        for record in records:

            if record["component"] == "DNA":
                label = record["species"].rsplit("_", 1)[-1]

            elif (
                record["component"] == "protein"
                and record["region"] == "histone"
                and record["atom_name"] == "CA"
            ):
                label = record["residue_name"]

            else:
                continue

            # print("label:",label)

            if label not in TYPE_MAP:
                raise ValueError(
                    f"Unknown particle type: {label}"
                )

            ftypes.write(f"{TYPE_MAP[label]:3d} {label}\n")



    # --------------------------------------------------------
    # 2. Group histone alpha carbons by nucleosome
    # --------------------------------------------------------

    histones = {}

    for record in records:

        if (
            record["component"] == "protein"
            and record["region"] == "histone"
            and record["atom_name"] == "CA"
        ):
            nucl_id = record["nucleosome"]
            histones.setdefault(nucl_id, []).append(record)

    # --------------------------------------------------------
    # 3. Generate segcm.in and nucl_orient.in
    # --------------------------------------------------------

    orientation_ids = {} # use for determine/booking the global com 
    orientation_atom_ids= [0]*3

    nucl_ids = sorted(centers.keys())


    with open(output_dir / "segcm.in", "w") as fseg, \
         open(output_dir / "nucl_orient.in", "w") as forient:

        for nucl_id in nucl_ids:

            if nucl_id not in histones:
                raise ValueError(
                    f"No histone alpha carbons found for nucleosome {nucl_id}"
                )

            center_xyz = centers[nucl_id]
            histone_atoms = histones[nucl_id]
            id_com, id_max, id_equil, score =  find_orientation_atoms(histone_atoms, center_xyz)

            orientation_atom_ids =  id_com, id_max, id_equil
            orientation_segment_id = [atom_id_to_segment_id[atom_id] for atom_id in orientation_atom_ids]

            id_com, id_max, id_equil = orientation_segment_id

            # For obtain the global com 
            orientation_ids[nucl_id] = (
                id_com, id_max, id_equil
            )
            
            # Global atom IDs, not local histone-array indices.
            fseg.write(f"{id_com:10d}\n")

            forient.write(
                f"{id_com:10d}{id_max:10d}{id_equil:10d}\n"
            )

            print(
                f"Nucleosome {nucl_id:3d}: "
                f"segcm = {id_com}, "
                f"orientation = ({id_com}, {id_max}, {id_equil}), "
                f"equilateralness = {score:.6f}"
            )



    # --------------------------------------------------------
    # 4. Overall COM and orientation of central nucleosome
    # --------------------------------------------------------

    overall_com, closest_nucl, central_orientation = (
        find_overall_com_and_orientation(centers, orientation_ids)
    )

    configuration_com = find_configuration_com(records)

    print("\nWhole-configuration COM (unweighted mean of all site coordinates):")
    print(f"  x = {configuration_com[0]:.6f}")
    print(f"  y = {configuration_com[1]:.6f}")
    print(f"  z = {configuration_com[2]:.6f}")

    print("\nOverall conformation COM:")
    print(f"  x = {overall_com[0]:.6f}")
    print(f"  y = {overall_com[1]:.6f}")
    print(f"  z = {overall_com[2]:.6f}")

    print(f"\nNucleosome closest to overall COM: {closest_nucl}")

    print("Orientation triplet (global atom IDs):")
    print(
        f"{central_orientation[0]} "
        f"{central_orientation[1]} "
        f"{central_orientation[2]}"
    )

    with open(output_dir / "com.in", "w") as f:
        f.write(
            f"{overall_com[0]:15.5E}"
            f"{overall_com[1]:15.5E}"
            f"{overall_com[2]:15.5E}\n"
        )


    # --------------------------------------------------------
    # 5. Estimate lattice dimensions
    # --------------------------------------------------------

    # delta = 0.65       # lattice spacing in nm
    # padding = 5        # additional lattice points

    bounds, lengths, dimensions = estimate_lattice_dimensions(
        records, delta=delta, padding=padding
    )

    nx, ny, nz = dimensions
    Lx, Ly, Lz = lengths

    print("\nConformation spatial extent (nm):")
    print(f"  x: min = {bounds['xmin']:.3f}, "
          f"max = {bounds['xmax']:.3f}, Lx = {Lx:.3f}")
    print(f"  y: min = {bounds['ymin']:.3f}, "
          f"max = {bounds['ymax']:.3f}, Ly = {Ly:.3f}")
    print(f"  z: min = {bounds['zmin']:.3f}, "
          f"max = {bounds['zmax']:.3f}, Lz = {Lz:.3f}")

    print("\nEstimated lattice dimensions:")
    print(f"  delta  = {delta:.3f} nm")
    print(f"  padding = {padding}")
    print(f"  nx = {nx}")
    print(f"  ny = {ny}")
    print(f"  nz = {nz}")

    print("\nConversion completed.")
    print(f"Number of atoms:       {total_atoms}")
    print(f"Number of amino acids: {total_AAs}")
    print(f"Number of DNA base pairs: {dna_base_pairs}")
    print(f"Number of DNA elements:   {dna_elements}")
    print(f"Number of nucleosomes: {len(nucl_ids)}")
    print(f"Number of chain elements: {dna_elements+total_AAs}")
        
    print(f"Output directory:      {output_dir}")



# ------------------------------------------------------------
# Command-line interface
# ------------------------------------------------------------

if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Convert extended XYZ to MT input files and validate histone atom ordering."
    )

    parser.add_argument("input_xyz", help="Extended XYZ particle file or compact validation fragment")
    parser.add_argument("centers_xyz", nargs="?",
                        help="Nucleosome centers XYZ file (not needed with --validate-only)")
    parser.add_argument("--validate-only", action="store_true",
                        help="Only validate atom ordering/grouping; do not generate MT files")
    parser.add_argument("--allow-missing-oxt", action="store_true",
                        help="Allow terminal residues without OXT (useful for small test fragments)")
    parser.add_argument("--delta", type=float, default=0.65,
                        help="Lattice spacing in nm (default: 0.65)")
    parser.add_argument("--padding", type=int, default=5,
                        help="Additional lattice points (default: 5)")
    parser.add_argument("-o", "--output", default="MT_input",
                        help="Output directory (default: MT_input)")

    args = parser.parse_args()

    print("args.padding=",args.padding)

    if args.validate_only:
        records = read_sites_xyz(args.input_xyz)
        result = validate_histone_atom_order(
            records, require_oxt=not args.allow_missing_oxt
        )
        if not result["ok"]:
            raise SystemExit(1)
    else:
        if args.centers_xyz is None:
            parser.error("centers_xyz is required unless --validate-only is used")
        if args.allow_missing_oxt:
            parser.error("--allow-missing-oxt is available only with --validate-only")
        convert(args.input_xyz, args.centers_xyz, args.output,
                delta=args.delta, padding=args.padding)
