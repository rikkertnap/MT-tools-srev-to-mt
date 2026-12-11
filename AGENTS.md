# Repository instructions for Codex and other coding assistants

## Project purpose

This repository contains a Python utility for validating and preparing
extended XYZ configurations produced by the SREV/AIGCPlus
nucleosome-chain workflow for use by the molecular-theory (MT) program.
Additional there is a Python utility to reorder an extended XYZ configuration.


The main program is:

-   `make_orient_com_IDs-sidechains.py`

Its responsibilities include validating histone atom identity, ordering,
and grouping, and generating MT auxiliary input files from a
configuration and nucleosome-center data.

The repair program is:
 
-   `reorder_histone_xyz.py`

This repository is part of a scientific research workflow. Prefer small,
reviewable, scientifically conservative changes.

## Scientific and representation context

The input structures represent nucleosome chains containing DNA beads
and histone protein atoms. The extended XYZ file carries metadata
including atom name, residue name, component, region, molecule ID,
residue ID, nucleosome ID, and global site ID.

For the current validator:

-   A histone protein chain is identified by
    `(nucleosome, molecule_id)`.
-   A residue is identified by `(nucleosome, molecule_id, residue_id)`.
-   Histone protein records are selected by `component=protein` and
    `region=histone`.
-   The order of records in the XYZ stream is meaningful and must be
    preserved.
-   `site_id` is the global atom identifier used by the conversion
    workflow.

Do not infer chain or residue identity from coordinates or from the
order of numeric IDs when the explicit metadata is available.

## Scope of validation

The current validation task is deliberately limited to the file
representation:

1.  atom names and residue identity;
2.  canonical atom ordering within each residue;
3.  contiguous grouping of all atoms belonging to a residue;
4.  correct association of residues with their protein chain;
5.  terminal `OXT` handling.

Do **not** describe this validator as checking MD quality, force-field
correctness, molecular geometry, bond lengths, angles, clashes, or
physical validity. Those are separate scientific checks and are outside
its present purpose.

A structurally plausible set of coordinates does not prove that the atom
records are in the required order. Conversely, a record-ordering failure
does not by itself imply that the coordinates or atom assignments are
wrong.

## Canonical amino-acid atom ordering

The Python dictionary `AA_ATOM_ORDER` in
`make_orient_com_IDs-sidechains.py` defines the effective atom order
expected in the XYZ file by the MT reader.

Important detail: the Fortran sequence definitions store `CA` before
`N`, but the MT reader swaps these two entries. Therefore the effective
order expected in the XYZ records begins:

``` text
N, CA, C, O, ...
```

When comparing Python and Fortran definitions, compare the **effective
order after reader-side transformations**, not merely the literal order
written in the Fortran array.

### Modified lysine: ALY

The current acetylated-lysine (`ALY`) sequence is:

``` text
N, CA, C, O, CB, CG, CD, CE, NZ, CH, OH, CH3
```

The corresponding Fortran sequence supplied for `ALY_seq` is:

``` fortran
ALY_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD ","CE ","NZ ","CH ", &
            "OH ","CH3"/)
```

The MT reader's `CA`/`N` swap means that this Fortran definition
corresponds to the effective XYZ order listed above.

Whenever an amino-acid type or modified residue is added or changed,
update and cross-check all relevant definitions:

-   Python `TYPE_MAP`;
-   Python `AA_ATOM_ORDER`;
-   the Fortran amino-acid type mapping;
-   the corresponding Fortran atom-sequence definition;
-   any reader-side reordering logic.

Do not silently assume that Python and Fortran remain synchronized.

## Terminal OXT convention

`OXT` is a terminal carboxyl oxygen and is not expected on every
residue.

-   It is permitted only on the last residue of a protein chain.
-   When present, it must be the final atom record in that terminal
    residue.
-   A complete production chain is expected to contain one terminal
    `OXT`.
-   Small, deliberately incomplete regression fragments may omit `OXT`;
    use the validator's `--allow-missing-oxt` option for those fragments
    only.

Do not add `OXT` to every residue's canonical base sequence in
`AA_ATOM_ORDER`. The validator handles it as a terminal-chain exception.

## Input and output conventions

### Extended XYZ input

The production input is an extended XYZ file with:

1.  first line: number of atom records;
2.  second line: extended-XYZ `Properties=...` declaration;
3.  subsequent lines: one atom record per line.

The conversion reader expects the required fields documented in
`README.md`, including coordinates and the metadata used to identify
atom, residue, chain, and nucleosome.

The small PRO regression examples are headerless fragments. Their
records use the same mixed-sites field arrangement as the production
records. Blank lines may be used to visually separate groups in a test
file, but grouping must be determined from identifiers, not blank lines.

### Conversion outputs

The conversion program generates MT auxiliary files including:

-   `types.in`
-   `segcm.in`
-   `nucl_orient.in`
-   `com.in`

It also estimates lattice dimensions from the conformation bounds.
Preserve the existing output conventions unless a requested change
explicitly requires otherwise.

## Development workflow

Before editing:

1.  Read the relevant Python and Fortran routines.
2.  Identify the current input format and downstream MT assumptions.
3.  State which behavior is changing and which behavior must remain
    unchanged.
4.  Prefer a minimal patch over a broad refactor.

After editing:

1.  Run Python syntax validation, for example:

    ``` bash
    python -m py_compile make_orient_com_IDs-sidechains.py
    ```

2.  Run the small PRO regression checks:

    ``` bash
    python make_orient_com_IDs-sidechains.py example/pro-sequence.xyz \
        --validate-only --allow-missing-oxt

    python make_orient_com_IDs-sidechains.py example/pro-sequence-corrected-test.xyz \
        --validate-only --allow-missing-oxt
    ```

3.  The deliberately misordered `pro-sequence.xyz` is expected to fail
    validation.

4.  The corrected `pro-sequence-corrected-test.xyz` is expected to pass
    validation.

5.  If the full production XYZ files are available, run validation-only
    on them and summarize the number and type of findings. Do not assume
    a production file is canonical merely because of its filename.

6.  Report the exact commands run and their outcomes. Do not claim that
    a test passed unless it was actually run.

The small PRO files are regression examples, not complete protein
chains. They do not contain terminal `OXT`, which is why the test
commands allow missing `OXT`.

## Validation behavior and error reporting

Keep validation failures explicit and actionable. For each finding,
report enough identifiers to locate the record, preferably:

-   nucleosome ID;
-   molecule/chain ID;
-   residue ID;
-   residue name;
-   expected atom sequence;
-   observed atom sequence;
-   whether the issue is ordering, composition, duplication, or
    non-contiguous grouping.

Do not silently reorder production XYZ records during validation.
Validation should report problems, not repair the source file. If a
repair/reordering feature is requested, implement it as a separate
explicit operation that writes a new output file and never overwrites
the original.

A validation-only run must not generate or modify MT conversion outputs.

## Regression-test cases to maintain

Keep small, hand-inspectable XYZ fixtures for at least:

-   a correctly ordered standard amino acid;
-   a deliberately misordered PRO residue;
-   the corrected version of that PRO residue;
-   a missing atom;
-   a duplicated atom name;
-   a non-contiguous residue group;
-   a terminal residue with `OXT`;
-   an internal residue without `OXT`;
-   an `ALY` residue with its complete canonical atom sequence.

When modifying the validator, add or update a small fixture that
exercises the new behavior. Prefer tests that isolate one failure mode
at a time.

## Coding conventions

-   Use Python standard-library functionality unless an additional
    dependency is justified.
-   Preserve compatibility with the Python version documented in
    `README.md`.
-   Keep atom names normalized consistently (for example, strip
    fixed-width Fortran-style padding before comparison).
-   Avoid changing record order or global `site_id` values unless the
    task explicitly requires it.
-   Keep parsing, validation, and conversion responsibilities separate
    where practical.
-   Do not hide validation errors behind broad exception handling.
-   Include concise comments for non-obvious scientific or format
    conventions.

## Scientific caution and communication

When reporting results:

-   Distinguish observations from assumptions.
-   Do not infer an MD or force-field error from an atom-ordering error
    alone.
-   Do not infer correct atom assignment solely from a successful
    ordering check.
-   State clearly when a check was not performed.
-   Preserve units in documentation and output descriptions; coordinates
    and lattice spacing in this workflow are in nanometers unless a file
    explicitly specifies otherwise.

## Scope discipline

This repository is a focused SREV-to-MT preparation and validation
utility. Do not independently expand it into a general
molecular-structure validator, alter the MT physical model, or change
the scientific interpretation of the simulation.

For substantial changes, first propose a short plan and identify
affected files. Make changes only within the requested scope, then
summarize the modifications, tests run, and any remaining limitations.
