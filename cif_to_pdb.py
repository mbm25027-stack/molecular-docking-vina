#!/usr/bin/env python3
"""
cif_to_pdb.py - convert mmCIF (.cif) structure files to PDB (.pdb) format.

Requires Biopython:   pip install biopython

Usage examples (run in a terminal, in the folder that holds your files):
    python cif_to_pdb.py 7mry.cif                      -> writes 7mry.pdb
    python cif_to_pdb.py 7mry.cif -o protein_A.pdb     -> choose the output name
    python cif_to_pdb.py 7mry.cif -c A                 -> keep only chain A
    python cif_to_pdb.py 7mry.cif -c A,B --no-water    -> chains A and B, no waters
    python cif_to_pdb.py 1abc.cif 2xyz.cif 7mry.cif    -> convert several files
"""

import argparse
import os
import sys

from Bio.PDB import MMCIFParser, PDBIO, Select


class FilterSelect(Select):
    """Decides which chains and residues are written to the PDB file."""

    def __init__(self, chains=None, remove_water=False, protein_only=False):
        self.chains = chains                # list of chain IDs, or None for all
        self.remove_water = remove_water
        self.protein_only = protein_only

    def accept_chain(self, chain):
        return self.chains is None or chain.id in self.chains

    def accept_residue(self, residue):
        hetflag = residue.id[0]             # " " = protein/nucleic, "W" = water, "H_xxx" = ligand
        if self.remove_water and hetflag == "W":
            return False
        if self.protein_only and hetflag != " ":
            return False
        return True


def convert(input_file, output_file, chains, remove_water, protein_only):
    """Convert one file. Returns True on success."""
    if not os.path.isfile(input_file):
        print(f"ERROR: file not found: {input_file}")
        return False

    parser = MMCIFParser(QUIET=True)
    name = os.path.splitext(os.path.basename(input_file))[0]
    try:
        structure = parser.get_structure(name, input_file)
    except Exception as err:
        print(f"ERROR: could not read {input_file} as mmCIF: {err}")
        return False

    # chains that exist in the file (first model only is written to PDB)
    available = [chain.id for chain in structure[0]]
    if chains is not None:
        missing = [c for c in chains if c not in available]
        if missing:
            print(f"ERROR: chain(s) {missing} not in {input_file}. Available: {available}")
            return False

    # PDB format can only store single-character chain IDs
    if any(len(cid) > 1 for cid in available if chains is None or cid in chains):
        print(f"ERROR: {input_file} has chain IDs longer than 1 character "
              f"({[c for c in available if len(c) > 1][:5]}...). "
              "The PDB format cannot hold them. Pick single-letter chains with -c, "
              "or keep the file in .cif format.")
        return False

    select = FilterSelect(chains, remove_water, protein_only)
    io = PDBIO()
    io.set_structure(structure[0])          # first model only
    io.save(output_file, select)

    # report what was written
    kept = {}
    for chain in structure[0]:
        if not select.accept_chain(chain):
            continue
        n_res = n_atoms = 0
        for residue in chain:
            if select.accept_residue(residue):
                n_res += 1
                n_atoms += len(residue)
        kept[chain.id] = (n_res, n_atoms)

    print(f"{input_file} -> {output_file}")
    for cid, (r, a) in kept.items():
        print(f"   chain {cid}: {r} residues, {a} atoms")
    if len(structure) > 1:
        print(f"   note: file has {len(structure)} models; only model 1 was written")
    return True


def main():
    ap = argparse.ArgumentParser(description="Convert mmCIF (.cif) files to PDB (.pdb).")
    ap.add_argument("inputs", nargs="+", help="one or more .cif files")
    ap.add_argument("-o", "--output", help="output file name (only with a single input file)")
    ap.add_argument("-c", "--chains", help="chains to keep, comma separated, e.g. A or A,B")
    ap.add_argument("--no-water", action="store_true", help="remove water molecules")
    ap.add_argument("--protein-only", action="store_true",
                    help="remove water, ligands and ions; keep only the polymer")
    args = ap.parse_args()

    if args.output and len(args.inputs) > 1:
        sys.exit("ERROR: -o can only be used with a single input file")

    chains = [c.strip() for c in args.chains.split(",")] if args.chains else None

    failed = 0
    for path in args.inputs:
        out = args.output or os.path.splitext(path)[0] + ".pdb"
        if not convert(path, out, chains, args.no_water, args.protein_only):
            failed += 1
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
