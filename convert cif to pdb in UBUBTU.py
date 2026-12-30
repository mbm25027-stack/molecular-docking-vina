# convert.py - 1ihm.cif  ->  PDB  ->  protein.pdbqt, and ligand .sdf -> ligand.pdbqt

from Bio.PDB import MMCIFParser, PDBIO
from openbabel import pybel

pybel.ob.obErrorLog.SetOutputLevel(0)  # hide harmless Open Babel warnings

# ---------- SETTINGS ----------
cif_file = "1ihm.cif"
ligand_file = "Conformer3D_COMPOUND_CID_176870.sdf"
chain = "A"

# ---------- PART 1: CIF -> PDB ----------
structure = MMCIFParser(QUIET=True).get_structure("protein", cif_file)
io = PDBIO()
io.set_structure(structure[0])        # [0] = first model only
io.save("protein_all.pdb")
print("Part 1: wrote protein_all.pdb")

# ---------- PART 2: keep only one chain ----------
chains = set()
for line in open("protein_all.pdb"):
    if line.startswith("ATOM"):
        chains.add(line[21])
print("Chains found:", sorted(chains))
if chain not in chains:
    print("Chain", chain, "is not in this file. Change the 'chain' setting.")
    raise SystemExit

atom_lines = []
for line in open("protein_all.pdb"):
    # line[16] is the 'alternate location' letter: keep only the first choice
    if line.startswith("ATOM") and line[21] == chain and line[16] in (" ", "A"):
        atom_lines.append(line)
open("protein_A.pdb", "w").writelines(atom_lines)
print("Part 2: kept", len(atom_lines), "atoms of chain", chain)

# ---------- PART 3: protein -> receptor PDBQT ----------
protein = next(pybel.readfile("pdb", "protein_A.pdb"))
protein.OBMol.AddHydrogens(False, True, 7.4)
protein.write("pdbqt", "protein.pdbqt", overwrite=True, opt={"r": None})
print("Part 3: protein.pdbqt written")

# ---------- PART 4: ligand -> ligand PDBQT ----------
ligand = next(pybel.readfile("sdf", ligand_file))
ligand.write("pdbqt", "ligand.pdbqt", overwrite=True)
print("Part 4: ligand.pdbqt written")