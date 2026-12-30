# protein_convert.py - converts the protein from .pdb to .pdbqt (rigid receptor)

from openbabel import pybel

pybel.ob.obErrorLog.SetOutputLevel(0)

protein_file = "HBc149_GII4_MEV_dimer.pdb"

protein = next(pybel.readfile("pdb", protein_file))
protein.OBMol.AddHydrogens(False, True, 7.4)   # add hydrogens at pH 7.4
protein.write("pdbqt", "protein.pdbqt", overwrite=True, opt={"r": None})  # r = rigid
print("Done: protein.pdbqt written with", len(protein.atoms), "atoms")