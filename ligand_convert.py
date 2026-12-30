# ligand_convert.py - converts the ligand from .sdf to .pdbqt

from openbabel import pybel

pybel.ob.obErrorLog.SetOutputLevel(0)  # hide harmless warnings

ligand_file = "Conformer3D_COMPOUND_CID_2519.sdf"

ligand = next(pybel.readfile("sdf", ligand_file))   # read the sdf file
ligand.write("pdbqt", "ligand.pdbqt", overwrite=True)  # write the pdbqt file
print("Done: ligand.pdbqt written with", len(ligand.atoms), "atoms")