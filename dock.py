# dock.py - blind docking with Vina (uses protein.pdbqt and ligand.pdbqt)

import subprocess

padding = 10   # extra space (angstroms) around the protein

# ---------- STEP 1: find the box that covers the whole protein ----------
xs, ys, zs = [], [], []
for line in open("protein.pdbqt"):
    if line.startswith("ATOM"):
        xs.append(float(line[30:38]))
        ys.append(float(line[38:46]))
        zs.append(float(line[46:54]))

center_x = (min(xs) + max(xs)) / 2
center_y = (min(ys) + max(ys)) / 2
center_z = (min(zs) + max(zs)) / 2
size_x = max(xs) - min(xs) + padding
size_y = max(ys) - min(ys) + padding
size_z = max(zs) - min(zs) + padding
print("Box center:", round(center_x, 1), round(center_y, 1), round(center_z, 1))
print("Box size  :", round(size_x), round(size_y), round(size_z))

# ---------- STEP 2: run Vina ----------
command = [
    "vina",
    "--receptor", "protein.pdbqt",
    "--ligand", "ligand.pdbqt",
    "--center_x", str(center_x), "--center_y", str(center_y), "--center_z", str(center_z),
    "--size_x", str(size_x), "--size_y", str(size_y), "--size_z", str(size_z),
    "--exhaustiveness", "16",
    "--num_modes", "10",
    "--out", "docked.pdbqt",
]
print("Running Vina... this can take several minutes")
subprocess.run(command, check=True)

# ---------- STEP 3: print the scores ----------
print("\nPose  Score (kcal/mol)")
pose = 0
for line in open("docked.pdbqt"):
    if line.startswith("REMARK VINA RESULT"):
        pose = pose + 1
        print(pose, "    ", line.split()[3])