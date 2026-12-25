"""Issue #253: with -r, a ligand whose residue name is on the kept HETATM list
was kept in the receptor, so the pocket was built around it, not in its place."""
import math
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def pdb_atoms(path, resnumber, resname, chain):
    with open(path) as f:
        return [(float(line[30:38]), float(line[38:46]), float(line[46:54])) for line in f
                if line.startswith("HETATM") and line[17:20] == resname
                and line[21] == chain and int(line[22:26]) == resnumber]


def cif_atoms(path, resnumber, resname, chain):
    header, atoms = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("_atom_site."):
                header.append(line.strip()[len("_atom_site."):])
            elif line.startswith("HETATM"):
                fields = line.split()
                get = lambda name: fields[header.index(name)]
                if (get("label_comp_id") == resname and get("auth_seq_id") == str(resnumber)
                        and get("auth_asym_id") == chain):
                    atoms.append(tuple(float(get(axis)) for axis in ("Cartn_x", "Cartn_y", "Cartn_z")))
    return atoms


def vertices(path):
    with open(path) as f:
        return [tuple(float(x) for x in line.split()[5:8]) for line in f if line.startswith("ATOM")]


# TPO and BMT are on the kept HETATM list
@pytest.mark.parametrize("filename, resnumber, resname, chain, read_atoms", [
    ("1ATP.pdb", 197, "TPO", "E", pdb_atoms),
    ("1QNH.cif", 205, "BMT", "C", cif_atoms),
])
def test_explicit_ligand_on_kept_list_is_not_part_of_receptor(
        tmp_path, filename, resnumber, resname, chain, read_atoms):
    shutil.copy(os.path.join(SAMPLE, filename), tmp_path)
    result = subprocess.run([FPOCKET, "-f", filename, "-r", "%d:%s:%s" % (resnumber, resname, chain)],
                            cwd=str(tmp_path), capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-2000:]
    ligand = read_atoms(os.path.join(SAMPLE, filename), resnumber, resname, chain)
    assert ligand
    out = tmp_path / (filename.split(".")[0] + "_out") / "pockets"
    pocket = vertices(str(out / "pocket1_vert.pqr"))
    # the alpha spheres sit where the ligand is, not next to it (about 3.5 A before the fix)
    assert min(math.dist(v, a) for v in pocket for a in ligand) < 1.5
