from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from collections import defaultdict
from pathlib import Path
import numpy as np

cif = MMCIF2Dict(
    "01_structures/raw/8A9L.cif"
)

# --------------------------------------------------
# 1. Read atom information
# --------------------------------------------------

coords = np.column_stack([
    np.array(cif["_atom_site.Cartn_x"], dtype=float),
    np.array(cif["_atom_site.Cartn_y"], dtype=float),
    np.array(cif["_atom_site.Cartn_z"], dtype=float)
])

chains = np.array(cif["_atom_site.label_asym_id"])
resids = np.array(cif["_atom_site.auth_seq_id"])
resnames = np.array(cif["_atom_site.label_comp_id"])
elements = np.array(cif["_atom_site.type_symbol"])

# Heavy atoms only
heavy = np.isin(elements, ["C", "N", "O", "S", "P"])

# --------------------------------------------------
# 2. Group coordinates by chain
# --------------------------------------------------

chain_data = {}

for chain in ["A", "B", "C"]:

    mask = (chains == chain) & heavy

    chain_data[chain] = {
        "coords": coords[mask],
        "resids": resids[mask],
        "resnames": resnames[mask]
    }

# --------------------------------------------------
# 3. Calculate geometric properties
# --------------------------------------------------

print("\nISLAND POSITION ANALYSIS")
print("=" * 70)

for chain in ["A", "B", "C"]:

    xyz = chain_data[chain]["coords"]

    centroid = xyz.mean(axis=0)
    minimum = xyz.min(axis=0)
    maximum = xyz.max(axis=0)

    print(f"\nChain {chain}")
    print("Heavy atoms:", len(xyz))
    print("Centroid:", centroid.round(3))
    print("Bounding box minimum:", minimum.round(3))
    print("Bounding box maximum:", maximum.round(3))


# --------------------------------------------------
# 4. Residue-level contacts
# --------------------------------------------------

print("\nRESIDUE-LEVEL CONTACTS")
print("=" * 70)

A = chain_data["A"]["coords"]
B = chain_data["B"]["coords"]
C = chain_data["C"]["coords"]

for chain_name, fragment in [("B", B), ("C", C)]:

    print(f"\nChain A vs Chain {chain_name}")

    distances = np.linalg.norm(
        A[:, None, :] - fragment[None, :, :],
        axis=2
    )

    close_pairs = np.where(distances <= 4.5)

    contacts = defaultdict(int)

    A_resids = chain_data["A"]["resids"]
    F_resids = chain_data[chain_name]["resids"]

    for i, j in zip(*close_pairs):

        key = (
            A_resids[i],
            F_resids[j]
        )

        contacts[key] += 1

    for (a_res, f_res), count in sorted(
        contacts.items(),
        key=lambda x: (int(x[0][0]), int(x[0][1]))
    ):

        print(
            f"A residue {a_res} -- "
            f"{chain_name} residue {f_res}: "
            f"{count} atom-pair contacts"
        )

print("\nANALYSIS COMPLETE")
