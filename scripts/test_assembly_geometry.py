from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path
import numpy as np

cif_file = Path("01_structures/raw/8A9L.cif")
cif = MMCIF2Dict(str(cif_file))

# --------------------------------------------------
# 1. Read transformation matrices and translation vectors
# --------------------------------------------------

operations = {}

for op_id in ["1", "2", "3"]:

    matrix = np.array([
        [
            float(cif[f"_pdbx_struct_oper_list.matrix[{i}][{j}]"][
                ["1", "2", "3"].index(op_id)
            ])
            for j in range(1, 4)
        ]
        for i in range(1, 4)
    ])

    vector = np.array([
        float(cif[f"_pdbx_struct_oper_list.vector[{i}]"][
            ["1", "2", "3"].index(op_id)
        ])
        for i in range(1, 4)
    ])

    operations[op_id] = (matrix, vector)


# --------------------------------------------------
# 2. Read atom coordinates and chain identifiers
# --------------------------------------------------

x = np.array(
    cif["_atom_site.Cartn_x"], dtype=float
)

y = np.array(
    cif["_atom_site.Cartn_y"], dtype=float
)

z = np.array(
    cif["_atom_site.Cartn_z"], dtype=float
)

coords = np.column_stack((x, y, z))

chains = np.array(cif["_atom_site.label_asym_id"])

# Only polymer chains A, B and C
polymer_chains = ["A", "B", "C"]

# --------------------------------------------------
# 3. Apply each operation
# --------------------------------------------------

print("\nASSEMBLY GEOMETRY")
print("=" * 65)

transformed = {}

for op_id, (rotation, translation) in operations.items():

    print(f"\nOperation {op_id}")

    for chain in polymer_chains:

        mask = chains == chain
        original = coords[mask]

        # Row-vector form of the coordinate transformation
        new_coords = original @ rotation.T + translation

        transformed[(op_id, chain)] = new_coords

        centroid = new_coords.mean(axis=0)

        print(
            f"Chain {chain}: "
            f"{len(new_coords)} atoms | "
            f"Centroid = {centroid.round(3)}"
        )


# --------------------------------------------------
# 4. Compare the three copies of Chain A
# --------------------------------------------------

print("\nCHAIN A: CENTROID DISPLACEMENTS")
print("=" * 65)

for op_a, op_b in [("1", "2"), ("1", "3"), ("2", "3")]:

    c1 = transformed[(op_a, "A")].mean(axis=0)
    c2 = transformed[(op_b, "A")].mean(axis=0)

    displacement = c2 - c1
    distance = np.linalg.norm(displacement)

    print(f"\nOperation {op_a} vs Operation {op_b}")
    print("Displacement vector:", displacement.round(3))
    print("Centroid distance:", round(distance, 3), "Å")


# --------------------------------------------------
# 5. Report bounding boxes for each copy
# --------------------------------------------------

print("\nCHAIN A: BOUNDING BOXES")
print("=" * 65)

for op_id in ["1", "2", "3"]:

    c = transformed[(op_id, "A")]

    print(f"\nOperation {op_id}")
    print("Minimum:", c.min(axis=0).round(3))
    print("Maximum:", c.max(axis=0).round(3))


print("\nGEOMETRY TEST COMPLETE")
