from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path
import numpy as np

cif = MMCIF2Dict(
    "01_structures/raw/8A9L.cif"
)

print("\nHELICAL ROTATION ANALYSIS")
print("=" * 60)

for op_index, op_id in enumerate(["1", "2", "3"]):

    R = np.array([
        [
            float(cif[
                f"_pdbx_struct_oper_list.matrix[{i}][{j}]"
            ][op_index])
            for j in range(1, 4)
        ]
        for i in range(1, 4)
    ])

    trace = np.trace(R)

    cos_theta = (trace - 1) / 2

    cos_theta = np.clip(
        cos_theta,
        -1.0,
        1.0
    )

    angle_rad = np.arccos(cos_theta)
    angle_deg = np.degrees(angle_rad)

    print(f"\nOperation {op_id}")
    print("Rotation matrix:")
    print(R)

    print(
        "Rotation angle:",
        round(angle_deg, 6),
        "degrees"
    )

    print(
        "Determinant:",
        round(np.linalg.det(R), 8)
    )

    print(
        "Orthogonality error:",
        np.linalg.norm(R.T @ R - np.eye(3))
    )

print("\nANALYSIS COMPLETE")
