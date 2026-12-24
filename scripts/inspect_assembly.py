from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path

cif_file = Path("01_structures/raw/8A9L.cif")
cif = MMCIF2Dict(str(cif_file))

categories = [
    "_pdbx_struct_assembly.",
    "_pdbx_struct_assembly_gen.",
    "_pdbx_struct_oper_list.",
]

for category in categories:

    print("\n" + "=" * 75)
    print(category)
    print("=" * 75)

    found = False

    for key, values in cif.items():

        if key.startswith(category):

            found = True
            print(f"\n{key}")

            if isinstance(values, list):

                for value in values:
                    print(f"  {value}")

            else:
                print(f"  {values}")

    if not found:
        print("No entries found.")
