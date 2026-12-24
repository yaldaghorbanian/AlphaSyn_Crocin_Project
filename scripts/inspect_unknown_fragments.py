from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path

cif_file = Path("01_structures/raw/8A9L.cif")
cif = MMCIF2Dict(str(cif_file))

categories = [
    "_entity.",
    "_entity_poly.",
    "_entity_src_gen.",
    "_entity_src_nat.",
    "_pdbx_entity_src_syn.",
    "_chem_comp.",
]

for category in categories:
    print("\n" + "=" * 70)
    print(category)
    print("=" * 70)

    found = False

    for key, values in cif.items():
        if key.startswith(category):
            found = True

            print(f"\n{key}")

            if isinstance(values, list):
                unique_values = list(dict.fromkeys(values))
                for value in unique_values[:30]:
                    print(f"  {value}")

                if len(unique_values) > 30:
                    print(
                        f"  ... {len(unique_values) - 30} "
                        "additional unique values"
                    )
            else:
                print(f"  {values}")

    if not found:
        print("No entries found.")
