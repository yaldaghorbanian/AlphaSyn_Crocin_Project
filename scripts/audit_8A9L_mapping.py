from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

# --------------------------------------------------
# 1. Locate project and input file
# --------------------------------------------------

PROJECT_ROOT = Path(__file__).resolve().parent.parent
CIF_FILE = PROJECT_ROOT / "01_structures" / "raw" / "8A9L.cif"

if not CIF_FILE.is_file():
    raise FileNotFoundError(CIF_FILE)

data = MMCIF2Dict(str(CIF_FILE))


def get_column(name):
    """Return a CIF column as a list."""
    value = data.get(name, [])
    return value if isinstance(value, list) else [value]


def clean(value):
    """Convert CIF missing-value markers into readable text."""
    if value in (".", "?"):
        return None
    return value


# --------------------------------------------------
# 2. Inspect atom-site records
# --------------------------------------------------

print("\n" + "=" * 75)
print("1. CHAIN MAPPING")
print("=" * 75)

columns = [
    "_atom_site.label_asym_id",
    "_atom_site.auth_asym_id",
    "_atom_site.label_entity_id",
]

for label, auth, entity in zip(
    *[get_column(c) for c in columns]
):
    print(f"Label chain: {label} | Auth chain: {auth} | Entity: {entity}")


# --------------------------------------------------
# 3. Unique residues per chain
# --------------------------------------------------

print("\n" + "=" * 75)
print("2. RESIDUE MAPPING")
print("=" * 75)

atom_columns = [
    "_atom_site.label_asym_id",
    "_atom_site.auth_asym_id",
    "_atom_site.label_entity_id",
    "_atom_site.label_seq_id",
    "_atom_site.auth_seq_id",
    "_atom_site.label_comp_id",
    "_atom_site.auth_comp_id",
]

atom_data = {
    col: get_column(col)
    for col in atom_columns
}

chains = sorted(set(atom_data["_atom_site.label_asym_id"]))

for chain in chains:

    print(f"\nCHAIN {chain}")
    print("-" * 60)

    seen = set()

    for i, label_chain in enumerate(
        atom_data["_atom_site.label_asym_id"]
    ):

        if label_chain != chain:
            continue

        residue = (
            atom_data["_atom_site.auth_asym_id"][i],
            atom_data["_atom_site.label_seq_id"][i],
            atom_data["_atom_site.auth_seq_id"][i],
            atom_data["_atom_site.label_comp_id"][i],
            atom_data["_atom_site.auth_comp_id"][i],
        )

        if residue not in seen:
            seen.add(residue)
            print(
                f"Auth chain={residue[0]:>3} | "
                f"Label seq={residue[1]:>4} | "
                f"Auth seq={residue[2]:>4} | "
                f"Label comp={residue[3]:>4} | "
                f"Auth comp={residue[4]:>4}"
            )


# --------------------------------------------------
# 4. Inspect water atom records
# --------------------------------------------------

print("\n" + "=" * 75)
print("3. WATER ATOM RECORDS")
print("=" * 75)

water_columns = [
    "_atom_site.label_asym_id",
    "_atom_site.auth_asym_id",
    "_atom_site.label_atom_id",
    "_atom_site.auth_atom_id",
    "_atom_site.label_comp_id",
    "_atom_site.auth_comp_id",
    "_atom_site.label_seq_id",
    "_atom_site.auth_seq_id",
    "_atom_site.Cartn_x",
    "_atom_site.Cartn_y",
    "_atom_site.Cartn_z",
    "_atom_site.occupancy",
]

water_data = {
    col: get_column(col)
    for col in water_columns
}

for i, chain in enumerate(water_data["_atom_site.label_asym_id"]):

    if chain == "D":

        print(
            " | ".join(
                f"{col.split('.')[-1]}={water_data[col][i]}"
                for col in water_columns
            )
        )


# --------------------------------------------------
# 5. Inspect polymer sequence scheme
# --------------------------------------------------

print("\n" + "=" * 75)
print("4. POLYMER SEQUENCE SCHEME")
print("=" * 75)

scheme_columns = [
    "_pdbx_poly_seq_scheme.asym_id",
    "_pdbx_poly_seq_scheme.entity_id",
    "_pdbx_poly_seq_scheme.seq_id",
    "_pdbx_poly_seq_scheme.mon_id",
    "_pdbx_poly_seq_scheme.auth_seq_num",
    "_pdbx_poly_seq_scheme.pdb_strand_id",
]

scheme_data = {
    col: get_column(col)
    for col in scheme_columns
}

if scheme_data[scheme_columns[0]]:

    for i, chain in enumerate(scheme_data[scheme_columns[0]]):

        if chain == "A":

            print(
                f"Label chain={chain} | "
                f"Entity={scheme_data[scheme_columns[1]][i]} | "
                f"Sequence position={scheme_data[scheme_columns[2]][i]} | "
                f"Residue={scheme_data[scheme_columns[3]][i]} | "
                f"Author position={scheme_data[scheme_columns[4]][i]} | "
                f"Author chain={scheme_data[scheme_columns[5]][i]}"
            )

else:
    print("Polymer sequence scheme not available.")


print("\n" + "=" * 75)
print("AUDIT COMPLETE — NO STRUCTURE MODIFICATION")
print("=" * 75)
