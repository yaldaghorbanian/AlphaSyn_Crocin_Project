
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from collections import defaultdict, Counter

CIF_FILE = "01_structures/raw/8A9L.cif"

data = MMCIF2Dict(CIF_FILE)


def values(category):
    """Return a CIF field as a list."""
    result = data.get(category, [])
    return result if isinstance(result, list) else [result]


def show_category(title, fields):
    print(f"\n{'=' * 75}")
    print(title)
    print("=" * 75)

    for field in fields:
        vals = values(field)
        print(f"\n{field}")

        if not vals:
            print("  NOT PRESENT")
        else:
            for value in vals:
                print(f"  {value}")


# --------------------------------------------------
# 1. Entry information
# --------------------------------------------------

show_category(
    "1. ENTRY INFORMATION",
    [
        "_entry.id",
        "_struct.title",
        "_exptl.method",
        "_em_3d_reconstruction.resolution",
        "_refine.ls_d_res_high",
    ],
)


# --------------------------------------------------
# 2. Entity information
# --------------------------------------------------

show_category(
    "2. ENTITY INFORMATION",
    [
        "_entity.id",
        "_entity.type",
        "_entity.pdbx_description",
        "_entity_poly.entity_id",
        "_entity_poly.type",
        "_entity_poly.pdbx_seq_one_letter_code_can",
        "_entity_poly.pdbx_strand_id",
    ],
)


# --------------------------------------------------
# 3. Structural asymmetry mapping
# --------------------------------------------------

show_category(
    "3. CHAIN TO ENTITY MAPPING",
    [
        "_struct_asym.id",
        "_struct_asym.entity_id",
    ],
)


# --------------------------------------------------
# 4. Atom-level analysis
# --------------------------------------------------

atom_fields = [
    "_atom_site.group_PDB",
    "_atom_site.id",
    "_atom_site.type_symbol",
    "_atom_site.label_atom_id",
    "_atom_site.label_comp_id",
    "_atom_site.label_asym_id",
    "_atom_site.auth_asym_id",
    "_atom_site.label_entity_id",
    "_atom_site.label_seq_id",
    "_atom_site.auth_seq_id",
    "_atom_site.pdbx_PDB_model_num",
    "_atom_site.occupancy",
    "_atom_site.B_iso_or_equiv",
    "_atom_site.label_alt_id",
]

columns = {field: values(field) for field in atom_fields}

n_atoms = len(columns["_atom_site.id"])

print(f"\n{'=' * 75}")
print("4. ATOM-LEVEL SUMMARY")
print("=" * 75)
print(f"Total atom-site records: {n_atoms}")

# Check whether all atom-site columns have matching lengths.
for field, column in columns.items():
    if column and len(column) != n_atoms:
        raise ValueError(
            f"Column length mismatch: {field} "
            f"({len(column)} vs {n_atoms})"
        )

chain_stats = defaultdict(lambda: {
    "atoms": 0,
    "residues": set(),
    "residue_names": Counter(),
    "elements": Counter(),
    "record_types": Counter(),
    "models": set(),
})

for i in range(n_atoms):
    chain = columns["_atom_site.label_asym_id"][i]
    auth_chain = columns["_atom_site.auth_asym_id"][i]
    entity = columns["_atom_site.label_entity_id"][i]
    residue_name = columns["_atom_site.label_comp_id"][i]
    residue_number = columns["_atom_site.label_seq_id"][i]
    atom_name = columns["_atom_site.label_atom_id"][i]
    element = columns["_atom_site.type_symbol"][i]
    record_type = columns["_atom_site.group_PDB"][i]
    model = columns["_atom_site.pdbx_PDB_model_num"][i]

    stats = chain_stats[chain]
    stats["atoms"] += 1
    stats["residues"].add((residue_number, residue_name))
    stats["residue_names"][residue_name] += 1
    stats["elements"][element] += 1
    stats["record_types"][record_type] += 1
    stats["models"].add(model)

    if i == 0:
        print(f"Example atom: {atom_name}, residue: {residue_name}")


for chain, stats in sorted(chain_stats.items()):
    print(f"\nChain: {chain}")
    print(f"  Auth chain: {columns['_atom_site.auth_asym_id'][0] if chain == columns['_atom_site.label_asym_id'][0] else 'see CIF mapping'}")
    print(f"  Entity ID: {columns['_atom_site.label_entity_id'][columns['_atom_site.label_asym_id'].index(chain)]}")
    print(f"  Atom records: {stats['atoms']}")
    print(f"  Unique residues: {len(stats['residues'])}")
    print(f"  Residue names: {dict(stats['residue_names'])}")
    print(f"  Elements: {dict(stats['elements'])}")
    print(f"  Record types: {dict(stats['record_types'])}")
    print(f"  Models: {sorted(stats['models'])}")


# --------------------------------------------------
# 5. Missing or unobserved residue information
# --------------------------------------------------

show_category(
    "5. UNOBSERVED / MISSING RESIDUE INFORMATION",
    [
        "_pdbx_unobs_or_zero_occ_residues.id",
        "_pdbx_unobs_or_zero_occ_residues.polymer_flag",
        "_pdbx_unobs_or_zero_occ_residues.auth_asym_id",
        "_pdbx_unobs_or_zero_occ_residues.auth_seq_id",
        "_pdbx_unobs_or_zero_occ_residues.auth_comp_id",
        "_pdbx_unobs_or_zero_occ_residues.occupancy_flag",
    ],
)


# --------------------------------------------------
# 6. Alternate locations and occupancy
# --------------------------------------------------

print(f"\n{'=' * 75}")
print("6. ALTERNATE LOCATION / OCCUPANCY")
print("=" * 75)

alt_ids = Counter(columns["_atom_site.label_alt_id"])
print("Alternate location identifiers:", dict(alt_ids))

occupancies = Counter(columns["_atom_site.occupancy"])
print("Occupancy values:", dict(occupancies))


# --------------------------------------------------
# 7. File-level conclusion
# --------------------------------------------------

print(f"\n{'=' * 75}")
print("7. INITIAL SUMMARY")
print("=" * 75)

print("PDB ID:", values("_entry.id"))
print("Number of atom-site records:", n_atoms)
print("Number of structural asym IDs:", len(values("_struct_asym.id")))
print("Number of entities:", len(values("_entity.id")))
print("Number of chains with atom records:", len(chain_stats))
print("Number of models:", len(set(columns["_atom_site.pdbx_PDB_model_num"])))

print("\nIMPORTANT:")
print("This is an inventory only. No chains or residues have been modified.")

