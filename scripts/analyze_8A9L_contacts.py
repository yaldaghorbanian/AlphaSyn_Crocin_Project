from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np

# --------------------------------------------------
# 1. Input
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent
CIF = ROOT / "01_structures/raw/8A9L.cif"

data = MMCIF2Dict(str(CIF))


def col(name):
    value = data.get(name, [])
    return value if isinstance(value, list) else [value]


# --------------------------------------------------
# 2. Extract heavy-atom coordinates
# --------------------------------------------------

fields = {
    "chain": "_atom_site.label_asym_id",
    "resid": "_atom_site.auth_seq_id",
    "resname": "_atom_site.label_comp_id",
    "atom": "_atom_site.label_atom_id",
    "element": "_atom_site.type_symbol",
    "x": "_atom_site.Cartn_x",
    "y": "_atom_site.Cartn_y",
    "z": "_atom_site.Cartn_z",
}

atoms = {key: col(value) for key, value in fields.items()}

records = []

for i in range(len(atoms["chain"])):

    element = atoms["element"][i].upper()

    if element in {"H", "D"}:
        continue

    records.append({
        "chain": atoms["chain"][i],
        "resid": atoms["resid"][i],
        "resname": atoms["resname"][i],
        "atom": atoms["atom"][i],
        "element": element,
        "xyz": np.array([
            float(atoms["x"][i]),
            float(atoms["y"][i]),
            float(atoms["z"][i])
        ])
    })


# --------------------------------------------------
# 3. Separate chains
# --------------------------------------------------

chain_A = [a for a in records if a["chain"] == "A"]
chain_B = [a for a in records if a["chain"] == "B"]
chain_C = [a for a in records if a["chain"] == "C"]

print("\n" + "=" * 70)
print("1. HEAVY ATOM COUNTS")
print("=" * 70)

for chain in ["A", "B", "C", "D"]:
    selected = [a for a in records if a["chain"] == chain]
    print(f"Chain {chain}: {len(selected)} heavy atoms")


# --------------------------------------------------
# 4. Minimum distances and contacts
# --------------------------------------------------

def analyze_pair(chain_1, chain_2, cutoff=4.5):

    print(f"\nChain {chain_1[0]['chain']} vs "
          f"Chain {chain_2[0]['chain']}")

    distances = []

    for a in chain_1:
        for b in chain_2:

            distance = np.linalg.norm(a["xyz"] - b["xyz"])

            distances.append((distance, a, b))

    if not distances:
        print("No atoms available.")
        return

    distances.sort(key=lambda x: x[0])

    print(f"Minimum distance: {distances[0][0]:.3f} Å")

    contacts = [x for x in distances if x[0] <= cutoff]

    print(f"Atom-pair contacts <= {cutoff} Å: {len(contacts)}")

    print("\nFive closest atom pairs:")

    for distance, a, b in distances[:5]:

        print(
            f"{distance:7.3f} Å | "
            f"{a['chain']}:{a['resname']}{a['resid']}:{a['atom']} "
            f"-- "
            f"{b['chain']}:{b['resname']}{b['resid']}:{b['atom']}"
        )


# --------------------------------------------------
# 5. Pairwise analysis
# --------------------------------------------------

print("\n" + "=" * 70)
print("2. INTERCHAIN DISTANCES")
print("=" * 70)

if chain_A and chain_B:
    analyze_pair(chain_A, chain_B)

if chain_A and chain_C:
    analyze_pair(chain_A, chain_C)

if chain_B and chain_C:
    analyze_pair(chain_B, chain_C)


# --------------------------------------------------
# 6. Structure connections
# --------------------------------------------------

print("\n" + "=" * 70)
print("3. STRUCTURE CONNECTIONS")
print("=" * 70)

conn_fields = [
    "_struct_conn.id",
    "_struct_conn.conn_type_id",
    "_struct_conn.ptnr1_label_asym_id",
    "_struct_conn.ptnr1_label_comp_id",
    "_struct_conn.ptnr1_label_seq_id",
    "_struct_conn.ptnr2_label_asym_id",
    "_struct_conn.ptnr2_label_comp_id",
    "_struct_conn.ptnr2_label_seq_id",
]

if conn_fields[0] in data:

    for i, conn_id in enumerate(col(conn_fields[0])):

        print(f"\nConnection {conn_id}")

        for field in conn_fields[1:]:
            values = col(field)
            print(f"{field}: {values[i]}")

else:
    print("No _struct_conn category found.")


print("\n" + "=" * 70)
print("CONTACT ANALYSIS COMPLETE")
print("No structure modification performed.")
print("=" * 70)
