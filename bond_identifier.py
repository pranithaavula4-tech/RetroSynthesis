from rdkit import Chem
from motifs import MOTIF_SMARTS, assess_linker
from rdkit.Chem import rdmolops
FragmentOnBonds = rdmolops.FragmentOnBonds


def identify_bonds_beside_motifs(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid SMILES")

    info = assess_linker(smiles)
    print(f"\nSMILES: {smiles}")
    print(f"Verdict: {info.verdict} ({info.linker_type})")
    print(f"Motifs: {info.motifs}")
    print(f"Handles: {info.handle_types}")
    print(f"Heavy atoms: {info.heavy_atoms}")
    print("-" * 90)

    # ---------------------------------------------------------------------
    # 1️⃣ Build atom→motif map
    # ---------------------------------------------------------------------
    atom_to_motif = {}

    # (a) PEG protection
    if any(m.startswith("PEG") for m in info.motifs):
        peg_pattern = Chem.MolFromSmarts("[OX2;!$([OX2]=C)]-[CH2]-[CH2]-[OX2;!$([OX2]=C)]")
        for match in mol.GetSubstructMatches(peg_pattern):
            for idx in match:
                atom_to_motif[idx] = "PEG1"

    # (b) Ring motifs
    ring_motifs = [
        "piperazine", "piperidine", "morpholine", "triazole", "imidazole",
        "pyrazole", "pyridine", "pyrimidine", "pyrazine"
    ]

    for name in info.motifs:
        if name in ring_motifs:
            patt = MOTIF_SMARTS.get(name)
            if not patt:
                continue
            for match in mol.GetSubstructMatches(patt):
                for idx in match:
                    atom_to_motif[idx] = name
            ring_info = mol.GetRingInfo().AtomRings()
            for ring in ring_info:
                if any(idx in ring for idx, m in atom_to_motif.items() if m == name):
                    for r_idx in ring:
                        atom_to_motif[r_idx] = name

    # (c) Remaining motifs
    for name in info.motifs:
        if name.startswith("PEG") or name in ring_motifs:
            continue
        patt = MOTIF_SMARTS.get(name)
        if not patt:
            continue
        for match in mol.GetSubstructMatches(patt):
            for idx in match:
                if idx not in atom_to_motif:
                    atom_to_motif[idx] = name

    # ---------------------------------------------------------------------
    # 2️⃣ Choose bonds to break (skip internal motif bonds)
    # ---------------------------------------------------------------------
    bonds_to_break = set()

    for bond in mol.GetBonds():
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        m1, m2 = atom_to_motif.get(a1), atom_to_motif.get(a2)

        # ⚠️ Rule 1: Skip double bonds entirely
        if bond.GetBondTypeAsDouble() > 1:
            continue

        # ⚠️ Rule 2: Skip bonds connected to carbonyl carbons (C=O)
        # Check if either atom is a carbon double-bonded to oxygen
        if (mol.GetAtomWithIdx(a1).GetSymbol() == "C" and
            any(nb.GetSymbol() == "O" and mol.GetBondBetweenAtoms(a1, nb.GetIdx()).GetBondTypeAsDouble() == 2
                for nb in mol.GetAtomWithIdx(a1).GetNeighbors())) or \
           (mol.GetAtomWithIdx(a2).GetSymbol() == "C" and
            any(nb.GetSymbol() == "O" and mol.GetBondBetweenAtoms(a2, nb.GetIdx()).GetBondTypeAsDouble() == 2
                for nb in mol.GetAtomWithIdx(a2).GetNeighbors())):
            continue

        # same motif → keep
        if m1 and m2 and m1 == m2:
            continue

        # break motif–nonmotif or motif–different motif
        if (m1 and not m2) or (m2 and not m1) or (m1 and m2 and m1 != m2):
            bonds_to_break.add(bond.GetIdx())

    if not bonds_to_break:
        print("No motif-boundary bonds found.")
        return

    # ---------------------------------------------------------------------
    # 3️⃣ Fragment molecule
    # ---------------------------------------------------------------------
    frag_mol = FragmentOnBonds(mol, sorted(bonds_to_break), addDummies=True)
    fragments = Chem.GetMolFrags(frag_mol, asMols=True)

    # ---------------------------------------------------------------------
    # 4️⃣ Remove breakages leading to single-atom fragments (safe version)
    # ---------------------------------------------------------------------
    def fragment_count_for_bonds(bond_indices):
        """Helper: safely fragment molecule and count fragment atom sizes."""
        if not bond_indices:
            return [mol.GetNumHeavyAtoms()]
        test_frag = FragmentOnBonds(mol, sorted(bond_indices), addDummies=True)
        return [f.GetNumHeavyAtoms() for f in Chem.GetMolFrags(test_frag, asMols=True)]

    filtered_bonds = set(bonds_to_break)
    orig_frag_sizes = fragment_count_for_bonds(bonds_to_break)

    for bidx in sorted(bonds_to_break):
        test_bonds = sorted(bonds_to_break - {bidx})
        frag_sizes = fragment_count_for_bonds(test_bonds)
        # if removing this bond eliminates a single-atom fragment → skip breaking that bond
        if 1 in orig_frag_sizes and 1 not in frag_sizes:
            filtered_bonds.discard(bidx)

    bonds_to_break = sorted(filtered_bonds)

    # Final fragmentation after filtering
    frag_mol = FragmentOnBonds(mol, bonds_to_break, addDummies=True)
    fragments = Chem.GetMolFrags(frag_mol, asMols=True)

    # ---------------------------------------------------------------------
    # 5️⃣ Print Results
    # ---------------------------------------------------------------------
    print("Final Fragments:")
    for i, f in enumerate(fragments, 1):
        print(f"  Fragment {i}: {Chem.MolToSmiles(f)}")
    print("-" * 80)

    print("Broken Bonds:")
    for i in bonds_to_break:
        b = mol.GetBondWithIdx(i)
        a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        m1 = atom_to_motif.get(a1, "nonmotif")
        m2 = atom_to_motif.get(a2, "nonmotif")
        print(f"  Bond {i}: {mol.GetAtomWithIdx(a1).GetSymbol()}-{mol.GetAtomWithIdx(a2).GetSymbol()} ({m1} ↔ {m2})")
    print("-" * 80)


# ---------------------------------------------------------------------------
# Example run (deduplicated + safe)
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    tests = [
        "OCCO",
        "CCCCCc1cnnn1CCOCCOCC",
        "N(C(=O)NCCCCC)CCCC",
        "CC(=O)NCC(=O)CC",
        "N1CCN(CC1)CCO",
        "OCCC1=C(C=CC=C1)",
        "CC(=O)NCCOCCOCCn1cc(C)nn1",
        "CCNC(=O)COCCOCCOCCOCCOCCS",
        "CCCOCCOCCOCCN",
        "CCCNc1ccc(OCCOCCOCC)cc1",
        "NCCOCCOCCOCCOCC=O",
        "NCCOCCOCCOCCn1cc(C=O)nn1",
        "O=CCOCCOCCOCCOCC(=O)Nc1ccc(C=O)cc1",
        "OCCOCCCc1ccccc1CCCC",
        "O=C(NC(C)(C)O)C1=CC=CCN1OCCOCCN",
        "C#Cc1ccc(N2CCN(C)CC2)nc1",
        "Nc1ccncc1OCCOCCOCCOCCN",
        "C#CC1CCN(CC)CC1",
        "O=CCOCCOCCOCCOCCO",
        "CCCCN1CCN(CCCCN)CC1",
        "O=CCOCCn1cc(CNC=O)nn1",
        "NCCn1cc(COCCO)nn1"
    ]

    # 🚫 Remove accidental duplicates
    tests = list(dict.fromkeys(tests))

    for smi in tests:
        identify_bonds_beside_motifs(smi)