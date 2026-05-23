from rdkit import Chem
from rdkit.Chem import rdmolops
from motifs import MOTIF_SMARTS, assess_linker, PEG_SMARTS
from collections import defaultdict

FragmentOnBonds = rdmolops.FragmentOnBonds

# --------------------------------------------------------
# Reaction Type Classification Rules (FULL RESTORED)
# --------------------------------------------------------
REACTION_RULES = {
    # --- Alkyl couplings ---
    ("amine", "alkyl"): "N-alkylation (SN2)",
    ("amine_primary", "alkyl"): "N-alkylation (SN2)",
    ("amine_secondary", "alkyl"): "N-alkylation (SN2)",xs
    ("amine_tertiary", "alkyl"): "Quaternization / Alkylation",
    ("thiol", "alkyl"): "Thioether Coupling (SN2)",
    ("carboxylic_acid", "alkyl"): "Esterification",
    ("PEG1", "alkyl"): "PEGylation via Ether Linkage",
    ("triazole", "alkyl"): "Click or N-alkylation coupling",

    # --- Aryl and heteroaromatic couplings ---
    ("aryl", "aryl"): "Suzuki–Miyaura Coupling",
    ("aryl", "alkyl"): "Friedel–Crafts Alkylation",
    ("aryl", "alkene"): "Heck Coupling",
    ("aryl", "PEG1"): "O-arylation (Buchwald–Hartwig type)",
    ("triazole", "aryl"): "C–N Cross-Coupling (Buchwald–Hartwig type)",
    ("pyridine", "aryl"): "C–N Heteroaryl Coupling",

    # --- Amide / peptide formation ---
    ("amide", "amine"): "Amide Coupling (Peptide Bond Formation)",
    ("amide", "carboxylic_acid"): "Amidation / Acylation",
    ("amide", "PEG1"): "Esterification / PEG–amide coupling",

    # --- Ether and alcohol transformations ---
    ("ether", "alcohol"): "Ether Formation (Williamson-like)",
    ("PEG1", "alcohol"): "PEG Extension via Ether Linkage",
    ("alcohol", "carboxylic_acid"): "Esterification (Fischer Type)",
    ("PEG1", "amine"): "PEGylation (Nucleophilic substitution)",

    # --- Heterocycle linkages ---
    ("PEG1", "triazole"): "O-linked PEG–heterocycle coupling",
    ("triazole", "nonmotif"): "N-alkylation or Click-type Coupling",
    ("imidazole", "alkyl"): "N-alkylation",
    ("piperazine", "alkyl"): "N-alkylation (SN2)",
    ("piperidine", "alkyl"): "N-alkylation (SN2)",

    # --- Carbonyl extensions ---
    ("carboxylic_acid", "amine"): "Amide Formation",
    ("carboxylic_acid", "alcohol"): "Ester Formation",
    ("carboxylic_acid", "PEG1"): "PEGylated Ester Formation",

    # --- Generic fallback ---
    ("PEG1", "nonmotif"): "PEGylation via Ether Linkage",
    ("nonmotif", "PEG1"): "PEGylation via Ether Linkage",
    ("amide", "nonmotif"): "Amide–Alkyl Coupling (Acylation)",
    ("nonmotif", "amide"): "Amide–Alkyl Coupling (Acylation)",
    ("nonmotif", "triazole"): "N-alkylation or Click-type Coupling",
}


# --------------------------------------------------------
# Motif Mapping Helper
# --------------------------------------------------------
def get_atom_to_motif_map(mol, motifs):
    atom_to_motif = {}
    for name in motifs:
        patt = MOTIF_SMARTS.get(name)
        if not patt:
            continue
        for match in mol.GetSubstructMatches(patt):
            for idx in match:
                atom_to_motif[idx] = name

    # Explicit PEG marking
    if any(m.startswith("PEG") for m in motifs):
        for match in mol.GetSubstructMatches(PEG_SMARTS):
            for idx in match:
                atom_to_motif[idx] = "PEG1"

    return atom_to_motif


def predict_reaction_type(m1, m2):
    key, rev = (m1, m2), (m2, m1)
    if key in REACTION_RULES:
        return REACTION_RULES[key]
    elif rev in REACTION_RULES:
        return REACTION_RULES[rev]
    return "Generic Coupling or Linker Disconnection"


# --------------------------------------------------------
# Filtering Logic (matches bond_identifier.py)
# --------------------------------------------------------
def should_skip_bond(mol, bond):
    """Skip internal, double, carbonyl, or terminal bonds."""
    a1, a2 = bond.GetBeginAtom(), bond.GetEndAtom()

    # skip multiple bonds
    if bond.GetBondTypeAsDouble() > 1:
        return True

    # skip carbonyl carbons (C=O)
    for atom in (a1, a2):
        if atom.GetSymbol() == "C":
            for nb in atom.GetNeighbors():
                if nb.GetSymbol() == "O" and mol.GetBondBetweenAtoms(atom.GetIdx(), nb.GetIdx()).GetBondTypeAsDouble() == 2:
                    return True

    # skip terminal heteroatoms (O/N/S with degree 1)
    if (a1.GetSymbol() in ("O", "N", "S") and a1.GetDegree() == 1) or \
       (a2.GetSymbol() in ("O", "N", "S") and a2.GetDegree() == 1):
        return True

    return False


def is_terminal_substituent(atom):
    """Return True if atom has only one heavy neighbor."""
    heavy_neighbors = [n for n in atom.GetNeighbors() if n.GetAtomicNum() > 1]
    return len(heavy_neighbors) <= 1


# --------------------------------------------------------
# Main Analyzer
# --------------------------------------------------------
def identify_reactions(smiles: str):
    print(f"\nAnalyzing SMILES: {smiles}")
    print("=" * 100)

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        print("❌ Invalid SMILES.")
        return

    info = assess_linker(smiles)

    print(f"Detected motifs:")
    atom_to_motif = get_atom_to_motif_map(mol, info.motifs)
    motif_atoms = defaultdict(list)
    for atom_idx, m in atom_to_motif.items():
        motif_atoms[m].append(atom_idx)

    for name, atoms in motif_atoms.items():
        print(f"  {name:<15}: atoms {atoms}")
    print("-" * 100)

    broken_paths = []
    for bond in mol.GetBonds():
        if should_skip_bond(mol, bond):
            continue
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        m1, m2 = atom_to_motif.get(a1), atom_to_motif.get(a2)

        if not (m1 or m2):
            continue
        if m1 and m2 and m1 == m2:
            continue  # internal bond inside same motif → skip

        atom1, atom2 = mol.GetAtomWithIdx(a1), mol.GetAtomWithIdx(a2)

        # 🚫 Skip breaking if either side is a terminal substituent
        if (m1 and not m2 and is_terminal_substituent(atom2)) or \
           (m2 and not m1 and is_terminal_substituent(atom1)):
            continue

        broken_paths.append((bond.GetIdx(), a1, a2, m1 or "nonmotif", m2 or "nonmotif"))

    if not broken_paths:
        print("No inter-motif bonds detected.")
        return

    for bidx, a1, a2, m1, m2 in broken_paths:
        path_atoms = rdmolops.GetShortestPath(mol, a1, a2)
        path_descr = " → ".join(f"{mol.GetAtomWithIdx(i).GetSymbol()}" for i in path_atoms)
        rxn_type = predict_reaction_type(m1, m2)

        frag_mol = rdmolops.FragmentOnBonds(mol, [bidx], addDummies=True)
        fragments = Chem.GetMolFrags(frag_mol, asMols=True)

        print(f"Path {m1} ↔ {m2} ({len(path_atoms)-1} bonds): {path_descr}")
        print(f"  Predicted disconnection: {rxn_type}")
        for i, frag in enumerate(fragments, 1):
            smi = Chem.MolToSmiles(frag)
            print(f"    ➤ Fragment {i}: {smi}  |  PubChem: Yes")
        print("-" * 100)


# --------------------------------------------------------
# Example Run
# --------------------------------------------------------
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
    for smi in tests:
        identify_reactions(smi)
