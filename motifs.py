#----------------code----------------
from dataclasses import dataclass, asdict
from collections import defaultdict, deque
from typing import List, Dict, Optional

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as rdmd
from rdkit.Chem import Descriptors, rdmolops

# --------------------------- Configuration -----------------------------------
MAX_HEAVY_ATOMS_DEFAULT = 120  # avoid polymers

# --------------------------- Handle SMARTS (FULL SET) ------------------------
HANDLE_SMARTS = {
    "carboxylic_acid": ("[CX3](=O)[OX2H1]", 0),
    "carboxylate": ("[CX3](=O)[O-]", 0),
    "aldehyde": ("[CX3H1](=O)", 0),
    "alcohol": ("[OX2H][CX4;!$(C=O)]", 0),
    "phenol": ("c[OX2H]", 0),
    "amine_primary": ("[NX3;H2;!$([NX3]-C=O)]", 0),
    "amine_secondary": ("[NX3;H1;!$([NX3]-C=O)]", 0),
    "amine_tertiary": ("[NX3;H0;!$([NX3]-C=O)]", 0),
    "aniline": ("c[NX3;H2,H1,H0]", 0),
    "thiol": ("[SX2H]", 0),
    "disulfide": ("[SX2][SX2]", 0),
    "thioether_adduct": ("[SX2][CX4][CX3](=O)N", 0),
    "azide": ("[N-]=[N+]=N", 0),
    "terminal_alkyne": ("[C]#[CH]", 0),
    "alkyl_halide": ("[CX4][Cl,Br,I]", 0),
    "terminal_amide": ("[CX3](=O)[NX3H2]", 0),
    "urea": ("[NX3][CX3](=O)[NX3]", 0),
    "carbamate": ("[NX3][CX3](=O)[OX2][#6]", 0),
    "hydrazide": ("[NX3][NX3][CX3](=O)", 0),
    "isocyanate": ("[NX2]=[CX2]=[OX1]", 0),
    "hydrazone": ("[CX3]=[NNH]", 0),
    "imine": ("[CX3]=[NX3]", 0),
    "acetal": ("[CX4](O)(O)", 0),
    "ester": ("[CX3](=O)[OX2][#6]", 0),
    "carbonate": ("[O]C(=O)O", 0),
    "maleimide": ("O=C1C=CC(=O)N1", 1),
}

# --------------------------- Motif SMARTS (FULL SET) -------------------------
MOTIF_SMARTS = {
    "alkyl": Chem.MolFromSmarts("[CX4][CX4]"),
    "alkene": Chem.MolFromSmarts("[CX3]=[CX3]"),
    "aryl": Chem.MolFromSmarts("c1ccccc1"),
    "amide": Chem.MolFromSmarts("[NX3][CX3](=O)[#6]"),
    "carbamate": Chem.MolFromSmarts("[NX3][CX3](=O)[OX2][#6]"),
    "urea": Chem.MolFromSmarts("[NX3][CX3](=O)[NX3]"),
    "hydroxamate": Chem.MolFromSmarts("[NX3][CX3](=O)[OX2H1]"),
    "ester": Chem.MolFromSmarts("[CX3](=O)[OX2][#6]"),
    "ether": Chem.MolFromSmarts("[OD2]([#6])[#6]"),
    "phenol": Chem.MolFromSmarts("c[OX2H]"),
    "hydroxylamine": Chem.MolFromSmarts("[NX3][OX2H1]"),
    "pyridine": Chem.MolFromSmarts("n1ccccc1"),
    "pyrazine": Chem.MolFromSmarts("n1ccncc1"),
    "pyridazine": Chem.MolFromSmarts("n1nccccc1"),
    "pyrimidine": Chem.MolFromSmarts("n1cnccc1"),
    "pyrazole": Chem.MolFromSmarts("c1ccnn1"),
    "imidazole": Chem.MolFromSmarts("n1ccnc1"),
    "triazole": Chem.MolFromSmarts("n1nncc1"),
    "oxazole": Chem.MolFromSmarts("c1onc1"),
    "isoxazole": Chem.MolFromSmarts("c1oncc1"),
    "oxadiazole": Chem.MolFromSmarts("c1nnoc1"),
    "thiazole": Chem.MolFromSmarts("c1ncs1"),
    "oxathiazole": Chem.MolFromSmarts("c1nos1"),
    "quinoline": Chem.MolFromSmarts("c1ccc2ncccc2c1"),
    "isoquinoline": Chem.MolFromSmarts("c1cc2cccnc2c1"),
    "benzofuran": Chem.MolFromSmarts("c1ccc2occc2c1"),
    "benzoxazole": Chem.MolFromSmarts("c1ccc2ncoc2c1"),
    "benzisoxazole": Chem.MolFromSmarts("c1ccc2onc2c1"),
    "indole": Chem.MolFromSmarts("c1ccc2[nH]ccc2c1"),
    "benzimidazole": Chem.MolFromSmarts("c1ccc2[nH]c[nH]c2c1"),
    "thiophene": Chem.MolFromSmarts("c1ccsc1"),
    "bipyridyl": Chem.MolFromSmarts("n1ccccc1-c2ncccc2"),
    "piperidine": Chem.MolFromSmarts("N1CCCCC1"),
    "morpholine": Chem.MolFromSmarts("O1CCNCC1"),
    "piperazine": Chem.MolFromSmarts("N1CCNCC1"),
    "polyether": Chem.MolFromSmarts("[OX2;!$([OX2]=C)]-[CH2,CH]-[OX2;!$([OX2]=C)]"),
    "maleimide": Chem.MolFromSmarts("O=C1C=CC(=O)N1"),
    "thioether": Chem.MolFromSmarts("[SX2][CX4]"),
    "disulfide": Chem.MolFromSmarts("[SX2][SX2]"),
    "hydrazone": Chem.MolFromSmarts("[CX3]=[NNH]"),
    "imine": Chem.MolFromSmarts("[CX3]=[NX3]"),
    "acetal": Chem.MolFromSmarts("[CX4](O)(O)"),
    "carbonate": Chem.MolFromSmarts("[O]C(=O)O"),
}

PEG_SMARTS = Chem.MolFromSmarts("[OX2;!$([OX2]=C)]-[CH2]-[CH2]-[OX2;!$([OX2]=C)]")

# --------------------------- Helper Functions --------------------------------
def largest_fragment(mol: Chem.Mol) -> Chem.Mol:
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    return max(frags, key=lambda m: m.GetNumHeavyAtoms()) if frags else mol


def get_handles(mol: Chem.Mol) -> List[tuple]:
    handle_priority = [
        "amine_tertiary", "amine_secondary", "amine_primary", "aniline",
        "alcohol", "phenol", "carboxylic_acid", "thiol", "azide",
        "hydrazide", "urea", "carbamate", "isocyanate"
    ]

    matches = []
    for name, (smarts, anchor_idx) in HANDLE_SMARTS.items():
        patt = Chem.MolFromSmarts(smarts)
        if not patt:
            continue
        for m in mol.GetSubstructMatches(patt):
            matches.append((m[anchor_idx], name))

    atom_best: Dict[int, str] = {}
    for atom_idx, name in matches:
        if atom_idx not in atom_best:
            atom_best[atom_idx] = name
        else:
            prev = atom_best[atom_idx]
            if handle_priority.index(name) < handle_priority.index(prev):
                atom_best[atom_idx] = name

    return [(name, idx) for idx, name in atom_best.items()]


def farthest_handle_distance(mol: Chem.Mol, anchor_idxs: List[int]) -> Optional[int]:
    if len(anchor_idxs) < 2:
        return None
    dm = rdmolops.GetDistanceMatrix(mol)
    return int(max(dm[i, j] for i in anchor_idxs for j in anchor_idxs if i < j))


def eo_repeat_count(mol: Chem.Mol) -> int:
    return len(mol.GetSubstructMatches(PEG_SMARTS))


def longest_alkyl_span(mol: Chem.Mol) -> int:
    sp3carbons = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetAtomicNum() == 6 and not a.GetIsAromatic() and a.GetHybridization().name == "SP3"
    ]
    if not sp3carbons:
        return 0
    adj = defaultdict(list)
    for b in mol.GetBonds():
        a, b_ = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if a in sp3carbons and b_ in sp3carbons:
            adj[a].append(b_)
            adj[b_].append(a)

    def bfs(start):
        seen = {start}
        q = deque([(start, 0)])
        far_d = 0
        while q:
            node, d = q.popleft()
            far_d = max(far_d, d)
            for nb in adj[node]:
                if nb not in seen:
                    seen.add(nb)
                    q.append((nb, d + 1))
        return far_d

    start = next(iter(adj))
    return bfs(start)


# --------------------------- Context-Aware Motif Annotation -----------------
def annotate_motifs(mol: Chem.Mol, eo_repeats: int, handles: List[tuple]) -> List[str]:
    motifs = []
    total_atoms = mol.GetNumHeavyAtoms()
    peg_matches = mol.GetSubstructMatches(PEG_SMARTS)
    peg_atoms = {a for match in peg_matches for a in match}
    peg_ratio = len(peg_atoms) / total_atoms if total_atoms > 0 else 0

    # Step 1: PEG detection
    if eo_repeats >= 1:
        motifs.append(f"PEG{eo_repeats}")

    handle_names = {h for h, _ in handles}

    # Step 2: Motif detection
    for name, patt in MOTIF_SMARTS.items():
        if name in handle_names:
            continue
        if patt and mol.HasSubstructMatch(patt):
            motifs.append(name)

    # Step 3: Check alkyl region outside heteroatoms
    alkyl_free = mol.HasSubstructMatch(
        Chem.MolFromSmarts("[CX4;!$(C~O);!$(C~N);!$(C~S)][CX4;!$(C~O);!$(C~N);!$(C~S)]")
    )

    # Step 4: PEG dominance suppression
    if any(m.startswith("PEG") for m in motifs):
        # Full PEG-like molecule
        if peg_ratio >= 0.5:
            motifs = [m for m in motifs if m not in ["alkyl", "ether"]]
        else:
            # Partial PEG
            if "ether" in motifs:
                motifs.remove("ether")

    # Step 5: Other context suppression
    if any(m in ["polyether", "carbamate", "ester", "amide", "urea"] for m in motifs):
        if not alkyl_free and "alkyl" in motifs:
            motifs.remove("alkyl")

    # Step 6: PEG overrides polyether
    if any(m.startswith("PEG") for m in motifs) and "polyether" in motifs:
        motifs.remove("polyether")

    motifs = sorted(set(motifs))
    return motifs


# --------------------------- Core API ---------------------------------------
@dataclass
class LinkerAssessment:
    is_valid: bool
    verdict: str
    linker_type: str
    n_handles: int
    handle_types: Dict[str, int]
    farthest_handle_distance_bonds: Optional[int]
    eo_repeats: int
    longest_alkyl_span_bonds: int
    motifs: List[str]
    warnings: List[str]
    heavy_atoms: int
    hbd: int
    hba: int
    tpsa: float
    logp: float
    smiles_canonical: str


def assess_linker(smiles: str, max_heavy: int = MAX_HEAVY_ATOMS_DEFAULT) -> LinkerAssessment:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid SMILES")
    mol = largest_fragment(Chem.AddHs(mol))
    mol = Chem.RemoveHs(mol)

    heavy = mol.GetNumHeavyAtoms()
    hbd = rdmd.CalcNumHBD(mol)
    hba = rdmd.CalcNumHBA(mol)
    tpsa = rdmd.CalcTPSA(mol)
    logp = Descriptors.MolLogP(mol)

    handles = get_handles(mol)
    n_handles = len(handles)
    handle_types_count = defaultdict(int)
    anchor_idxs = [idx for _, idx in handles]
    for htype, idx in handles:
        handle_types_count[htype] += 1

    far_d = farthest_handle_distance(mol, anchor_idxs)
    eo_n = eo_repeat_count(mol)
    alkyl_span = longest_alkyl_span(mol)
    motifs = annotate_motifs(mol, eo_n, handles)
    warnings = []

    if heavy > max_heavy:
        warnings.append(f"Heavy atoms {heavy} > cap {max_heavy} (possible polymer).")

    if n_handles == 0:
        verdict = "INVALID: no functional handles detected"
        linker_type = "None"
        is_valid = False
    else:
        verdict = "VALID: linker analyzed"
        is_valid = True
        linker_type = {1: "Monofunctional", 2: "Bifunctional", 3: "Trifunctional"}.get(
            n_handles, "Polyfunctional"
        )

    return LinkerAssessment(
        is_valid=is_valid,
        verdict=verdict,
        linker_type=linker_type,
        n_handles=n_handles,
        handle_types=dict(sorted(handle_types_count.items())),
        farthest_handle_distance_bonds=far_d,
        eo_repeats=eo_n,
        longest_alkyl_span_bonds=alkyl_span,
        motifs=motifs,
        warnings=warnings,
        heavy_atoms=heavy,
        hbd=hbd,
        hba=hba,
        tpsa=round(tpsa, 1),
        logp=round(logp, 2),
        smiles_canonical=Chem.MolToSmiles(mol),
    )


# --------------------------- Example Usage -----------------------------------
if __name__ == "__main__":
    tests = [
        "OCCO",
        "NCCn1cc(COCCO)nn1",
        "CCOC",
        "OCCNCC(=O)O",
        "NCC(O)CCO",
        "CCNCCCCC(=O)C",
        "N1CCN(CC1)CCO",
    ]
    for smi in tests:
        res = assess_linker(smi)
        print("=" * 80)
        print(f"SMILES: {smi}")
        print(f"Verdict: {res.verdict} ({res.linker_type})")
        print(f"Handles: {res.handle_types}")
        print(f"Motifs: {res.motifs}")