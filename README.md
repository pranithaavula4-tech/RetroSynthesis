# RetroSynthesis

# AI Linker & Reaction Identification System

An AI-powered cheminformatics toolkit for molecular linker analysis, motif identification, bond fragmentation, and reaction pathway prediction using RDKit and rule-based chemical intelligence.

This project analyzes SMILES molecules to:
- Detect chemical motifs
- Identify linker regions
- Predict possible reaction disconnections
- Fragment molecules intelligently
- Classify linker chemistry
- Predict synthetic coupling strategies

---

# Features

## 1. Linker Assessment
Analyzes molecules and identifies:
- Functional handles
- PEG chains
- Alkyl spans
- Chemical motifs
- Heavy atom properties
- Linker classification

---

## 2. Bond Fragmentation
Performs intelligent fragmentation by:
- Breaking motif-boundary bonds
- Avoiding carbonyl disruptions
- Preserving ring systems
- Preventing invalid fragments

---

## 3. Reaction Identification
Predicts possible synthetic reactions such as:
- N-alkylation
- PEGylation
- Esterification
- Amide coupling
- Suzuki coupling
- Click chemistry

---

## 4. Chemical Motif Detection
Detects:
- PEG
- Triazoles
- Pyridines
- Piperazines
- Amides
- Carbamates
- Aromatic systems
- Polyethers
- Heterocycles

---

# Technologies Used

- Python
- RDKit
- SMARTS Pattern Matching
- Rule-Based Chemistry
- Graph-based Molecular Analysis

---

# Project Structure

```bash
project/
│
├── bond_identifier.py
├── motifs.py
├── reaction_identifier.py
├── linker.csv
├── requirements.txt
└── README.md
```

---

# Core Files

| File | Description |
|---|---|
| `motifs.py` | Motif detection and linker assessment |
| `bond_identifier.py` | Molecular bond fragmentation |
| `reaction_identifier.py` | Reaction pathway prediction |
| `linker.csv` | Linker dataset |

---

# Requirements

Install dependencies using:

```bash
pip install -r requirements.txt
```

---

# requirements.txt

```txt
rdkit
numpy
pandas
scikit-learn
matplotlib
tqdm
```

---

# Installation

## Step 1 — Clone Repository

```bash
git clone https://github.com/your-username/your-repository.git
cd your-repository
```

---

## Step 2 — Create Virtual Environment

### Windows

```bash
python -m venv venv
venv\Scripts\activate
```

### Linux / Mac

```bash
python3 -m venv venv
source venv/bin/activate
```

---

## Step 3 — Install Dependencies

```bash
pip install -r requirements.txt
```

---

# How to Run

---

# 1. Run Motif & Linker Analysis

```bash
python motifs.py
```

This performs:
- linker assessment
- motif detection
- handle identification
- PEG analysis

---

# 2. Run Bond Fragmentation

```bash
python bond_identifier.py
```

This performs:
- motif-boundary bond detection
- molecular fragmentation
- safe bond disconnection

---

# 3. Run Reaction Identification

```bash
python reaction_identifier.py
```

This predicts:
- reaction pathways
- synthetic disconnections
- linker coupling strategies

---

# Example Input

```txt
CC(=O)NCCOCCOCCn1cc(C)nn1
```

---

# Example Output

```txt
Detected motifs:
- PEG1
- triazole
- amide

Predicted disconnection:
PEGylation via Ether Linkage
```

---

# Chemical Intelligence Included

The system includes:
- SMARTS-based motif matching
- PEG repeat analysis
- Carbonyl protection rules
- Ring preservation logic
- Functional handle prioritization

---

# Applications

- Drug Discovery
- Retrosynthesis
- Molecular Fragmentation
- Linker Design
- Medicinal Chemistry
- Computational Chemistry
- AI-assisted Synthesis Planning

---

# Future Improvements

- Transformer-based retrosynthesis
- Reinforcement learning synthesis planning
- Reaction database integration
- Molecular generation
- Web application deployment
- AI-based reaction ranking

---

# Author

Avula Pranitha

---

# License

No License — All Rights Reserved

This repository is publicly visible for portfolio and research demonstration purposes only. Reuse, redistribution, or commercial usage of the code is not permitted without explicit permission from the author.

---

# References

This project uses RDKit for cheminformatics processing and molecular graph analysis.

- RDKit: https://www.rdkit.org

---

# Uploaded Project Files

- `bond_identifier.py` :contentReference[oaicite:0]{index=0}
- `motifs.py` :contentReference[oaicite:1]{index=1}
- `reaction_identifier.py` :contentReference[oaicite:2]{index=2}
