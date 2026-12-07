---
name: medchem-atom-walk
description: Run systematic medicinal chemistry atom and substituent walks on a SMILES: N-walk (aza-scan, single and diazine depth-2), F-walk (fluorine scan), gem-difluoro walk, Magic Methyl walk, general R-group substituent walk, and saturated ring heteroatom walk (CH2 to O/NH/S/C=O). Use whenever asked for N-walk, aza-scan, fluorine scan, methyl scan, or position scanning.
---

# MedChem Atom & Substituent Walk (N-Walk / F-Walk / Magic Methyl)

Systematically scans every accessible position in a molecule to probe polarity, pKa, metabolic stability, H-bond acceptors, and conformational twists.

## Script Location

`scripts/atom_walk.py`

## Modes Supported

| Mode (`--mode`) | Transformation | Typical Medicinal Chemistry Use |
|---|---|---|
| `n-walk` | Aromatic `cH → n` (`--depth 1` or `--depth 2`) | **Aza-scan**: drop cLogP (~0.7–1.2 per N), improve solubility, mitigate hERG/CYP, introduce intramolecular H-bond or kinase hinge HBA. Skips N-N bonds by default unless `--allow-nn` is set. |
| `f-walk` | `C-H → C-F` (`--scope aromatic\|aliphatic\|all`) | **Fluorine scan**: block CYP hydroxylation soft spots, modulate adjacent basicity/acidity, probe multipolar C-F···C=O interactions with minimal steric perturbation. |
| `gem-f-walk` | `CH2 → CF2` | Block benzylic or aliphatic methylene oxidation; lower neighboring amine pKa by ~2–3 units. |
| `methyl-walk` | `C-H → C-CH3` (`--scope aromatic\|aliphatic\|all`) | **Magic Methyl scan**: induce ortho biaryl/amide torsional twist to lock bioactive conformation or fill small lipophilic sub-pockets (10–100× potency jumps). |
| `sub-walk` | `C-H → R` (`--substituents F,Cl,Me,OMe,CF3,CN,OH,NH2,cPr`) | Comprehensive positional SAR matrix around a scaffold or user-selected `--atom-indices`. |
| `ring-hetero-walk` | Saturated ring `CH2 → O / NH / S / C=O` | Convert carbocyclic rings to THP/THF/piperidine/lactam analogs to lower cLogP and reduce CYP clearance. |

## Usage

Single-position N-walk (aza-scan):
```bash
python3 scripts/atom_walk.py \
  'Cc1ccc(NC(=O)c2ccccc2)cc1' --mode n-walk --depth 1 \
  -o n_walk.sdf --csv n_walk.csv
```

Diazine N-walk (depth 2) + aromatic fluorine scan:
```bash
python3 scripts/atom_walk.py \
  'Cc1ccc(NC(=O)c2ccccc2)cc1' --mode n-walk,f-walk --depth 2 --scope aromatic \
  -o n_f_walk.sdf --csv n_f_walk.csv
```

Magic Methyl walk + saturated ring heteroatom walk:
```bash
python3 scripts/atom_walk.py \
  'O=C(Nc1ccccc1)C1CCCCC1' --mode methyl-walk,ring-hetero-walk \
  -o me_hetero_walk.sdf --csv me_hetero_walk.csv
```

Targeted substituent walk on specific atom indices:
```bash
python3 scripts/atom_walk.py \
  'c1ccc(NC(=O)C)cc1' --mode sub-walk --atom-indices 1,2,3 --substituents F,Cl,Me,CN,OMe,CF3 \
  -o targeted_sar.sdf --csv targeted_sar.csv
```

## Medicinal Chemistry Notes

- When reporting **N-walk** results, flag ortho-to-amide or ortho-to-NH pyridines that can form an **intramolecular H-bond** (often boosting permeability and flattening the biaryl/amide torsion) vs meta/para pyridines that act as solvent-exposed polarity/HBA handles.
- When reporting **Magic Methyl** results, specifically point out **ortho-methyl** placements next to biaryl, amide, or sulfonamide bonds where torsional pre-organization is most likely.
