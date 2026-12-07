---
name: medchem-deconstruct
description: Medicinal chemistry molecular pruning (matched-pair deletion / minimal pharmacophore mapping) and fragment growing vector enumeration from a SMILES string. Use when asked to simplify a molecule, trim dead weight to boost ligand efficiency (LE/LLE), find the minimal pharmacophore, or grow fragments from open vectors.
---

# MedChem Deconstruction (Pruning) & Fragment Growing

Two complementary hit-to-lead ideation tools:
1. **`prune` (Subtractive Design)**: Systematically strips terminal substituents (`-Me`, `-F`, `-Cl`, `-OMe`, `-OH`, etc.) and peripheral exocyclic groups/rings one at a time to identify the **minimal pharmacophore** and spot non-essential groups hurting MW, cLogP, or Ligand Efficiency (LE).
2. **`grow` (Additive Vector Elaboration)**: Attaches a curated medicinal chemistry growing set (`Me`, `Et`, `cPr`, `F`, `Cl`, `CN`, `OMe`, `CF3`, `OH`, `NH2`, `CH2OH`, `CONH2`, `oxetane`, `morpholine`, `Ph`, `4-Py`) to all open C-H / N-H vectors or targeted `--atom-indices`.

## Script Location

`scripts/deconstruct.py`

## Usage

Prune a hit/lead to map its minimal pharmacophore:
```bash
python3 scripts/deconstruct.py \
  'CCOc1ccc(Cl)cc1C(=O)Nc1ccc(C)cc1' --mode prune --min-heavy-atoms 8 \
  -o pruned.sdf --csv pruned.csv
```

Grow curated fragments from specific exit vectors (e.g., atom indices 2 and 5 of a fragment hit):
```bash
python3 scripts/deconstruct.py \
  'c1ccc(C(=O)N)cc1' --mode grow --atom-indices 1,2 --probes Me,F,Cl,CN,OMe,CF3,cPr,oxetane,morpholine,4-Py \
  -o grown.sdf --csv grown.csv
```

Run both pruning and growing:
```bash
python3 scripts/deconstruct.py \
  'c1ccc(C(=O)NC)cc1' --mode both \
  -o deconstruct_both.sdf --csv deconstruct_both.csv
```

## Medicinal Chemistry Notes

- In **hit-to-lead**, run `--mode prune` first to generate a matched-pair deletion set: testing which single deletions retain potency immediately reveals which parts of the hit are replaceable or superfluous.
- In **FBDD (fragment-based drug design)**, inspect atom indices on the fragment first (using RDKit) and target specific solvent-facing or pocket-facing exit vectors via `--atom-indices` to avoid combinatorial explosion.
