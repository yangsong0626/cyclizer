---
name: medchem-cyclization
description: Enumerate intramolecular cyclizations and conformational locking designs from a SMILES string (3-7 membered direct ring closures, carbon or O/N heteroatom bridges, and aromatic ortho-fused 5/6-membered rings). Use when asked to cyclize, rigidify, lock conformation, mask an HBD, or reduce rotatable bonds of a molecule.
---

# MedChem Intramolecular Cyclization

Generates intramolecularly cyclized analogs to pre-organize bioactive conformations, reduce entropic binding penalty, mask exposed H-bond donors (improving permeability), block metabolic soft spots, and create novel fused/bridged scaffolds.

## Script Location

`scripts/cyclize.py`

## Rules Implemented

- Selects candidate atoms with at least one implicit hydrogen so a new single bond replaces an H.
- Computes shortest-path internal atom count between candidate pairs; skips paths containing >2 aromatic internal atoms to avoid implausible across-ring strain.
- **Ortho-fused aromatic rings**: for adjacent aromatic atoms (internal distance `0`), inserts 3- or 4-atom bridges to form nominal 5- or 6-membered fused rings (e.g., indane, tetralin, dihydrobenzofuran, chromane, indoline, tetrahydroquinoline).
- **Direct bond closure & chain bridges**: for non-both-aromatic pairs, forms direct single-bond closures and 1-to-N atom bridges within `[--min-ring-size, --max-ring-size]` (default 3–7).
- Supports carbon and heteroatom bridges (`--linker-atom C,O,N`); multi-atom heteroatom bridges automatically use `C-X-C` motifs to avoid unstable `O-O`/`N-N` bonds.

## Usage

Standard carbon cyclization (5- and 6-membered rings focused):
```bash
python3 scripts/cyclize.py \
  'CCOc1ccc(Cl)cc1NC(=O)C' --min-ring-size 5 --max-ring-size 6 \
  -o cyclized_5_6.sdf --csv cyclized_5_6.csv
```

Include oxygen and nitrogen bridges (e.g., morpholine/dihydrobenzofuran/tetrahydroisoquinoline motifs):
```bash
python3 scripts/cyclize.py \
  'CCOc1ccc(Cl)cc1NC(=O)C' --linker-atom C,O,N --min-ring-size 5 --max-ring-size 6 \
  -o cyclized_hetero.sdf --csv cyclized_hetero.csv
```

## Medicinal Chemistry Guidance

- For lead optimization, default to `--min-ring-size 5 --max-ring-size 6` first to prioritize synthetically tractable, low-strain rings; widen to `3..7` when exploring cyclopropyl/azetidinyl/azepane novelty.
- Highlight cyclizations that **consume an amide/amine NH** (reduces HBD by 1, often strongly improves CNS/membrane permeability) or **reduce `RotB` by ≥2**.
- Remind the user that enumerative cyclization can create bridged/polycyclic systems with elevated ring strain or new stereocenters — ideal for downstream 3D conformer/SA-score triage.
