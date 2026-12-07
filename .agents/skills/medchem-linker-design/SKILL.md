---
name: medchem-linker-design
description: Medicinal chemistry linker optimization on a SMILES string: automatic inter-ring linker detection, homologation (+/-1 CH2), linker heteroatom swaps (CH2/O/NH/NMe/S/CO/CF2), amide/ester/sulfonamide inversion, and linker rigidification (alkyne, trans-alkene, cyclopropyl, cyclobutyl, piperazine). Use when asked to optimize, shorten, extend, invert, or rigidify a linker between two rings.
---

# MedChem Linker Design & Rigidification

Automatically locates acyclic linkers connecting distinct ring systems and enumerates medicinal chemistry linker modifications to optimize pharmacophore distance, orientation, polarity, and conformational entropy.

## Script Location

`scripts/linker_design.py`

## Modes Supported

| Mode (`--mode`) | Transformation | Medicinal Chemistry Purpose |
|---|---|---|
| `homologate` | `+1 CH2` insertion and `-1 CH2` deletion along linker bonds/atoms | Systematic chain-length walk to find optimal pharmacophore spacing |
| `swap` | Interconvert linker `CH2 ↔ O / NH / NMe / S / C=O / CF2` (avoids O-O/N-N instabilities) | Tune HBD/HBA count, cLogP, dihedral angle, and oxidative stability |
| `invert` | Invert `-C(=O)NH- ↔ -NHC(=O)-`, ester, sulfonamide, `-CH2O- ↔ -OCH2-`, `-CH2NH- ↔ -NHCH2-` | Flip HBD/HBA positions and synthetic disconnection without changing overall length |
| `rigidify` | `-CH2CH2- → alkyne / trans-alkene / 1,2-cPr / 1,4-piperazine`; `-CH2CH2CH2- → 1,3-cBu`; `-CH2O-/-CH2NH- → amide` | Cut rotatable bonds (`RotB`), reduce entropic penalty, and explore rigid exit vectors |

## Usage

Run full linker exploration:
```bash
python3 scripts/linker_design.py \
  'c1ccccc1CCOc2ccc(Cl)cc2' --mode all \
  -o linker_ideas.sdf --csv linker_ideas.csv
```

Chain-length walk + rigidification only:
```bash
python3 scripts/linker_design.py \
  'c1ccccc1CCOc2ccc(Cl)cc2' --mode homologate,rigidify \
  -o linker_rigid.sdf --csv linker_rigid.csv
```

## Medicinal Chemistry Notes

- Compare `RotB`, `TPSA`, and `HBD` across linker variants — replacing a `-CH2-NH-` linker with `-C(=O)NH-` or `-O-` removes a basic center (often dropping hERG risk), while `-CH2CH2- → alkyne` or `1,2-cyclopropyl` freezes torsion.
- For PROTAC / bifunctional linkers, combine `homologate` and `rigidify` (`1,4-piperazine`, `alkyne`) to replace flexible alkyl/PEG segments with rigid, lower-entropy spacers.
