---
name: medchem-bioisostere
description: Enumerate classical and modern medicinal chemistry bioisosteric replacements for a SMILES string (halogens, carboxylic acids, amides/esters/ureas, linkers, heteroaryls, and 3D escape-from-flatland BCP/oxetane/morpholine swaps). Use when asked for bioisosteres, acid/amide/phenyl replacements, or functional group swaps.
---

# MedChem Bioisostere Replacement

Enumerates bidirectional classical and modern bioisosteric analogs using curated RDKit reaction SMARTS across 6 categories (`halogen`, `acid`, `amide`, `linker`, `aryl`, `flatland`).

## Script Location

`scripts/bioisosteres.py`

## Categories Covered (35 Bidirectional Pairs = 70 Rules)

- **`halogen`**: `F↔Cl`, `Cl↔Br`, `Cl↔CN`, `Cl↔CF3`, `Me↔CF3`, `OMe↔OCF3`, `OMe↔OCHF2`
- **`acid`**: `COOH↔tetrazole`, `COOH↔methyl acylsulfonamide`, `COOH↔1,2,4-oxadiazol-5-one`, `COOH↔hydroxamic acid`
- **`amide`**: `ester↔sec-amide`, `sec-amide↔reverse amide`, `sec-amide↔1,2,3-triazole`, `sec-amide↔1,2,4-oxadiazole`, `sec-amide↔sec-sulfonamide`, `tert-amide↔tert-sulfonamide`, `ketone↔oxetane`, `ketone↔gem-CF2`, `urea↔thiourea`
- **`linker`**: `OH↔SH`, `Ar-OH↔Ar-NH2`, `ether↔thioether`, `ether↔sec-amine`, `CH2↔CF2`
- **`aryl`**: `Ph↔4-Py / 3-Py / 2-Py / 5-pyrimidine / 2-thiophene / 2-thiazole`
- **`flatland`**: `iPr↔cPr`, `tBu↔BCP`, `para-phenylene↔1,3-BCP`, `piperidine↔morpholine`, `cyclohexyl↔4-THP`

## Usage

List available rules:
```bash
python3 scripts/bioisosteres.py --list-rules
```

Run all categories on a SMILES:
```bash
python3 scripts/bioisosteres.py \
  'CCOc1ccc(Cl)cc1C(=O)O' \
  -o bioisosteres.sdf --csv bioisosteres.csv
```

Restrict to specific categories (e.g., acid + flatland replacements):
```bash
python3 scripts/bioisosteres.py \
  'CCOc1ccc(Cl)cc1C(=O)O' \
  --category acid,flatland \
  -o acid_flatland.sdf --csv acid_flatland.csv
```

## Medicinal Chemistry Interpretation Guide

- **Acid replacements**: Highlight pKa retention (`tetrazole` ~4.9, `oxadiazolone` ~6.0, `acylsulfonamide` ~4.5–5.5) vs elimination of acyl-glucuronidation liability and gain in cell permeability.
- **Amide replacements**: Note `1,2,4-oxadiazole` removes an HBD (often improves CNS/MDCK permeability); `1,2,3-triazole` locks the trans-amide geometry; `reverse amide` flips the dipole and HBD/HBA vectors.
- **3D / Flatland swaps**: Highlight `ΔFsp3` and `ΔcLogP` gains from `para-phenylene → 1,3-BCP`, `ketone → oxetane`, and `piperidine → morpholine`.
- If the user wants a custom bioisostere pair not in the built-in table, either apply a quick RDKit `ReactionFromSmarts` one-liner or extend `BIOISOSTERE_PAIRS` in `scripts/bioisosteres.py`.
