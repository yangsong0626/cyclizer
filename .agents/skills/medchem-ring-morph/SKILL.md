---
name: medchem-ring-morph
description: Medicinal chemistry ring morphing on a SMILES string: ring expansion and contraction (4-7 membered), Escape-from-Flatland saturation/dearomatization, ring opening (de-cyclization), and spiro or bridged bicyclic ring morphing. Use when asked to expand/contract rings, saturate aromatic rings, raise Fsp3, open rings, or design spiro/bridged analogs.
---

# MedChem Ring Morphing (Expand / Contract / Saturate / Open / Spiro / Bridge)

Systematically transforms ring systems to tune exit-vector geometry, escape flatland (increase $F\text{sp}^3$ and solubility), test whether a ring is strictly required, or introduce modern spiro/bridged 3D scaffolds.

## Script Location

`scripts/ring_morph.py`

## Modes Supported

| Mode (`--mode`) | Transformation | Medicinal Chemistry Purpose |
|---|---|---|
| `expand` | Insert `CH2` into non-aromatic 4–6 membered rings (`4→5`, `5→6`, `6→7`) | Adjust exit vector angle & ring pucker (e.g., pyrrolidine → piperidine → azepane) |
| `contract` | Delete `CH2` from non-aromatic 5–7 membered rings (`7→6`, `6→5`, `5→4`) | Trim MW/cLogP and tighten conformation (e.g., piperidine → pyrrolidine → azetidine) |
| `saturate` | `Ph→cHex`, `para-Ph→1,4-cHex`, `Py→Pip`, `indole→indoline`, `quinoline→THQ` (and `cHex→Ph`) | **Escape from Flatland**: break crystal packing, raise $F\text{sp}^3$, improve aqueous solubility |
| `open` | Cleave non-aromatic ring single bonds (de-cyclization) | Inverse of `medchem-cyclization`: test whether ring rigidity is actually needed and simplify synthesis |
| `spiro` | Convert saturated ring `CH2` → `spiro-cyclopropyl`, `spiro-oxetanyl`, `spiro-azetidinyl` | Block oxidative ring metabolism, lower cLogP (oxetane), create patented 3D motifs |
| `bridge` | Add 1- or 2-carbon bridge across 1,3 or 1,4 carbons of saturated 6-membered rings | Generate tropane / 2-azabicyclo[2.2.1]heptane / [2.2.2]octane locked conformers |

## Usage

Run all ring morphs on a molecule:
```bash
python3 scripts/ring_morph.py \
  'O=C(Nc1ccccc1)N1CCCCC1' --mode all \
  -o ring_morph.sdf --csv ring_morph.csv
```

Focus on Escape-from-Flatland (saturation + spiro + bridged):
```bash
python3 scripts/ring_morph.py \
  'O=C(Nc1ccccc1)N1CCCCC1' --mode saturate,spiro,bridge \
  -o flatland_morph.sdf --csv flatland_morph.csv
```

Ring size walk only (expand + contract):
```bash
python3 scripts/ring_morph.py \
  'O=C(Nc1ccccc1)N1CCCCC1' --mode expand,contract \
  -o ring_size_walk.sdf --csv ring_size_walk.csv
```

## Medicinal Chemistry Notes

- Highlight `ΔFsp3` and `ΔcLogP` when comparing `saturate` and `spiro-oxetane` analogs to the parent.
- Note that `saturate` on `1,4-disubstituted` rings and `bridge` morphs introduce stereochemistry (cis/trans or endo/exo isomers) that should be enumerated/checked during downstream 3D triage.
