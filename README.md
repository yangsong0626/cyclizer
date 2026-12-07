# MedChem Design Skills

> Modular RDKit **medicinal chemistry molecular design & structural ideation** toolkit and ready-to-use **AI Agent Skills** (formerly `cyclizer`).

Generate chemically valid, metadata-rich `.sdf` and `.csv` analog libraries from any input SMILES — covering **bioisosteres, N-walk / F-walk / Magic Methyl scans, intramolecular cyclization, BRICS fragment hopping, ring morphing, linker design, and deconstruction/growing** — cleanly decoupled from downstream ADMET, docking, FEP, or visual triage (e.g., [Chemva](https://github.com/yangsong0626/chemva)).

---

## Included Skills & RDKit Engines (8)

| Skill (`.agents/skills/`) | CLI Script (`scripts/`) | Structural Ideation Capabilities |
|---|---|---|
| **`medchem-bioisostere`** | `scripts/bioisosteres.py` | **36 bidirectional pairs (72 rules)** across `halogen`, `acid` (tetrazole, acylsulfonamide, oxadiazolone, hydroxamic acid), `amide` (reverse amide, 1,2,3-triazole, 1,2,4-oxadiazole, sulfonamide, oxetane, CF₂), `linker`, `aryl`, and `flatland` (para-Ph↔1,3-BCP, tBu↔BCP, piperidine↔morpholine, cHex↔THP) |
| **`medchem-atom-walk`** | `scripts/atom_walk.py` | **N-walk** (single & diazine depth-2 aza-scan), **F-walk** (fluorine scan), **gem-F-walk** (`CH2→CF2`), **Magic Methyl walk**, general **R-group substituent walk**, and **saturated ring heteroatom walk** (`CH2→O/NH/S/C=O`) |
| **`medchem-cyclization`** | `scripts/cyclize.py` | Intramolecular cyclization & conformational locking: 3–7 membered direct ring closures, C/O/N bridges, and ortho-fused aromatic rings |
| **`medchem-fragment-hopping`** | `scripts/fragment_replace.py` | BRICS single-fragment replacement & scaffold hopping, size-grouped seed library (95+ fragments), aromatic label family (`14`↔`16`), external libraries, and `--mine-fragments-from` SMILES mining |
| **`medchem-ring-morph`** | `scripts/ring_morph.py` | Ring expansion/contraction (4–7 membered), Escape-from-Flatland saturation/dearomatization, ring opening (de-cyclization), spiro (`cPr`/`oxetane`/`azetidine`) & bridged bicyclic (`[2.2.1]`/`[2.2.2]`) morphing |
| **`medchem-linker-design`** | `scripts/linker_design.py` | Automatic inter-ring linker detection, homologation (`±1 CH2`), heteroatom swaps (`CH2/O/NH/NMe/S/CO/CF2`), amide/ester/sulfonamide inversion, and rigidification (`alkyne`, `trans-alkene`, `1,2-cPr`, `1,3-cBu`, `1,4-piperazine`) |
| **`medchem-deconstruct`** | `scripts/deconstruct.py` | Molecular pruning (matched-pair deletion / minimal pharmacophore mapping) and curated fragment growing vectors |
| **`medchem-design`** | `scripts/combine_designs.py` | Design strategist coordinator: routes high-level drug-design objectives to the right skills and merges all SDFs into one canonical-deduplicated `.sdf` + `.csv` for downstream triage |

Every output record is annotated with transformation rationale and lightweight physicochemical descriptors (`MW`, `cLogP`, `TPSA`, `HBD`, `HBA`, `RotB`, `Fsp3`, `QED`).

---

## Quick Start

### 1. Install dependencies

```bash
python3 -m pip install -r requirements.txt
```

### 2. Use as AI Agent Skills

This repository ships ready-to-discover skills under `.agents/skills/` (compatible with **Google Antigravity** and any agent supporting `SKILL.md` workspace discovery):

- **Workspace mode**: Clone this repo and open it in your agent IDE — all 8 `medchem-*` skills are auto-discovered.
- **Global Antigravity plugin**: Copy `plugin.json`, `scripts/`, and `.agents/skills/` (as `skills/`) into `~/.gemini/config/plugins/medchem-design/`.

Example prompts once loaded:
- *"Run an N-walk (depth 1) and aromatic F-walk on `Cc1ccc(NC(=O)c2ccccc2)cc1` and summarize the cLogP deltas."*
- *"Generate carboxylic acid and 3D Escape-from-Flatland bioisosteres for `CCOc1ccc(Cl)cc1C(=O)O`."*
- *"Hop the scaffold of this lead using BRICS fragments mined from `examples/mining_molecules.smi` and merge with ring-morph ideas for triage."*

### 3. Use directly from the CLI

```bash
# N-walk + F-walk + Magic Methyl scan
python3 scripts/atom_walk.py 'Cc1ccc(NC(=O)c2ccccc2)cc1' \
  --mode n-walk,f-walk,methyl-walk --scope aromatic \
  -o results/walks.sdf --csv results/walks.csv

# Classical & modern bioisosteres (filter by category or run all)
python3 scripts/bioisosteres.py 'CCOc1ccc(Cl)cc1C(=O)O' \
  --category acid,halogen,flatland \
  -o results/bioisosteres.sdf --csv results/bioisosteres.csv

# Intramolecular cyclization (5- and 6-membered C/O bridges)
python3 scripts/cyclize.py 'CCOc1ccc(Cl)cc1NC(=O)C' \
  --linker-atom C,O --min-ring-size 5 --max-ring-size 6 \
  -o results/cyclized.sdf --csv results/cyclized.csv

# BRICS fragment replacement (+ project SMILES mining)
python3 scripts/fragment_replace.py 'CCOc1ccc(Cl)cc1C(=O)Nc1ccccc1' \
  --mine-fragments-from examples/mining_molecules.smi \
  --size-tolerance 2 \
  -o results/fragment_hops.sdf --csv results/fragment_hops.csv

# Ring morphing (expand, contract, saturate, open, spiro, bridge)
python3 scripts/ring_morph.py 'O=C(Nc1ccccc1)N1CCCCC1' --mode all \
  -o results/ring_morph.sdf --csv results/ring_morph.csv

# Linker homologation, swap, inversion & rigidification
python3 scripts/linker_design.py 'c1ccccc1CCOc2ccc(Cl)cc2' --mode all \
  -o results/linker_ideas.sdf --csv results/linker_ideas.csv

# Pruning (minimal pharmacophore) & fragment growing
python3 scripts/deconstruct.py 'CCOc1ccc(Cl)cc1C(=O)Nc1ccc(C)cc1' --mode prune \
  -o results/pruned.sdf --csv results/pruned.csv

# Merge & deduplicate multiple design runs into one triage-ready SDF + CSV
python3 scripts/combine_designs.py results/*.sdf \
  -o results/all_designs.sdf --csv results/all_designs.csv
```

> **Backward compatibility**: Top-level `cyclize.py`, `bioisosteres.py`, and `fragment_replace.py` remain available and delegate directly to `scripts/`.

---

## Repository Layout

```text
.agents/skills/          Portable SKILL.md definitions for all 8 medchem design skills
scripts/                 Modular RDKit ideation engines + shared _chem_io.py & combine_designs.py
examples/                Sample external fragment & BRICS mining SMILES files
plugin.json              Antigravity plugin manifest
cyclize.py               Backward-compatible wrapper -> scripts/cyclize.py
bioisosteres.py          Backward-compatible wrapper -> scripts/bioisosteres.py
fragment_replace.py      Backward-compatible wrapper -> scripts/fragment_replace.py
requirements.txt         Python dependency (rdkit)
LICENSE                  MIT License
```

## License

MIT License — see [LICENSE](LICENSE).
