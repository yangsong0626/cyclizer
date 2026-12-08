# MedChem Design Skills

> Modular RDKit **medicinal chemistry molecular design & structural ideation** toolkit and ready-to-use **AI Agent Skills** (formerly `cyclizer`).

Generate chemically valid, metadata-rich `.sdf` and `.csv` analog libraries from any input SMILES — covering **bioisosteres, N-walk / F-walk / Magic Methyl scans, intramolecular cyclization, BRICS fragment hopping, ring morphing, linker design, and deconstruction/growing** — cleanly decoupled from downstream ADMET, docking, FEP, or visual triage (e.g., [Chemva](https://github.com/yangsong0626/chemva)).

---

## Visual Examples (Real RDKit Outputs)

> In every panel below, the **teal bar** marks the parent compound and **coral highlights** show the newly introduced atoms/bonds relative to the parent MCS. Every structure was generated directly by this repository (`python3 examples/generate_showcase.py`).

### 1. Classical & 3D Bioisosteres — Ibuprofen (`medchem-bioisostere`)

Replace carboxylic acids (`tetrazole`, `acylsulfonamide`, `1,2,4-oxadiazol-5-one`, `hydroxamic acid`), escape flatland (`para-phenylene → 1,3-BCP`, raising $F\text{sp}^3$ from `0.46` → `0.92`), rigidify `iPr → cPr`, or block benzylic oxidation (`CH2 → gem-CF2`):

```bash
python3 scripts/bioisosteres.py 'CC(C)Cc1ccc(C(C)C(=O)O)cc1' \
  -o results/ibu_bioisosteres.sdf --csv results/ibu_bioisosteres.csv
```

![Bioisostere replacements on Ibuprofen](docs/examples/bioisostere_ibuprofen.png)

---

### 2. Systematic N-Walk, F-Walk & Magic Methyl Scan (`medchem-atom-walk`)

Systematically scan aromatic `cH → n` (dropping `cLogP` by `-0.61` per nitrogen and probing ortho intramolecular H-bonds), block CYP soft spots with `Ar-F`, and test **Magic Methyl** ortho-twists around an amide lead:

```bash
python3 scripts/atom_walk.py 'Cc1ccc(NC(=O)c2ccccc2)cc1' \
  --mode n-walk,f-walk,methyl-walk --depth 1 --scope aromatic \
  -o results/benzamide_walks.sdf --csv results/benzamide_walks.csv
```

![N-walk, F-walk, and Magic Methyl scan on a benzamide lead](docs/examples/atom_walk_benzamide.png)

---

### 3. Intramolecular Cyclization & Ring Morphing (`medchem-cyclization` + `medchem-ring-morph`)

- **Top row (`cyclize.py`)**: Lock flexible ortho-ethoxy/acetanilide chains into 5-membered dihydrobenzofuran/oxindole rings or ortho-fused oxygen heterocycles, dropping rotatable bonds and masking H-bond donors.
- **Bottom row (`ring_morph.py`)**: Saturate flat phenyl → cyclohexyl (`Fsp3: 0.42 → 0.92`), install a **spiro-oxetane** (`ΔcLogP = -0.37`), or bridge a piperidine into a locked bicyclic scaffold.

```bash
python3 scripts/cyclize.py 'CCOc1ccc(Cl)cc1NC(=O)C' \
  --linker-atom C,O --min-ring-size 5 --max-ring-size 6 -o results/cyclized.sdf

python3 scripts/ring_morph.py 'O=C(Nc1ccccc1)N1CCCCC1' \
  --mode all -o results/ring_morph.sdf --csv results/ring_morph.csv
```

![Intramolecular cyclization and ring morphing examples](docs/examples/cyclization_ring_morph.png)

---

### 4. BRICS Fragment Hopping & Linker Rigidification (`medchem-fragment-hopping` + `medchem-linker-design`)

- **Top row (`fragment_replace.py`)**: Swap aromatic rings across retrosynthetically accessible BRICS bonds (`phenyl → 4-pyridyl / thiazolyl / pyrazinyl`, dropping `cLogP` up to `-1.21`), or mine custom fragments from your own series via `--mine-fragments-from`.
- **Bottom row (`linker_design.py`)**: Automatically detect inter-ring linkers and rigidify `-CH2CH2-` into an **alkyne** or **1,2-cyclopropyl**, or swap `-CH2- → -CF2-` to block metabolic oxidation.

```bash
python3 scripts/fragment_replace.py 'CCOc1ccc(Cl)cc1C(=O)Nc1ccccc1' \
  --size-tolerance 2 -o results/fragment_hops.sdf

python3 scripts/linker_design.py 'c1ccccc1CCOc2ccc(Cl)cc2' \
  --mode all -o results/linker_ideas.sdf --csv results/linker_ideas.csv
```

![BRICS fragment hopping and linker design examples](docs/examples/fragment_linker_showcase.png)

---

### 5. End-to-End Multi-Strategy Ideation → Triage-Ready Table (`medchem-design`)

**Example AI Agent Prompt** (once the skills are loaded in Antigravity / any `SKILL.md` agent):
> *"Run bioisostere replacement, aromatic N-walk + F-walk, ring saturation, and pruning on Ibuprofen (`CC(C)Cc1ccc(C(C)C(=O)O)cc1`), then merge all unique designs into one CSV/SDF ready for downstream triage."*

**Underlying CLI pipeline** (produces [`examples/ibuprofen_ideation.csv`](examples/ibuprofen_ideation.csv) and [`examples/ibuprofen_ideation.sdf`](examples/ibuprofen_ideation.sdf) — 19 unique analogs):

```bash
IBU='CC(C)Cc1ccc(C(C)C(=O)O)cc1'
python3 scripts/bioisosteres.py "$IBU" -o results/bio.sdf
python3 scripts/atom_walk.py    "$IBU" --mode n-walk,f-walk --scope aromatic -o results/walk.sdf
python3 scripts/ring_morph.py   "$IBU" --mode saturate -o results/ring.sdf
python3 scripts/deconstruct.py  "$IBU" --mode prune -o results/prune.sdf
python3 scripts/combine_designs.py results/*.sdf \
  -o examples/ibuprofen_ideation.sdf --csv examples/ibuprofen_ideation.csv
```

**Sample rows from [`examples/ibuprofen_ideation.csv`](examples/ibuprofen_ideation.csv)** (ready to filter, dock, or open directly in [Chemva](https://github.com/yangsong0626/chemva)):

| SMILES | Design Skill | Transformation | MW | cLogP | TPSA | Fsp3 | QED |
|---|---|---|---:|---:|---:|---:|---:|
| `CC(C)Cc1ccc(C(C)c2nn[nH]n2)cc1` | `medchem-bioisostere` | `carboxylic_acid_to_tetrazole` | 230.31 | 2.55 | 54.46 | 0.462 | 0.878 |
| `CC(C)Cc1ccc(C(C)C(=O)NS(C)(=O)=O)cc1` | `medchem-bioisostere` | `carboxylic_acid_to_methyl_acylsulfonamide` | 283.39 | 2.06 | 63.24 | 0.500 | 0.899 |
| `CC(C)Cc1ccc(C(C)c2noc(=O)[nH]2)cc1` | `medchem-bioisostere` | `carboxylic_acid_to_oxadiazolone` | 246.31 | 2.71 | 58.89 | 0.429 | 0.902 |
| `CC(C)CC12CC(C(C)C(=O)O)(C1)C2` | `medchem-bioisostere` | `para_phenylene_to_1_3_bcp_linker` | 196.29 | 2.92 | 37.30 | **0.917** | 0.750 |
| `CC(C)Cc1ccc(C(C)C(=O)O)cn1` | `medchem-atom-walk` | `cH->n (x1)` | 207.27 | **2.47** | 50.19 | 0.500 | 0.825 |
| `CC(C)Cc1ccc(C(C)C(=O)O)cc1F` | `medchem-atom-walk` | `ArC-H->F` | 224.27 | 3.21 | 37.30 | 0.462 | 0.852 |
| `CC(C)CC1CCC(C(C)C(=O)O)CC1` | `medchem-ring-morph` | `para_phenylene_to_1_4_cyclohexylene` | 212.33 | 3.18 | 37.30 | **0.923** | 0.807 |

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

This repository ships ready-to-discover skills under `.agents/skills/` (compatible with **Google Antigravity** and any coding agent supporting `SKILL.md` discovery):

- **Workspace mode**: Clone this repo and open it in your agent IDE — all 8 `medchem-*` skills are auto-discovered.
- **Global Antigravity plugin**: Copy `plugin.json`, `scripts/`, and `.agents/skills/` (as `skills/`) into `~/.gemini/config/plugins/medchem-design/`.

### 3. Regenerate the visual examples

```bash
python3 examples/generate_showcase.py
```

> **Backward compatibility**: Top-level `cyclize.py`, `bioisosteres.py`, and `fragment_replace.py` remain available and delegate directly to `scripts/`.

---

## Repository Layout

```text
.agents/skills/          Portable SKILL.md definitions for all 8 medchem design skills
scripts/                 Modular RDKit ideation engines + shared _chem_io.py & combine_designs.py
docs/examples/           Rendered 2D structure showcase grids (with MCS diff highlights)
examples/                Reproducible showcase generator + sample Ibuprofen SDF/CSV & SMILES libraries
plugin.json              Antigravity plugin manifest
cyclize.py               Backward-compatible wrapper -> scripts/cyclize.py
bioisosteres.py          Backward-compatible wrapper -> scripts/bioisosteres.py
fragment_replace.py      Backward-compatible wrapper -> scripts/fragment_replace.py
requirements.txt         Python dependency (rdkit)
LICENSE                  MIT License
```

## License

MIT License — see [LICENSE](LICENSE).
