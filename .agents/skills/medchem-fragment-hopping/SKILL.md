---
name: medchem-fragment-hopping
description: BRICS fragment replacement and scaffold hopping on a SMILES string. Fragments a molecule at retrosynthetically accessible BRICS bonds, swaps one fragment at a time with similarly sized medicinal chemistry fragments (or fragments mined from a user SMILES library), and reconnects the graph. Use when asked for scaffold hopping, core replacement, BRICS fragment swapping, or fragment mining from a compound series.
---

# MedChem BRICS Fragment Replacement & Scaffold Hopping

Performs synthetically sensible single-fragment replacements and core scaffold hopping by cleaving a lead at BRICS bonds, swapping each fragment with size-matched, attachment-compatible medicinal chemistry building blocks, and reconnecting the original graph.

## Script Location

`scripts/fragment_replace.py`

## Key Capabilities

- **Built-in curated seed library**: 95+ common terminal groups, aromatic/heteroaromatic rings, linkers, and 2-point cores indexed by heavy-atom count (`COMMON_FRAGMENTS_BY_SIZE`), including modern 3D fragments (`oxetanyl`, `bcp_terminal`, `difluoromethoxy`).
- **Aromatic attachment compatibility**: treats BRICS labels `14` and `16` as a compatible family so 5-membered heteroaryls (pyrazole, thiazole, furan, oxazole, thiophene) can hop directly with 6-membered aryl/pyridyl/pyrimidinyl cores.
- **Custom & mined libraries**:
  - `--fragment-library <file.smi>` adds user-curated BRICS-labeled fragments (e.g., `[16*]c1cccnc1 3_pyridyl`).
  - `--mine-fragments-from <molecules.smi>` automatically BRICS-fragments a ChEMBL subset, approved-drug list, or internal project series and merges high-frequency building blocks (`--min-mined-frequency`) into the search table.

## Usage

Inspect built-in size-grouped fragments:
```bash
python3 scripts/fragment_replace.py --list-fragments
```

Run BRICS fragment hopping on a lead SMILES:
```bash
python3 scripts/fragment_replace.py \
  'CCOc1ccc(Cl)cc1C(=O)Nc1ccccc1' \
  --size-tolerance 2 --max-replacements-per-fragment 20 \
  -o fragment_hops.sdf --csv fragment_hops.csv
```

Mine project-specific fragments from a SMILES collection (e.g., series actives or ChEMBL target ligands):
```bash
python3 scripts/fragment_replace.py \
  'CCOc1ccc(Cl)cc1C(=O)Nc1ccccc1' \
  --mine-fragments-from project_actives.smi \
  --min-mined-frequency 2 --size-tolerance 2 \
  -o project_hops.sdf --csv project_hops.csv
```

## Medicinal Chemistry Guidance

- **Core hopping (2-point fragments)**: look specifically at products where `attachment_labels` has 2 labels (e.g., `14,16` or `16,16`) — these represent true central-core scaffold hops for IP novelty.
- **Terminal cap swapping (1-point fragments)**: useful for SAR exploration around R-groups while keeping synthetic routes (Suzuki/Buchwald/amide coupling) intact because BRICS bonds mirror standard med-chem coupling reactions.
- If the user has an internal SMILES file or ChEMBL dataset for the same target family, strongly recommend passing `--mine-fragments-from` to dramatically expand target-relevant fragment diversity.
