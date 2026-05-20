# Cyclizer

Generate simple cyclized products from one input SMILES and write them to
`cyclized.sdf`.

The repo also includes `bioisosteres.py`, which enumerates common
bioisosteric replacements from one input SMILES and writes them to
`bioisosteres.sdf`.

`fragment_replace.py` fragments an input molecule with BRICS bonds, swaps one
fragment at a time with similarly sized common medicinal chemistry fragments,
reconnects the original fragment graph, and writes the resulting analogs to
`results/fragment_replacements.sdf`.

## Install

```bash
python3 -m pip install -r requirements.txt
```

## Run

```bash
python3 cyclize.py 'CCCCC'
```

Generate bioisosteric analogs:

```bash
python3 bioisosteres.py 'CCOc1ccc(Cl)cc1C(=O)O'
```

Generate fragment-replacement analogs:

```bash
python3 fragment_replace.py 'CCOc1ccc(Cl)cc1C(=O)O'
```

Use `-o` to choose another output file:

```bash
python3 cyclize.py 'c1ccccc1' -o benzene_cyclized.sdf
python3 bioisosteres.py 'CC(=O)O' -o acid_bioisosteres.sdf
python3 fragment_replace.py 'CCOc1ccc(Cl)cc1C(=O)O' -o results/analogs.sdf
```

List the available bioisostere pairs:

```bash
python3 bioisosteres.py --list-rules
```

List the size-grouped common fragment hashtable:

```bash
python3 fragment_replace.py --list-fragments
```

## Rules Implemented

- Candidate atoms are atoms with at least one implicit hydrogen, so an added
  single bond can replace that hydrogen.
- Graph distance is the number of atoms between the endpoint atoms on the
  shortest path.
- Pairs whose internal shortest path contains more than two aromatic atoms are
  skipped.
- If both endpoints are aromatic and have distance `0`, the script adds 3- and
  4-carbon bridges to form nominal 5- and 6-member rings.
- If at least one endpoint is not aromatic and distance is from `1` to `7`, the
  script adds a direct bond and saves the product.
- For those non-both-aromatic pairs, the script also adds carbon bridges of up
  to `7 - distance` atoms, while keeping the nominal generated ring size between
  3 and 7.

Each SDF record includes product metadata: rule, atom pair, graph internal atom
count, added atom count, and nominal ring size.

## Bioisosteres Implemented

The bioisostere script stores the replacement pairs in the `BIOISOSTERE_PAIRS`
dictionary and applies each pair in both directions.

- Fluoro/chloro
- Chloro/bromo
- Hydroxyl/thiol
- Ether/thioether
- Carboxylic acid/tetrazole
- Ester/secondary amide
- Tertiary amide/tertiary sulfonamide
- Phenyl/4-pyridyl
- Isopropyl/cyclopropyl

Each SDF record includes product metadata: bioisostere pair, replacement rule,
source fragment, target fragment, and reaction SMARTS.

## Fragment Replacements

The fragment-replacement script stores common medicinal chemistry fragments in
the `COMMON_FRAGMENTS_BY_SIZE` hashtable, where each key is a fragment heavy
atom count and each value is a list of fragments of that size. Replacements are
filtered to fragments with the same BRICS attachment labels and a similar size.
BRICS aromatic labels `14` and `16` are also treated as a compatible attachment
family so heteroaryl linkers can be exchanged with aryl or related heteroaryl
fragments.

- Input SMILES is converted to an RDKit molecule.
- The molecule is fragmented at BRICS bonds.
- Each fragment is replaced once with compatible fragments from the size-grouped
  hashtable.
- The unchanged original fragments and the replacement fragment are reconnected
  through the original BRICS bond graph.
- Valid, unique products are written to SDF.

Useful options:

```bash
python3 fragment_replace.py 'CCOc1ccc(Cl)cc1C(=O)O' --size-tolerance 2
python3 fragment_replace.py 'CCOc1ccc(Cl)cc1C(=O)O' --max-replacements-per-fragment 10
```

The built-in fragment table is only a seed library. To make the search larger
and more project-specific, add external fragments or mine BRICS fragments from a
SMILES collection:

```bash
python3 fragment_replace.py 'CCOc1ccc(Cl)cc1C(=O)O' \
  --fragment-library my_fragments.smi

python3 fragment_replace.py 'CCOc1ccc(Cl)cc1C(=O)O' \
  --mine-fragments-from chembl_subset.smi \
  --min-mined-frequency 3 \
  --max-library-fragment-size 30
```

`--fragment-library` expects labeled replacement fragment SMILES such as
`[16*]c1ccccc1 phenyl`. `--mine-fragments-from` expects ordinary molecule
SMILES; the script fragments those molecules with BRICS and merges the mined
fragments into the same size-grouped hashtable. Both options can be repeated.
Use `--list-fragments` with those options to inspect the merged library. See
`examples/extra_fragments.smi` and `examples/mining_molecules.smi` for small
format examples.

Each SDF record includes product metadata: original SMILES, replaced fragment
index, source fragment, replacement fragment, replacement name, fragment sizes,
and BRICS attachment labels.
