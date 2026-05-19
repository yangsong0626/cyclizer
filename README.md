# Cyclizer

Generate simple cyclized products from one input SMILES and write them to
`cyclized.sdf`.

## Install

```bash
python3 -m pip install -r requirements.txt
```

## Run

```bash
python3 cyclize.py 'CCCCC'
```

Use `-o` to choose another output file:

```bash
python3 cyclize.py 'c1ccccc1' -o benzene_cyclized.sdf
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
