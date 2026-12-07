#!/usr/bin/env python3
"""Medicinal chemistry deconstruction (molecular pruning / minimal pharmacophore) and fragment growing vectors."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Sequence

try:
    from rdkit import Chem
    from rdkit.Chem import BRICS
except ImportError as exc:
    raise SystemExit("RDKit is required. Install with: pip install rdkit") from exc

from _chem_io import canonical_smiles, parse_smiles, sanitize_or_none, write_csv, write_sdf


DEFAULT_OUTPUT = "deconstruct.sdf"
METADATA_COLUMNS = (
    "parent_smiles",
    "design_skill",
    "action",
    "site",
    "group",
    "rationale",
)

GROW_PROBES: dict[str, tuple[str, str]] = {
    "Me": ("[*]C", "Small lipophilic / magic methyl probe"),
    "Et": ("[*]CC", "Short alkyl extension"),
    "cPr": ("[*]C1CC1", "Rigid small hydrophobic cap"),
    "F": ("[*]F", "Electronic/metabolic fluorine probe"),
    "Cl": ("[*]Cl", "Lipophilic halogen probe"),
    "CN": ("[*]C#N", "Linear polar HBA probe"),
    "OMe": ("[*]OC", "Electron-rich HBA methoxy probe"),
    "CF3": ("[*]C(F)(F)F", "Metabolically robust lipophilic EWG"),
    "OH": ("[*]O", "Polar HBD/HBA hydroxyl probe"),
    "NH2": ("[*]N", "Polar HBD amine probe"),
    "CH2OH": ("[*]CO", "Flexible HBD hydroxymethyl probe"),
    "CONH2": ("[*]C(=O)N", "Bidentate HBD/HBA carboxamide probe"),
    "oxetane": ("[*]C1COC1", "3D polar oxetane solubilizing cap"),
    "morpholine": ("[*]N1CCOCC1", "Solubilizing saturated heterocycle"),
    "Ph": ("[*]c1ccccc1", "Aromatic ring growth"),
    "4-Py": ("[*]c1ccncc1", "Polar heteroaromatic growth"),
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prune peripheral groups/rings to map minimal pharmacophore, or grow curated fragments from open vectors."
    )
    parser.add_argument("smiles", help="Input SMILES string.")
    parser.add_argument(
        "--mode",
        choices=("prune", "grow", "both"),
        default="prune",
        help="Mode: prune (deletion SAR), grow (vector elaboration), or both (default: prune).",
    )
    parser.add_argument(
        "--probes",
        default="Me,F,Cl,CN,OMe,CF3,OH,NH2,cPr,CH2OH,CONH2",
        help="Comma-separated probe names (or custom SMILES) for grow mode.",
    )
    parser.add_argument(
        "--atom-indices",
        default="",
        help="Optional comma-separated atom indices to restrict grow vectors.",
    )
    parser.add_argument("--min-heavy-atoms", type=int, default=6, help="Minimum remaining heavy atoms when pruning (default: 6).")
    parser.add_argument("-o", "--output", default=DEFAULT_OUTPUT, help=f"Output SDF path (default: {DEFAULT_OUTPUT}).")
    parser.add_argument("--csv", type=Path, default=None, help="Optional CSV output path.")
    return parser.parse_args()


def _record(
    products: dict[str, Chem.Mol],
    mol: Chem.Mol | None,
    *,
    parent_smiles: str,
    action: str,
    site: str,
    group: str,
    rationale: str,
) -> None:
    if mol is None:
        return
    smi = canonical_smiles(mol)
    if smi == parent_smiles or smi in products:
        return
    mol.SetProp("_Name", smi)
    mol.SetProp("parent_smiles", parent_smiles)
    mol.SetProp("design_skill", "medchem-deconstruct")
    mol.SetProp("action", action)
    mol.SetProp("site", site)
    mol.SetProp("group", group)
    mol.SetProp("rationale", rationale)
    products[smi] = mol


def run_prune(mol: Chem.Mol, products: dict[str, Chem.Mol], *, parent_smiles: str, min_heavy: int) -> None:
    # 1. Remove single terminal heavy atoms (F, Cl, Br, Me, OH, NH2, =O on non-ring if single-bonded)
    for atom in mol.GetAtoms():
        if atom.GetDegree() != 1 or atom.IsInRing():
            continue
        bond = atom.GetBonds()[0]
        if bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        idx = atom.GetIdx()
        nb_idx = bond.GetOtherAtomIdx(idx)
        rw = Chem.RWMol(mol)
        rw.RemoveAtom(idx)
        prod = sanitize_or_none(rw.GetMol())
        if prod is not None and prod.GetNumHeavyAtoms() >= min_heavy:
            _record(
                products,
                prod,
                parent_smiles=parent_smiles,
                action="prune_terminal_atom",
                site=f"atom_{nb_idx}",
                group=f"-{atom.GetSymbol()}",
                rationale="Matched-pair deletion: test whether terminal substituent drives potency or only adds MW/LogP",
            )

    # 2. Cleave any single exocyclic non-ring bond and keep the larger core (>= min_heavy)
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        b_idx = bond.GetIdx()
        frag_mol = Chem.FragmentOnBonds(mol, [b_idx], addDummies=False)
        frags = Chem.GetMolFrags(frag_mol, asMols=True, sanitizeFrags=False)
        if len(frags) != 2:
            continue
        s0, s1 = sanitize_or_none(frags[0]), sanitize_or_none(frags[1])
        if s0 is None or s1 is None:
            continue
        # Keep each fragment that is large enough and strictly smaller than parent
        for kept, dropped in ((s0, s1), (s1, s0)):
            if kept.GetNumHeavyAtoms() >= min_heavy and dropped.GetNumHeavyAtoms() >= 2:
                _record(
                    products,
                    kept,
                    parent_smiles=parent_smiles,
                    action="prune_group",
                    site=f"bond_{bond.GetBeginAtomIdx()}_{bond.GetEndAtomIdx()}",
                    group=f"-{canonical_smiles(dropped)}",
                    rationale="Deconstruction: remove peripheral group/ring to map minimal pharmacophore & improve LE",
                )


def _attach(mol: Chem.Mol, atom_idx: int, probe_smi: str) -> Chem.Mol | None:
    sub = Chem.MolFromSmiles(probe_smi)
    if sub is None:
        return None
    dummies = [a.GetIdx() for a in sub.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 1:
        return None
    d_idx = dummies[0]
    nb = sub.GetAtomWithIdx(d_idx).GetNeighbors()[0].GetIdx()
    rw = Chem.RWMol(mol)
    offset = rw.GetNumAtoms()
    rw.InsertMol(sub)
    rw.AddBond(atom_idx, offset + nb, Chem.BondType.SINGLE)
    rw.RemoveAtom(offset + d_idx)
    return sanitize_or_none(rw.GetMol())


def run_grow(
    mol: Chem.Mol,
    products: dict[str, Chem.Mol],
    *,
    parent_smiles: str,
    probes: Sequence[str],
    allowed_indices: set[int] | None,
) -> None:
    vectors = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetAtomicNum() in (6, 7)
        and a.GetTotalNumHs() > 0
        and (allowed_indices is None or a.GetIdx() in allowed_indices)
    ]
    for idx in vectors:
        for probe_name in probes:
            if probe_name in GROW_PROBES:
                p_smi, rationale = GROW_PROBES[probe_name]
            else:
                p_smi = probe_name if "*" in probe_name else f"[*]{probe_name}"
                rationale = f"Custom fragment growth: {probe_name}"
            prod = _attach(mol, idx, p_smi)
            _record(
                products,
                prod,
                parent_smiles=parent_smiles,
                action="grow",
                site=f"atom_{idx}",
                group=f"+{probe_name}",
                rationale=rationale,
            )


def main() -> int:
    args = parse_args()
    mol = parse_smiles(args.smiles)
    parent_smiles = canonical_smiles(mol)

    allowed_indices: set[int] | None = None
    if args.atom_indices.strip():
        allowed_indices = {int(x.strip()) for x in args.atom_indices.split(",") if x.strip()}

    products: dict[str, Chem.Mol] = {}

    if args.mode in ("prune", "both"):
        run_prune(mol, products, parent_smiles=parent_smiles, min_heavy=args.min_heavy_atoms)
    if args.mode in ("grow", "both"):
        probes = [p.strip() for p in args.probes.split(",") if p.strip()]
        run_grow(mol, products, parent_smiles=parent_smiles, probes=probes, allowed_indices=allowed_indices)

    out_list = list(products.values())
    count = write_sdf(out_list, Path(args.output))
    print(f"Wrote {count} deconstruct/grow analogs to {args.output}")
    if args.csv:
        write_csv(out_list, args.csv, METADATA_COLUMNS)
        print(f"Wrote {count} rows to {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
