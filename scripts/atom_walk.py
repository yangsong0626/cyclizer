#!/usr/bin/env python3
"""Systematic medicinal chemistry atom & substituent walks (N-walk, F-walk, Magic-Methyl, R-walk, Ring-Hetero-walk)."""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path
from typing import Sequence

try:
    from rdkit import Chem
except ImportError as exc:
    raise SystemExit("RDKit is required. Install with: pip install rdkit") from exc

from _chem_io import canonical_smiles, parse_smiles, sanitize_or_none, write_csv, write_sdf


DEFAULT_OUTPUT = "atom_walk.sdf"
METADATA_COLUMNS = (
    "parent_smiles",
    "design_skill",
    "walk_mode",
    "mutated_atoms",
    "mutation",
    "rationale",
)

SUBSTITUENT_PRESETS: dict[str, tuple[str, str]] = {
    "F": ("[*]F", "Block metabolic soft spot / tune pKa and dipole"),
    "Cl": ("[*]Cl", "Probe lipophilic pocket and halogen bond"),
    "Me": ("[*]C", "Magic methyl: conformational twist / hydrophobic fill"),
    "OMe": ("[*]OC", "Electron-donating HBA probe"),
    "CF3": ("[*]C(F)(F)F", "Metabolically stable lipophilic electron-withdrawing group"),
    "CN": ("[*]C#N", "Polar linear HBA / lower cLogP"),
    "OH": ("[*]O", "Probe H-bond donor/acceptor interaction"),
    "NH2": ("[*]N", "Probe H-bond donor / polar interaction"),
    "cPr": ("[*]C1CC1", "Rigid small lipophilic probe"),
}

RING_HETERO_SWAPS: dict[str, tuple[int, str, str]] = {
    "O": (8, "CH2->O", "Drop cLogP and lower nearby amine pKa"),
    "NH": (7, "CH2->NH", "Introduce basic / HBD center"),
    "S": (16, "CH2->S", "Probe larger hydrophobic ring heteroatom"),
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run systematic N-walk, F-walk, gem-F-walk, Magic Methyl walk, substituent walk, or saturated ring heteroatom walk."
    )
    parser.add_argument("smiles", help="Input SMILES string.")
    parser.add_argument(
        "--mode",
        default="n-walk",
        help="Comma-separated modes: n-walk, f-walk, gem-f-walk, methyl-walk, sub-walk, ring-hetero-walk, all (default: n-walk).",
    )
    parser.add_argument("--depth", type=int, default=1, help="Number of simultaneous N-walk mutations (1 or 2, default: 1).")
    parser.add_argument(
        "--scope",
        choices=("aromatic", "aliphatic", "all"),
        default="all",
        help="Target C-H atom scope for f-walk/methyl-walk/sub-walk (default: all).",
    )
    parser.add_argument(
        "--substituents",
        default="F,Cl,Me,OMe,CF3,CN,OH",
        help="Comma-separated substituents for sub-walk (default: F,Cl,Me,OMe,CF3,CN,OH).",
    )
    parser.add_argument(
        "--atom-indices",
        default="",
        help="Optional comma-separated atom indices to restrict walk positions.",
    )
    parser.add_argument(
        "--allow-nn",
        action="store_true",
        help="Allow adjacent aromatic N-N bonds during depth>=2 N-walk (default: skip N-N unless enabled).",
    )
    parser.add_argument("-o", "--output", default=DEFAULT_OUTPUT, help=f"Output SDF path (default: {DEFAULT_OUTPUT}).")
    parser.add_argument("--csv", type=Path, default=None, help="Optional CSV output path.")
    return parser.parse_args()


def _attach_substituent(mol: Chem.Mol, atom_idx: int, sub_smiles: str) -> Chem.Mol | None:
    sub = Chem.MolFromSmiles(sub_smiles)
    if sub is None:
        return None
    dummy_indices = [a.GetIdx() for a in sub.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummy_indices) != 1:
        return None
    dummy_idx = dummy_indices[0]
    dummy = sub.GetAtomWithIdx(dummy_idx)
    if dummy.GetDegree() != 1:
        return None
    attach_neighbor = dummy.GetNeighbors()[0].GetIdx()

    combo = Chem.RWMol(mol)
    offset = combo.GetNumAtoms()
    combo.InsertMol(sub)
    combo.AddBond(atom_idx, offset + attach_neighbor, Chem.BondType.SINGLE)
    combo.RemoveAtom(offset + dummy_idx)
    return sanitize_or_none(combo.GetMol())


def _record(
    products: dict[str, Chem.Mol],
    mol: Chem.Mol | None,
    *,
    parent_smiles: str,
    walk_mode: str,
    mutated_atoms: Sequence[int],
    mutation: str,
    rationale: str,
) -> None:
    if mol is None:
        return
    smi = canonical_smiles(mol)
    if smi == parent_smiles or smi in products:
        return
    mol.SetProp("_Name", smi)
    mol.SetProp("parent_smiles", parent_smiles)
    mol.SetProp("design_skill", "medchem-atom-walk")
    mol.SetProp("walk_mode", walk_mode)
    mol.SetProp("mutated_atoms", ",".join(str(i) for i in mutated_atoms))
    mol.SetProp("mutation", mutation)
    mol.SetProp("rationale", rationale)
    products[smi] = mol


def run_n_walk(
    mol: Chem.Mol,
    products: dict[str, Chem.Mol],
    *,
    parent_smiles: str,
    depth: int,
    allowed_indices: set[int] | None,
    allow_nn: bool,
) -> None:
    # Unsubstituted aromatic CH atoms (in 6-membered or 5-membered aromatic rings with 1 H and degree 2)
    ch_indices = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetAtomicNum() == 6
        and a.GetIsAromatic()
        and a.GetTotalNumHs() == 1
        and a.GetDegree() == 2
        and (allowed_indices is None or a.GetIdx() in allowed_indices)
    ]
    for d in range(1, max(1, min(depth, 2)) + 1):
        for combo in combinations(ch_indices, d):
            rw = Chem.RWMol(mol)
            for idx in combo:
                atom = rw.GetAtomWithIdx(idx)
                atom.SetAtomicNum(7)
                atom.SetNumExplicitHs(0)
                atom.SetNoImplicit(False)
            prod = sanitize_or_none(rw.GetMol())
            if prod is None:
                continue
            if not allow_nn:
                has_new_nn = any(
                    prod.GetAtomWithIdx(i).GetAtomicNum() == 7
                    and any(nb.GetAtomicNum() == 7 for nb in prod.GetAtomWithIdx(i).GetNeighbors())
                    for i in combo
                )
                if has_new_nn:
                    continue
            _record(
                products,
                prod,
                parent_smiles=parent_smiles,
                walk_mode=f"n-walk-d{d}",
                mutated_atoms=combo,
                mutation=f"cH->n (x{d})",
                rationale="Aza-scan: drop cLogP, tune pKa/solubility, probe HBA, reduce CYP/hERG risk",
            )


def _ch_targets(mol: Chem.Mol, scope: str, allowed_indices: set[int] | None) -> list[int]:
    out: list[int] = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() != 6 or a.GetTotalNumHs() <= 0:
            continue
        if allowed_indices is not None and a.GetIdx() not in allowed_indices:
            continue
        if scope == "aromatic" and not a.GetIsAromatic():
            continue
        if scope == "aliphatic" and a.GetIsAromatic():
            continue
        out.append(a.GetIdx())
    return out


def run_substituent_walk(
    mol: Chem.Mol,
    products: dict[str, Chem.Mol],
    *,
    parent_smiles: str,
    walk_mode: str,
    substituents: Sequence[str],
    scope: str,
    allowed_indices: set[int] | None,
) -> None:
    targets = _ch_targets(mol, scope, allowed_indices)
    for idx in targets:
        is_arom = mol.GetAtomWithIdx(idx).GetIsAromatic()
        for sub_name in substituents:
            if sub_name in SUBSTITUENT_PRESETS:
                sub_smi, rationale = SUBSTITUENT_PRESETS[sub_name]
            else:
                sub_smi = sub_name if "*" in sub_name else f"[*]{sub_name}"
                rationale = f"Custom substituent scan: {sub_name}"
            prod = _attach_substituent(mol, idx, sub_smi)
            _record(
                products,
                prod,
                parent_smiles=parent_smiles,
                walk_mode=walk_mode,
                mutated_atoms=(idx,),
                mutation=f"{'Ar' if is_arom else 'sp3'}C-H->{sub_name}",
                rationale=rationale,
            )


def run_gem_f_walk(
    mol: Chem.Mol,
    products: dict[str, Chem.Mol],
    *,
    parent_smiles: str,
    allowed_indices: set[int] | None,
) -> None:
    for a in mol.GetAtoms():
        idx = a.GetIdx()
        if a.GetAtomicNum() != 6 or a.GetIsAromatic() or a.GetTotalNumHs() < 2:
            continue
        if allowed_indices is not None and idx not in allowed_indices:
            continue
        rw = Chem.RWMol(mol)
        for _ in range(2):
            f_idx = rw.AddAtom(Chem.Atom(9))
            rw.AddBond(idx, f_idx, Chem.BondType.SINGLE)
        prod = sanitize_or_none(rw.GetMol())
        _record(
            products,
            prod,
            parent_smiles=parent_smiles,
            walk_mode="gem-f-walk",
            mutated_atoms=(idx,),
            mutation="CH2->CF2",
            rationale="Block sp3 C-H oxidation and modulate neighboring pKa/dipole",
        )


def run_ring_hetero_walk(
    mol: Chem.Mol,
    products: dict[str, Chem.Mol],
    *,
    parent_smiles: str,
    allowed_indices: set[int] | None,
) -> None:
    for a in mol.GetAtoms():
        idx = a.GetIdx()
        if (
            a.GetAtomicNum() != 6
            or a.GetIsAromatic()
            or not a.IsInRing()
            or a.GetDegree() != 2
            or a.GetTotalNumHs() != 2
        ):
            continue
        if allowed_indices is not None and idx not in allowed_indices:
            continue
        # Skip positions already bonded to heteroatoms to avoid unstable hemiaminals/acetals/peroxides
        if any(nb.GetAtomicNum() not in (6,) for nb in a.GetNeighbors()):
            continue

        for sym, (atomic_num, label, rationale) in RING_HETERO_SWAPS.items():
            rw = Chem.RWMol(mol)
            atom = rw.GetAtomWithIdx(idx)
            atom.SetAtomicNum(atomic_num)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
            prod = sanitize_or_none(rw.GetMol())
            _record(
                products,
                prod,
                parent_smiles=parent_smiles,
                walk_mode="ring-hetero-walk",
                mutated_atoms=(idx,),
                mutation=label,
                rationale=rationale,
            )

        # Also CH2 -> C(=O) lactam/ketone walk inside saturated ring
        rw_co = Chem.RWMol(mol)
        o_idx = rw_co.AddAtom(Chem.Atom(8))
        rw_co.AddBond(idx, o_idx, Chem.BondType.DOUBLE)
        prod_co = sanitize_or_none(rw_co.GetMol())
        _record(
            products,
            prod_co,
            parent_smiles=parent_smiles,
            walk_mode="ring-hetero-walk",
            mutated_atoms=(idx,),
            mutation="CH2->C=O",
            rationale="Add polar HBA and lower cLogP / modulate ring conformation",
        )


def main() -> int:
    args = parse_args()
    mol = parse_smiles(args.smiles)
    parent_smiles = canonical_smiles(mol)

    modes = {m.strip().lower() for m in args.mode.split(",") if m.strip()}
    all_modes = {"n-walk", "f-walk", "gem-f-walk", "methyl-walk", "sub-walk", "ring-hetero-walk"}
    if "all" in modes:
        modes = set(all_modes)
    invalid = modes - all_modes
    if invalid:
        raise SystemExit(f"Unknown mode(s): {', '.join(sorted(invalid))}")

    allowed_indices: set[int] | None = None
    if args.atom_indices.strip():
        allowed_indices = {int(x.strip()) for x in args.atom_indices.split(",") if x.strip()}

    products: dict[str, Chem.Mol] = {}

    if "n-walk" in modes:
        run_n_walk(
            mol,
            products,
            parent_smiles=parent_smiles,
            depth=args.depth,
            allowed_indices=allowed_indices,
            allow_nn=args.allow_nn,
        )
    if "f-walk" in modes:
        run_substituent_walk(
            mol,
            products,
            parent_smiles=parent_smiles,
            walk_mode="f-walk",
            substituents=("F",),
            scope=args.scope,
            allowed_indices=allowed_indices,
        )
    if "gem-f-walk" in modes:
        run_gem_f_walk(mol, products, parent_smiles=parent_smiles, allowed_indices=allowed_indices)
    if "methyl-walk" in modes:
        run_substituent_walk(
            mol,
            products,
            parent_smiles=parent_smiles,
            walk_mode="methyl-walk",
            substituents=("Me",),
            scope=args.scope,
            allowed_indices=allowed_indices,
        )
    if "sub-walk" in modes:
        subs = [s.strip() for s in args.substituents.split(",") if s.strip()]
        run_substituent_walk(
            mol,
            products,
            parent_smiles=parent_smiles,
            walk_mode="sub-walk",
            substituents=subs,
            scope=args.scope,
            allowed_indices=allowed_indices,
        )
    if "ring-hetero-walk" in modes:
        run_ring_hetero_walk(mol, products, parent_smiles=parent_smiles, allowed_indices=allowed_indices)

    out_list = list(products.values())
    count = write_sdf(out_list, Path(args.output))
    print(f"Wrote {count} walk analogs to {args.output}")
    if args.csv:
        write_csv(out_list, args.csv, METADATA_COLUMNS)
        print(f"Wrote {count} rows to {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
