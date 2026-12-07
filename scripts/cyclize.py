#!/usr/bin/env python3
"""Enumerate intramolecular cyclizations for a SMILES string.

Supports direct ring closure and 1-4 atom carbon/heteroatom bridges (3-7 membered
rings, plus ortho-fused 5/6-membered rings on adjacent aromatic atoms).
"""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path
from typing import Iterable, Sequence

try:
    from rdkit import Chem
except ImportError as exc:
    raise SystemExit("RDKit is required. Install with: pip install rdkit") from exc

from _chem_io import canonical_smiles, parse_smiles, write_csv, write_sdf


DEFAULT_OUTPUT = "cyclized.sdf"
METADATA_COLUMNS = (
    "parent_smiles",
    "design_skill",
    "rule",
    "atom_pair",
    "graph_internal_atoms",
    "added_atoms",
    "linker_atom",
    "nominal_ring_size",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate intramolecularly cyclized analogs from a SMILES."
    )
    parser.add_argument("smiles", help="Input SMILES string.")
    parser.add_argument("-o", "--output", default=DEFAULT_OUTPUT, help=f"Output SDF path (default: {DEFAULT_OUTPUT}).")
    parser.add_argument("--csv", type=Path, default=None, help="Optional CSV output path.")
    parser.add_argument(
        "--linker-atom",
        default="C",
        help="Element symbol(s) comma-separated for inserted bridge atoms (e.g. C or C,O,N). Defaults to C.",
    )
    parser.add_argument("--min-ring-size", type=int, default=3, help="Minimum nominal ring size (default: 3).")
    parser.add_argument("--max-ring-size", type=int, default=7, help="Maximum nominal ring size (default: 7).")
    return parser.parse_args()


def atom_can_form_additional_single_bond(atom: Chem.Atom) -> bool:
    if atom.GetAtomicNum() == 0:
        return False
    if atom.GetNumImplicitHs() <= 0:
        return False
    if atom.GetNoImplicit():
        return False
    return True


def candidate_atom_indices(mol: Chem.Mol) -> list[int]:
    mol.UpdatePropertyCache(strict=False)
    return [atom.GetIdx() for atom in mol.GetAtoms() if atom_can_form_additional_single_bond(atom)]


def shortest_path_internal_atom_count(
    mol: Chem.Mol, begin_idx: int, end_idx: int
) -> tuple[int, tuple[int, ...]] | None:
    path = Chem.GetShortestPath(mol, begin_idx, end_idx)
    if not path:
        return None
    return max(0, len(path) - 2), path


def internal_path_has_at_most_two_aromatic_atoms(mol: Chem.Mol, path: Iterable[int]) -> bool:
    internal_indices = list(path)[1:-1]
    aromatic_count = sum(1 for idx in internal_indices if mol.GetAtomWithIdx(idx).GetIsAromatic())
    return aromatic_count <= 2


def sanitize_product(rw_mol: Chem.RWMol) -> Chem.Mol | None:
    mol = rw_mol.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    return mol


def add_direct_bond(mol: Chem.Mol, begin_idx: int, end_idx: int) -> Chem.Mol | None:
    if mol.GetBondBetweenAtoms(begin_idx, end_idx) is not None:
        return None
    rw_mol = Chem.RWMol(mol)
    rw_mol.AddBond(begin_idx, end_idx, Chem.BondType.SINGLE)
    return sanitize_product(rw_mol)


def add_atom_chain(
    mol: Chem.Mol, begin_idx: int, end_idx: int, atom_symbol: str, chain_length: int
) -> Chem.Mol | None:
    if chain_length <= 0:
        return add_direct_bond(mol, begin_idx, end_idx)
    # For heteroatom bridges (O/N), use single heteroatom or C-X-C patterns to avoid O-O / N-N peroxides/hydrazines
    symbols: list[str]
    if atom_symbol == "C" or chain_length == 1:
        symbols = [atom_symbol] * chain_length
    else:
        symbols = ["C"] * chain_length
        symbols[chain_length // 2] = atom_symbol

    rw_mol = Chem.RWMol(mol)
    previous_idx = begin_idx
    for sym in symbols:
        new_idx = rw_mol.AddAtom(Chem.Atom(sym))
        rw_mol.AddBond(previous_idx, new_idx, Chem.BondType.SINGLE)
        previous_idx = new_idx
    rw_mol.AddBond(previous_idx, end_idx, Chem.BondType.SINGLE)
    return sanitize_product(rw_mol)


def record_product(
    products_by_smiles: dict[str, Chem.Mol],
    product: Chem.Mol | None,
    *,
    parent_smiles: str,
    rule: str,
    pair: tuple[int, int],
    graph_internal_atoms: int,
    added_atoms: int,
    linker_atom: str,
    ring_size: int,
) -> None:
    if product is None:
        return
    smiles = canonical_smiles(product)
    if smiles == parent_smiles or smiles in products_by_smiles:
        return
    product.SetProp("_Name", smiles)
    product.SetProp("parent_smiles", parent_smiles)
    product.SetProp("design_skill", "medchem-cyclization")
    product.SetProp("rule", rule)
    product.SetProp("atom_pair", f"{pair[0]},{pair[1]}")
    product.SetIntProp("graph_internal_atoms", graph_internal_atoms)
    product.SetIntProp("added_atoms", added_atoms)
    product.SetProp("linker_atom", linker_atom)
    product.SetIntProp("nominal_ring_size", ring_size)
    products_by_smiles[smiles] = product


def enumerate_cyclized_products(
    mol: Chem.Mol,
    *,
    linker_atoms: Sequence[str] = ("C",),
    min_ring_size: int = 3,
    max_ring_size: int = 7,
) -> list[Chem.Mol]:
    parent_smiles = canonical_smiles(mol)
    products_by_smiles: dict[str, Chem.Mol] = {}
    candidate_indices = candidate_atom_indices(mol)

    for begin_idx, end_idx in combinations(candidate_indices, 2):
        path_result = shortest_path_internal_atom_count(mol, begin_idx, end_idx)
        if path_result is None:
            continue
        internal_distance, path = path_result
        if not internal_path_has_at_most_two_aromatic_atoms(mol, path):
            continue

        begin_is_aromatic = mol.GetAtomWithIdx(begin_idx).GetIsAromatic()
        end_is_aromatic = mol.GetAtomWithIdx(end_idx).GetIsAromatic()

        if begin_is_aromatic and end_is_aromatic and internal_distance == 0:
            for linker_atom in linker_atoms:
                for added_atoms in (3, 4):
                    ring_size = added_atoms + 2
                    if not min_ring_size <= ring_size <= max_ring_size:
                        continue
                    product = add_atom_chain(mol, begin_idx, end_idx, linker_atom, added_atoms)
                    record_product(
                        products_by_smiles,
                        product,
                        parent_smiles=parent_smiles,
                        rule="aromatic_adjacent_bridge",
                        pair=(begin_idx, end_idx),
                        graph_internal_atoms=internal_distance,
                        added_atoms=added_atoms,
                        linker_atom=linker_atom,
                        ring_size=ring_size,
                    )

        if (not (begin_is_aromatic and end_is_aromatic)) and 1 <= internal_distance <= max_ring_size:
            direct_ring_size = internal_distance + 2
            if min_ring_size <= direct_ring_size <= max_ring_size:
                direct_product = add_direct_bond(mol, begin_idx, end_idx)
                record_product(
                    products_by_smiles,
                    direct_product,
                    parent_smiles=parent_smiles,
                    rule="direct_bond",
                    pair=(begin_idx, end_idx),
                    graph_internal_atoms=internal_distance,
                    added_atoms=0,
                    linker_atom="direct",
                    ring_size=direct_ring_size,
                )

            max_added_atoms = max_ring_size - internal_distance - 2
            for linker_atom in linker_atoms:
                for added_atoms in range(1, max_added_atoms + 1):
                    ring_size = internal_distance + 2 + added_atoms
                    if not min_ring_size <= ring_size <= max_ring_size:
                        continue
                    product = add_atom_chain(mol, begin_idx, end_idx, linker_atom, added_atoms)
                    record_product(
                        products_by_smiles,
                        product,
                        parent_smiles=parent_smiles,
                        rule="chain_bridge",
                        pair=(begin_idx, end_idx),
                        graph_internal_atoms=internal_distance,
                        added_atoms=added_atoms,
                        linker_atom=linker_atom,
                        ring_size=ring_size,
                    )

    return list(products_by_smiles.values())


def main() -> int:
    args = parse_args()
    mol = parse_smiles(args.smiles)
    linker_atoms = tuple(s.strip() for s in args.linker_atom.split(",") if s.strip())
    for sym in linker_atoms:
        try:
            Chem.Atom(sym)
        except RuntimeError as exc:
            raise SystemExit(f"Invalid linker atom symbol: {sym}") from exc

    products = enumerate_cyclized_products(
        mol,
        linker_atoms=linker_atoms,
        min_ring_size=args.min_ring_size,
        max_ring_size=args.max_ring_size,
    )
    count = write_sdf(products, Path(args.output))
    print(f"Wrote {count} cyclized molecules to {args.output}")
    if args.csv:
        write_csv(products, args.csv, METADATA_COLUMNS)
        print(f"Wrote {count} rows to {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
