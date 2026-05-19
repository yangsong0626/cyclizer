#!/usr/bin/env python3
"""Enumerate simple intramolecular cyclizations for a SMILES string.

The graph distance used here is the number of atoms between two endpoints on
the shortest path, matching the wording "number of atoms between them".
"""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path
from typing import Iterable

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError as exc:
    raise SystemExit(
        "RDKit is required. Install it with: python3 -m pip install -r requirements.txt"
    ) from exc


DEFAULT_OUTPUT = "cyclized.sdf"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate cyclized molecules from a SMILES and save them as SDF."
    )
    parser.add_argument("smiles", help="Input SMILES string.")
    parser.add_argument(
        "-o",
        "--output",
        default=DEFAULT_OUTPUT,
        help=f"Output SDF path. Defaults to {DEFAULT_OUTPUT}.",
    )
    parser.add_argument(
        "--linker-atom",
        default="C",
        help="Element symbol used for newly inserted linker atoms. Defaults to C.",
    )
    return parser.parse_args()


def atom_can_form_additional_single_bond(atom: Chem.Atom) -> bool:
    """Return True when adding one single bond can replace an implicit H."""
    if atom.GetAtomicNum() == 0:
        return False
    if atom.GetNumImplicitHs() <= 0:
        return False
    if atom.GetNoImplicit():
        return False
    return True


def candidate_atom_indices(mol: Chem.Mol) -> list[int]:
    mol.UpdatePropertyCache(strict=False)
    return [
        atom.GetIdx()
        for atom in mol.GetAtoms()
        if atom_can_form_additional_single_bond(atom)
    ]


def shortest_path_internal_atom_count(
    mol: Chem.Mol, begin_idx: int, end_idx: int
) -> tuple[int, tuple[int, ...]] | None:
    path = Chem.GetShortestPath(mol, begin_idx, end_idx)
    if not path:
        return None
    return max(0, len(path) - 2), path


def internal_path_has_at_most_two_aromatic_atoms(
    mol: Chem.Mol, path: Iterable[int]
) -> bool:
    internal_indices = list(path)[1:-1]
    aromatic_count = sum(
        1 for idx in internal_indices if mol.GetAtomWithIdx(idx).GetIsAromatic()
    )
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
    mol: Chem.Mol,
    begin_idx: int,
    end_idx: int,
    atom_symbol: str,
    chain_length: int,
) -> Chem.Mol | None:
    if chain_length <= 0:
        return add_direct_bond(mol, begin_idx, end_idx)

    rw_mol = Chem.RWMol(mol)
    previous_idx = begin_idx
    for _ in range(chain_length):
        new_idx = rw_mol.AddAtom(Chem.Atom(atom_symbol))
        rw_mol.AddBond(previous_idx, new_idx, Chem.BondType.SINGLE)
        previous_idx = new_idx
    rw_mol.AddBond(previous_idx, end_idx, Chem.BondType.SINGLE)
    return sanitize_product(rw_mol)


def record_product(
    products_by_smiles: dict[str, Chem.Mol],
    product: Chem.Mol | None,
    *,
    rule: str,
    pair: tuple[int, int],
    graph_internal_atoms: int,
    added_atoms: int,
    ring_size: int,
) -> None:
    if product is None:
        return
    smiles = Chem.MolToSmiles(product, canonical=True)
    if smiles in products_by_smiles:
        return

    product.SetProp("_Name", smiles)
    product.SetProp("rule", rule)
    product.SetProp("atom_pair", f"{pair[0]},{pair[1]}")
    product.SetIntProp("graph_internal_atoms", graph_internal_atoms)
    product.SetIntProp("added_atoms", added_atoms)
    product.SetIntProp("nominal_ring_size", ring_size)
    products_by_smiles[smiles] = product


def enumerate_cyclized_products(
    mol: Chem.Mol,
    *,
    linker_atom: str = "C",
) -> list[Chem.Mol]:
    products_by_smiles: dict[str, Chem.Mol] = {}
    candidate_indices = candidate_atom_indices(mol)

    for begin_idx, end_idx in combinations(candidate_indices, 2):
        path_result = shortest_path_internal_atom_count(mol, begin_idx, end_idx)
        if path_result is None:
            continue
        internal_distance, path = path_result
        if not internal_path_has_at_most_two_aromatic_atoms(mol, path):
            continue

        begin_atom = mol.GetAtomWithIdx(begin_idx)
        end_atom = mol.GetAtomWithIdx(end_idx)
        begin_is_aromatic = begin_atom.GetIsAromatic()
        end_is_aromatic = end_atom.GetIsAromatic()

        if begin_is_aromatic and end_is_aromatic and internal_distance == 0:
            for added_atoms in (3, 4):
                product = add_atom_chain(
                    mol, begin_idx, end_idx, linker_atom, added_atoms
                )
                record_product(
                    products_by_smiles,
                    product,
                    rule="aromatic_adjacent_bridge",
                    pair=(begin_idx, end_idx),
                    graph_internal_atoms=internal_distance,
                    added_atoms=added_atoms,
                    ring_size=added_atoms + 2,
                )

        if (not (begin_is_aromatic and end_is_aromatic)) and 1 <= internal_distance <= 7:
            direct_product = add_direct_bond(mol, begin_idx, end_idx)
            record_product(
                products_by_smiles,
                direct_product,
                rule="direct_bond",
                pair=(begin_idx, end_idx),
                graph_internal_atoms=internal_distance,
                added_atoms=0,
                ring_size=internal_distance + 2,
            )

            max_added_atoms = 7 - internal_distance
            for added_atoms in range(1, max_added_atoms + 1):
                ring_size = internal_distance + 2 + added_atoms
                if not 3 <= ring_size <= 7:
                    continue
                product = add_atom_chain(
                    mol, begin_idx, end_idx, linker_atom, added_atoms
                )
                record_product(
                    products_by_smiles,
                    product,
                    rule="chain_bridge",
                    pair=(begin_idx, end_idx),
                    graph_internal_atoms=internal_distance,
                    added_atoms=added_atoms,
                    ring_size=ring_size,
                )

    return list(products_by_smiles.values())


def write_sdf(products: Iterable[Chem.Mol], output_path: Path) -> int:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    writer = Chem.SDWriter(str(output_path))
    try:
        for product in products:
            AllChem.Compute2DCoords(product)
            writer.write(product)
            count += 1
    finally:
        writer.close()
    return count


def main() -> int:
    args = parse_args()
    mol = Chem.MolFromSmiles(args.smiles)
    if mol is None:
        raise SystemExit(f"Could not parse SMILES: {args.smiles}")

    try:
        Chem.Atom(args.linker_atom)
    except RuntimeError as exc:
        raise SystemExit(f"Invalid linker atom symbol: {args.linker_atom}") from exc

    products = enumerate_cyclized_products(mol, linker_atom=args.linker_atom)
    count = write_sdf(products, Path(args.output))
    print(f"Wrote {count} molecules to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
