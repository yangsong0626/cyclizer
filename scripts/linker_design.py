#!/usr/bin/env python3
"""Medicinal chemistry linker design: homologation (+/-1 CH2), heteroatom swap, inversion, and rigidification."""

from __future__ import annotations

import argparse
from pathlib import Path

try:
    from rdkit import Chem
    from rdkit.Chem import rdChemReactions
except ImportError as exc:
    raise SystemExit("RDKit is required. Install with: pip install rdkit") from exc

from _chem_io import canonical_smiles, parse_smiles, sanitize_or_none, write_csv, write_sdf


DEFAULT_OUTPUT = "linker_design.sdf"
METADATA_COLUMNS = (
    "parent_smiles",
    "design_skill",
    "linker_mode",
    "transformation",
    "rationale",
)

RIGIDIFICATION_RULES: tuple[tuple[str, str, str], ...] = (
    ("ethylene_to_alkyne", "[*:1][CH2;!R][CH2;!R][*:2]>>[*:1]C#C[*:2]", "Rigidify flexible 2-carbon linker to linear alkyne"),
    ("ethylene_to_trans_alkene", "[*:1][CH2;!R][CH2;!R][*:2]>>[*:1]/C=C/[*:2]", "Rigidify ethylene linker to trans-alkene"),
    ("ethylene_to_1_2_cyclopropyl", "[*:1][CH2;!R][CH2;!R][*:2]>>[*:1]C1CC1[*:2]", "Lock ethylene linker torsion via 1,2-cyclopropane"),
    ("propylene_to_1_3_cyclobutyl", "[*:1][CH2;!R][CH2;!R][CH2;!R][*:2]>>[*:1]C1CC(C1)[*:2]", "Lock 3-carbon linker via 1,3-cyclobutane"),
    ("oxymethylene_to_amide", "[#6:1][CH2;!R][O;X2;!R][#6:2]>>[#6:1]C(=O)N[#6:2]", "Replace flexible CH2-O linker with planar amide"),
    ("aminomethylene_to_amide", "[#6:1][CH2;!R][NH;!R][#6:2]>>[#6:1]C(=O)N[#6:2]", "Eliminate basicity and rigidify CH2-NH linker to amide"),
    ("ethylene_to_1_4_piperazine", "[#6:1][CH2;!R][CH2;!R][#6:2]>>[#6:1]N1CCN([#6:2])CC1", "Rigidify linker into polar 1,4-piperazine spacer"),
)

INVERSION_RULES: tuple[tuple[str, str, str], ...] = (
    ("invert_amide", "[*:1]C(=O)[NH][*:2]>>[*:1]NC(=O)[*:2]", "Invert amide linker dipole and HBD/HBA vector"),
    ("invert_ester", "[*:1]C(=O)[O;X2][*:2]>>[*:1]OC(=O)[*:2]", "Invert ester linker orientation"),
    ("invert_sulfonamide", "[*:1]S(=O)(=O)[NH][*:2]>>[*:1]NS(=O)(=O)[*:2]", "Invert sulfonamide linker orientation"),
    ("invert_oxymethylene", "[#6:1][CH2;!R][O;X2;!R][#6:2]>>[#6:1]OC[#6:2]", "Invert CH2-O linker to O-CH2"),
    ("invert_aminomethylene", "[#6:1][CH2;!R][NH;!R][#6:2]>>[#6:1]NC[#6:2]", "Invert CH2-NH linker to NH-CH2"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Enumerate linker modifications: homologate (+/-1 CH2), hetero-swap, invert, rigidify."
    )
    parser.add_argument("smiles", help="Input SMILES string.")
    parser.add_argument(
        "--mode",
        default="all",
        help="Comma-separated modes: homologate, swap, invert, rigidify, all (default: all).",
    )
    parser.add_argument("-o", "--output", default=DEFAULT_OUTPUT, help=f"Output SDF path (default: {DEFAULT_OUTPUT}).")
    parser.add_argument("--csv", type=Path, default=None, help="Optional CSV output path.")
    return parser.parse_args()


def _record(
    products: dict[str, Chem.Mol],
    mol: Chem.Mol | None,
    *,
    parent_smiles: str,
    linker_mode: str,
    transformation: str,
    rationale: str,
) -> None:
    if mol is None:
        return
    smi = canonical_smiles(mol)
    if smi == parent_smiles or smi in products:
        return
    mol.SetProp("_Name", smi)
    mol.SetProp("parent_smiles", parent_smiles)
    mol.SetProp("design_skill", "medchem-linker-design")
    mol.SetProp("linker_mode", linker_mode)
    mol.SetProp("transformation", transformation)
    mol.SetProp("rationale", rationale)
    products[smi] = mol


def _linker_atoms_and_bonds(mol: Chem.Mol) -> tuple[set[int], set[int]]:
    """Identify acyclic atoms and single bonds sitting on shortest paths between distinct ring systems."""
    ring_info = mol.GetRingInfo()
    atom_rings = [set(r) for r in ring_info.AtomRings()]
    # Merge fused/spiro rings into ring systems
    systems: list[set[int]] = []
    for r in atom_rings:
        merged = set(r)
        remaining: list[set[int]] = []
        for s in systems:
            if merged & s:
                merged |= s
            else:
                remaining.append(s)
        remaining.append(merged)
        systems = remaining

    linker_atoms: set[int] = set()
    linker_bonds: set[int] = set()

    if len(systems) >= 2:
        for i in range(len(systems)):
            for j in range(i + 1, len(systems)):
                best_path: tuple[int, ...] | None = None
                for a in systems[i]:
                    for b in systems[j]:
                        p = Chem.GetShortestPath(mol, a, b)
                        if p and (best_path is None or len(p) < len(best_path)):
                            best_path = p
                if not best_path:
                    continue
                for idx in best_path:
                    if not mol.GetAtomWithIdx(idx).IsInRing():
                        linker_atoms.add(idx)
                for k in range(len(best_path) - 1):
                    bond = mol.GetBondBetweenAtoms(best_path[k], best_path[k + 1])
                    if bond is not None and not bond.IsInRing() and bond.GetBondType() == Chem.BondType.SINGLE:
                        linker_bonds.add(bond.GetIdx())
    else:
        # Fallback for 0/1-ring molecules: internal acyclic degree>=2 atoms & non-terminal single bonds
        for a in mol.GetAtoms():
            if not a.IsInRing() and a.GetDegree() >= 2:
                linker_atoms.add(a.GetIdx())
        for b in mol.GetBonds():
            if (
                not b.IsInRing()
                and b.GetBondType() == Chem.BondType.SINGLE
                and b.GetBeginAtom().GetDegree() >= 2
                and b.GetEndAtom().GetDegree() >= 2
            ):
                linker_bonds.add(b.GetIdx())

    return linker_atoms, linker_bonds


def run_homologate(
    mol: Chem.Mol,
    products: dict[str, Chem.Mol],
    *,
    parent_smiles: str,
    linker_atoms: set[int],
    linker_bonds: set[int],
) -> None:
    # +1 CH2 insertion into each linker single bond
    for b_idx in sorted(linker_bonds):
        bond = mol.GetBondWithIdx(b_idx)
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        rw = Chem.RWMol(mol)
        rw.RemoveBond(a1, a2)
        c_idx = rw.AddAtom(Chem.Atom(6))
        rw.AddBond(a1, c_idx, Chem.BondType.SINGLE)
        rw.AddBond(c_idx, a2, Chem.BondType.SINGLE)
        _record(
            products,
            sanitize_or_none(rw.GetMol()),
            parent_smiles=parent_smiles,
            linker_mode="homologate",
            transformation=f"insert_CH2_bond_{a1}_{a2}",
            rationale="Linker homologation (+1 CH2): probe optimal pharmacophore spacing",
        )

    # -1 CH2 deletion of linker CH2 atoms
    for a_idx in sorted(linker_atoms):
        atom = mol.GetAtomWithIdx(a_idx)
        if atom.GetAtomicNum() != 6 or atom.GetDegree() != 2 or atom.GetTotalNumHs() != 2:
            continue
        nbs = [n.GetIdx() for n in atom.GetNeighbors()]
        if len(nbs) != 2 or mol.GetBondBetweenAtoms(nbs[0], nbs[1]) is not None:
            continue
        rw = Chem.RWMol(mol)
        rw.AddBond(nbs[0], nbs[1], Chem.BondType.SINGLE)
        rw.RemoveAtom(a_idx)
        _record(
            products,
            sanitize_or_none(rw.GetMol()),
            parent_smiles=parent_smiles,
            linker_mode="homologate",
            transformation=f"delete_CH2_atom_{a_idx}",
            rationale="Linker shortening (-1 CH2): reduce rotatable bonds and tighten geometry",
        )


def run_swap(mol: Chem.Mol, products: dict[str, Chem.Mol], *, parent_smiles: str, linker_atoms: set[int]) -> None:
    for a_idx in sorted(linker_atoms):
        atom = mol.GetAtomWithIdx(a_idx)
        if atom.GetDegree() != 2:
            continue
        nbs = list(atom.GetNeighbors())
        if any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds()):
            continue

        # Swap between CH2, O, NH, NMe, S, CF2, C=O (skip creating O-O, N-N, O-N, S-O instabilities)
        all_carbon_nbs = all(nb.GetAtomicNum() == 6 for nb in nbs)
        targets: list[tuple[int, str]] = [(6, "CH2")]
        if all_carbon_nbs:
            targets.extend([(8, "O"), (7, "NH"), (16, "S")])

        for atomic_num, label in targets:
            if atom.GetAtomicNum() == atomic_num:
                continue
            rw = Chem.RWMol(mol)
            a = rw.GetAtomWithIdx(a_idx)
            a.SetAtomicNum(atomic_num)
            a.SetNumExplicitHs(0)
            a.SetNoImplicit(False)
            _record(
                products,
                sanitize_or_none(rw.GetMol()),
                parent_smiles=parent_smiles,
                linker_mode="swap",
                transformation=f"linker_atom_{a_idx}_to_{label}",
                rationale=f"Linker heteroatom swap to {label}: tune polarity, H-bonding, and dihedral preference",
            )

        if all_carbon_nbs and atom.GetAtomicNum() == 6 and atom.GetTotalNumHs() == 2:
            # CH2 -> NMe
            rw_nme = Chem.RWMol(mol)
            a = rw_nme.GetAtomWithIdx(a_idx)
            a.SetAtomicNum(7)
            a.SetNumExplicitHs(0)
            me_idx = rw_nme.AddAtom(Chem.Atom(6))
            rw_nme.AddBond(a_idx, me_idx, Chem.BondType.SINGLE)
            _record(
                products,
                sanitize_or_none(rw_nme.GetMol()),
                parent_smiles=parent_smiles,
                linker_mode="swap",
                transformation=f"linker_atom_{a_idx}_to_NMe",
                rationale="Swap linker CH2 to tertiary NMe (no HBD, basic center)",
            )
            # CH2 -> C=O
            rw_co = Chem.RWMol(mol)
            o_idx = rw_co.AddAtom(Chem.Atom(8))
            rw_co.AddBond(a_idx, o_idx, Chem.BondType.DOUBLE)
            _record(
                products,
                sanitize_or_none(rw_co.GetMol()),
                parent_smiles=parent_smiles,
                linker_mode="swap",
                transformation=f"linker_atom_{a_idx}_to_CO",
                rationale="Swap linker CH2 to carbonyl HBA",
            )
            # CH2 -> CF2
            rw_cf2 = Chem.RWMol(mol)
            for _ in range(2):
                f_idx = rw_cf2.AddAtom(Chem.Atom(9))
                rw_cf2.AddBond(a_idx, f_idx, Chem.BondType.SINGLE)
            _record(
                products,
                sanitize_or_none(rw_cf2.GetMol()),
                parent_smiles=parent_smiles,
                linker_mode="swap",
                transformation=f"linker_atom_{a_idx}_to_CF2",
                rationale="Swap linker CH2 to CF2 to block oxidation and alter conformation",
            )


def run_rules(
    mol: Chem.Mol,
    products: dict[str, Chem.Mol],
    *,
    parent_smiles: str,
    linker_mode: str,
    rules: tuple[tuple[str, str, str], ...],
) -> None:
    for name, rxn_smarts, rationale in rules:
        rxn = rdChemReactions.ReactionFromSmarts(rxn_smarts)
        if rxn is None:
            continue
        for pset in rxn.RunReactants((mol,)):
            if not pset:
                continue
            _record(
                products,
                sanitize_or_none(pset[0]),
                parent_smiles=parent_smiles,
                linker_mode=linker_mode,
                transformation=name,
                rationale=rationale,
            )


def main() -> int:
    args = parse_args()
    mol = parse_smiles(args.smiles)
    parent_smiles = canonical_smiles(mol)

    modes = {m.strip().lower() for m in args.mode.split(",") if m.strip()}
    all_modes = {"homologate", "swap", "invert", "rigidify"}
    if "all" in modes:
        modes = set(all_modes)
    invalid = modes - all_modes
    if invalid:
        raise SystemExit(f"Unknown mode(s): {', '.join(sorted(invalid))}")

    linker_atoms, linker_bonds = _linker_atoms_and_bonds(mol)
    products: dict[str, Chem.Mol] = {}

    if "homologate" in modes:
        run_homologate(mol, products, parent_smiles=parent_smiles, linker_atoms=linker_atoms, linker_bonds=linker_bonds)
    if "swap" in modes:
        run_swap(mol, products, parent_smiles=parent_smiles, linker_atoms=linker_atoms)
    if "invert" in modes:
        run_rules(mol, products, parent_smiles=parent_smiles, linker_mode="invert", rules=INVERSION_RULES)
    if "rigidify" in modes:
        run_rules(mol, products, parent_smiles=parent_smiles, linker_mode="rigidify", rules=RIGIDIFICATION_RULES)

    out_list = list(products.values())
    count = write_sdf(out_list, Path(args.output))
    print(f"Wrote {count} linker-modified analogs to {args.output}")
    if args.csv:
        write_csv(out_list, args.csv, METADATA_COLUMNS)
        print(f"Wrote {count} rows to {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
