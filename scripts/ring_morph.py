#!/usr/bin/env python3
"""Medicinal chemistry ring morphing: expansion, contraction, saturation, ring opening, spiro & bridged ring formation."""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path

try:
    from rdkit import Chem
    from rdkit.Chem import rdChemReactions
except ImportError as exc:
    raise SystemExit("RDKit is required. Install with: pip install rdkit") from exc

from _chem_io import canonical_smiles, parse_smiles, sanitize_or_none, write_csv, write_sdf


DEFAULT_OUTPUT = "ring_morph.sdf"
METADATA_COLUMNS = (
    "parent_smiles",
    "design_skill",
    "morph_mode",
    "transformation",
    "rationale",
)

SATURATION_RULES: tuple[tuple[str, str, str], ...] = (
    ("phenyl_to_cyclohexyl", "[*:1]c1[cH][cH][cH][cH][cH]1>>[*:1]C1CCCCC1", "Escape flatland: boost Fsp3 and solubility"),
    ("para_phenylene_to_1_4_cyclohexylene", "[*:1]c1[cH][cH]c([*:2])[cH][cH]1>>[*:1]C1CCC([*:2])CC1", "Escape flatland: saturate para-aryl core"),
    ("4_pyridyl_to_4_piperidinyl", "[*:1]c1[cH][cH]n[cH][cH]1>>[*:1]C1CCNCC1", "Saturate pyridine to basic piperidine"),
    ("3_pyridyl_to_3_piperidinyl", "[*:1]c1[cH][cH][cH]n[cH]1>>[*:1]C1CCCNC1", "Saturate 3-pyridyl to 3-piperidinyl"),
    ("2_pyridyl_to_2_piperidinyl", "[*:1]c1n[cH][cH][cH][cH]1>>[*:1]C1CCCCN1", "Saturate 2-pyridyl to 2-piperidinyl"),
    ("indole_to_indoline", "[*:1]c1[cH][cH]c2[nH][cH][cH]c2[cH]1>>[*:1]c1ccc2NCCc2c1", "Partial saturation of bicyclic indole to boost Fsp3"),
    ("quinoline_to_thq", "[*:1]c1[cH][cH]c2n[cH][cH][cH]c2[cH]1>>[*:1]c1ccc2NCCCc2c1", "Partial saturation of quinoline to tetrahydroquinoline"),
    ("cyclohexyl_to_phenyl", "[*:1][CH]1[CH2][CH2][CH2][CH2][CH2]1>>[*:1]c1ccccc1", "Aromatize saturated ring to planarize and probe pi-stacking"),
)

SPIRO_RULES: tuple[tuple[str, str, str], ...] = (
    ("spiro_cyclopropyl", "[#6;R:1][CH2;R][#6;R:3]>>[#6:1]C1(CC1)[#6:3]", "Rigidify ring CH2 into spiro-cyclopropyl to block metabolism"),
    ("spiro_oxetanyl", "[#6;R:1][CH2;R][#6;R:3]>>[#6:1]C1(COC1)[#6:3]", "Introduce spiro-oxetane for polarity, HBA, and lower LogP"),
    ("spiro_azetidinyl", "[#6;R:1][CH2;R][#6;R:3]>>[#6:1]C1(CNC1)[#6:3]", "Introduce basic spiro-azetidine exit vector"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Enumerate ring morphing analogs: expand, contract, saturate, open, spiro, bridge."
    )
    parser.add_argument("smiles", help="Input SMILES string.")
    parser.add_argument(
        "--mode",
        default="all",
        help="Comma-separated modes: expand, contract, saturate, open, spiro, bridge, all (default: all).",
    )
    parser.add_argument("-o", "--output", default=DEFAULT_OUTPUT, help=f"Output SDF path (default: {DEFAULT_OUTPUT}).")
    parser.add_argument("--csv", type=Path, default=None, help="Optional CSV output path.")
    return parser.parse_args()


def _record(
    products: dict[str, Chem.Mol],
    mol: Chem.Mol | None,
    *,
    parent_smiles: str,
    morph_mode: str,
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
    mol.SetProp("design_skill", "medchem-ring-morph")
    mol.SetProp("morph_mode", morph_mode)
    mol.SetProp("transformation", transformation)
    mol.SetProp("rationale", rationale)
    products[smi] = mol


def run_expand_contract(mol: Chem.Mol, products: dict[str, Chem.Mol], *, parent_smiles: str, do_expand: bool, do_contract: bool) -> None:
    ring_info = mol.GetRingInfo()
    atom_rings = ring_info.AtomRings()

    if do_expand:
        seen_bonds: set[tuple[int, int]] = set()
        for ring in atom_rings:
            rsize = len(ring)
            if not (4 <= rsize <= 6):
                continue
            if any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                continue
            for idx in range(rsize):
                a1, a2 = ring[idx], ring[(idx + 1) % rsize]
                pair = (min(a1, a2), max(a1, a2))
                if pair in seen_bonds:
                    continue
                bond = mol.GetBondBetweenAtoms(a1, a2)
                if bond is None or bond.GetBondType() != Chem.BondType.SINGLE:
                    continue
                if ring_info.NumBondRings(bond.GetIdx()) != 1:
                    continue
                seen_bonds.add(pair)
                rw = Chem.RWMol(mol)
                rw.RemoveBond(a1, a2)
                c_idx = rw.AddAtom(Chem.Atom(6))
                rw.AddBond(a1, c_idx, Chem.BondType.SINGLE)
                rw.AddBond(c_idx, a2, Chem.BondType.SINGLE)
                _record(
                    products,
                    sanitize_or_none(rw.GetMol()),
                    parent_smiles=parent_smiles,
                    morph_mode="expand",
                    transformation=f"ring_{rsize}_to_{rsize + 1} (insert CH2)",
                    rationale="Ring expansion: tune exit vector angle and ring pucker",
                )

    if do_contract:
        for ring in atom_rings:
            rsize = len(ring)
            if not (5 <= rsize <= 7):
                continue
            if any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                continue
            for a_idx in ring:
                atom = mol.GetAtomWithIdx(a_idx)
                if (
                    atom.GetAtomicNum() != 6
                    or atom.GetDegree() != 2
                    or atom.GetTotalNumHs() != 2
                    or ring_info.NumAtomRings(a_idx) != 1
                ):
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
                    morph_mode="contract",
                    transformation=f"ring_{rsize}_to_{rsize - 1} (delete CH2)",
                    rationale="Ring contraction: reduce MW/lipophilicity and tighten exit vector",
                )


def run_smarts_morphs(
    mol: Chem.Mol,
    products: dict[str, Chem.Mol],
    *,
    parent_smiles: str,
    morph_mode: str,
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
                morph_mode=morph_mode,
                transformation=name,
                rationale=rationale,
            )


def run_ring_open(mol: Chem.Mol, products: dict[str, Chem.Mol], *, parent_smiles: str) -> None:
    ring_info = mol.GetRingInfo()
    for bond in mol.GetBonds():
        if not bond.IsInRing() or bond.GetIsAromatic() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        if ring_info.NumBondRings(bond.GetIdx()) != 1:
            continue
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if mol.GetAtomWithIdx(a1).GetIsAromatic() and mol.GetAtomWithIdx(a2).GetIsAromatic():
            continue
        rw = Chem.RWMol(mol)
        rw.RemoveBond(a1, a2)
        _record(
            products,
            sanitize_or_none(rw.GetMol()),
            parent_smiles=parent_smiles,
            morph_mode="open",
            transformation=f"ring_open_bond_{a1}_{a2}",
            rationale="De-cyclization: test whether conformational lock is required and simplify synthesis",
        )


def run_bridge(mol: Chem.Mol, products: dict[str, Chem.Mol], *, parent_smiles: str) -> None:
    ring_info = mol.GetRingInfo()
    for ring in ring_info.AtomRings():
        rsize = len(ring)
        if rsize != 6:
            continue
        if any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        # Bridge non-adjacent saturated ring atoms with available H (1,3 or 1,4 across a 6-ring -> [2.2.1] or [2.2.2] or [3.2.1])
        ring_list = list(ring)
        for i, j in combinations(range(rsize), 2):
            dist = min((j - i) % rsize, (i - j) % rsize)
            if dist not in (2, 3):
                continue
            a1, a2 = ring_list[i], ring_list[j]
            at1, at2 = mol.GetAtomWithIdx(a1), mol.GetAtomWithIdx(a2)
            if at1.GetTotalNumHs() <= 0 or at2.GetTotalNumHs() <= 0:
                continue
            if at1.GetAtomicNum() != 6 or at2.GetAtomicNum() != 6:
                continue
            for bridge_len in (1, 2):
                rw = Chem.RWMol(mol)
                prev = a1
                for _ in range(bridge_len):
                    c_idx = rw.AddAtom(Chem.Atom(6))
                    rw.AddBond(prev, c_idx, Chem.BondType.SINGLE)
                    prev = c_idx
                rw.AddBond(prev, a2, Chem.BondType.SINGLE)
                _record(
                    products,
                    sanitize_or_none(rw.GetMol()),
                    parent_smiles=parent_smiles,
                    morph_mode="bridge",
                    transformation=f"bicyclic_bridge_{dist}_len{bridge_len}",
                    rationale="Bridged bicyclic morph: lock chair/boat conformation and boost 3D IP novelty",
                )


def main() -> int:
    args = parse_args()
    mol = parse_smiles(args.smiles)
    parent_smiles = canonical_smiles(mol)

    modes = {m.strip().lower() for m in args.mode.split(",") if m.strip()}
    all_modes = {"expand", "contract", "saturate", "open", "spiro", "bridge"}
    if "all" in modes:
        modes = set(all_modes)
    invalid = modes - all_modes
    if invalid:
        raise SystemExit(f"Unknown mode(s): {', '.join(sorted(invalid))}")

    products: dict[str, Chem.Mol] = {}

    if "expand" in modes or "contract" in modes:
        run_expand_contract(
            mol,
            products,
            parent_smiles=parent_smiles,
            do_expand="expand" in modes,
            do_contract="contract" in modes,
        )
    if "saturate" in modes:
        run_smarts_morphs(mol, products, parent_smiles=parent_smiles, morph_mode="saturate", rules=SATURATION_RULES)
    if "open" in modes:
        run_ring_open(mol, products, parent_smiles=parent_smiles)
    if "spiro" in modes:
        run_smarts_morphs(mol, products, parent_smiles=parent_smiles, morph_mode="spiro", rules=SPIRO_RULES)
    if "bridge" in modes:
        run_bridge(mol, products, parent_smiles=parent_smiles)

    out_list = list(products.values())
    count = write_sdf(out_list, Path(args.output))
    print(f"Wrote {count} ring-morphed analogs to {args.output}")
    if args.csv:
        write_csv(out_list, args.csv, METADATA_COLUMNS)
        print(f"Wrote {count} rows to {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
