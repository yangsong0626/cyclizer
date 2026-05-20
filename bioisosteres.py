#!/usr/bin/env python3
"""Enumerate common bioisosteric replacements for a SMILES string.

The bioisostere pairs are intentionally stored as data in
``BIOISOSTERE_PAIRS``. Each pair is expanded into two replacement directions,
matched against the input molecule, and applied with RDKit reaction SMARTS.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem import rdChemReactions
except ImportError as exc:
    raise SystemExit(
        "RDKit is required. Install it with: python3 -m pip install -r requirements.txt"
    ) from exc


DEFAULT_OUTPUT = "bioisosteres.sdf"


@dataclass(frozen=True)
class Bioisostere:
    """One replaceable fragment in a bioisostere pair.

    ``smarts`` is used to detect the fragment in the input molecule. ``product``
    is the corresponding product-side SMARTS used when another fragment is
    replaced by this one. Attachment atoms must use atom maps such as ``[*:1]``.
    """

    name: str
    smarts: str
    product: str


@dataclass(frozen=True)
class ReplacementRule:
    pair_name: str
    source: Bioisostere
    target: Bioisostere

    @property
    def name(self) -> str:
        return f"{self.source.name}_to_{self.target.name}"

    @property
    def reaction_smarts(self) -> str:
        return f"{self.source.smarts}>>{self.target.product}"


BIOISOSTERE_PAIRS: dict[str, tuple[Bioisostere, Bioisostere]] = {
    "fluoro_chloro": (
        Bioisostere("fluoro", "[*:1]F", "[*:1]F"),
        Bioisostere("chloro", "[*:1]Cl", "[*:1]Cl"),
    ),
    "chloro_bromo": (
        Bioisostere("chloro", "[*:1]Cl", "[*:1]Cl"),
        Bioisostere("bromo", "[*:1]Br", "[*:1]Br"),
    ),
    "hydroxyl_thiol": (
        Bioisostere("hydroxyl", "[#6;!$(C=O):1][OH]", "[*:1]O"),
        Bioisostere("thiol", "[#6;!$(C=O):1][SH]", "[*:1]S"),
    ),
    "ether_thioether": (
        Bioisostere("ether", "[!$(C=O):1][O;X2][!$(C=O):2]", "[*:1]O[*:2]"),
        Bioisostere(
            "thioether", "[!$(C=O):1][S;X2][!$(C=O):2]", "[*:1]S[*:2]"
        ),
    ),
    "carboxylic_acid_tetrazole": (
        Bioisostere("carboxylic_acid", "[*:1]C(=O)[OH]", "[*:1]C(=O)O"),
        Bioisostere("tetrazole", "[*:1]c1nn[nH]n1", "[*:1]c1nn[nH]n1"),
    ),
    "ester_amide": (
        Bioisostere("ester", "[*:1]C(=O)O[*:2]", "[*:1]C(=O)O[*:2]"),
        Bioisostere(
            "secondary_amide", "[*:1]C(=O)[NH][*:2]", "[*:1]C(=O)N[*:2]"
        ),
    ),
    "amide_sulfonamide": (
        Bioisostere(
            "tertiary_amide",
            "[*:1]C(=O)N([*:2])[*:3]",
            "[*:1]C(=O)N([*:2])[*:3]",
        ),
        Bioisostere(
            "tertiary_sulfonamide",
            "[*:1]S(=O)(=O)N([*:2])[*:3]",
            "[*:1]S(=O)(=O)N([*:2])[*:3]",
        ),
    ),
    "phenyl_4_pyridyl": (
        Bioisostere("phenyl", "[*:1]c1[cH][cH][cH][cH][cH]1", "[*:1]c1ccccc1"),
        Bioisostere(
            "4_pyridyl", "[*:1]c1[cH][cH]n[cH][cH]1", "[*:1]c1ccncc1"
        ),
    ),
    "isopropyl_cyclopropyl": (
        Bioisostere("isopropyl", "[*:1][CH]([CH3])[CH3]", "[*:1]C(C)C"),
        Bioisostere("cyclopropyl", "[*:1][CH]1[CH2][CH2]1", "[*:1]C1CC1"),
    ),
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate bioisosteric analogs from a SMILES and save them as SDF."
    )
    parser.add_argument("smiles", nargs="?", help="Input SMILES string.")
    parser.add_argument(
        "-o",
        "--output",
        default=DEFAULT_OUTPUT,
        help=f"Output SDF path. Defaults to {DEFAULT_OUTPUT}.",
    )
    parser.add_argument(
        "--list-rules",
        action="store_true",
        help="Print the available bioisostere pairs and exit.",
    )
    return parser.parse_args()


def replacement_rules() -> list[ReplacementRule]:
    rules: list[ReplacementRule] = []
    for pair_name, (first, second) in BIOISOSTERE_PAIRS.items():
        rules.append(ReplacementRule(pair_name, first, second))
        rules.append(ReplacementRule(pair_name, second, first))
    return rules


def query_from_rule(rule: ReplacementRule) -> Chem.Mol:
    query = Chem.MolFromSmarts(rule.source.smarts)
    if query is None:
        raise ValueError(f"Invalid source SMARTS for {rule.name}: {rule.source.smarts}")
    return query


def reaction_from_rule(rule: ReplacementRule) -> rdChemReactions.ChemicalReaction:
    reaction = rdChemReactions.ReactionFromSmarts(rule.reaction_smarts)
    if reaction is None:
        raise ValueError(f"Invalid reaction SMARTS for {rule.name}")
    return reaction


def sanitize_product(product: Chem.Mol) -> Chem.Mol | None:
    try:
        Chem.SanitizeMol(product)
    except Exception:
        return None
    return product


def detect_replacement_sites(
    mol: Chem.Mol, rules: Iterable[ReplacementRule]
) -> dict[str, list[tuple[int, ...]]]:
    sites: dict[str, list[tuple[int, ...]]] = {}
    for rule in rules:
        query = query_from_rule(rule)
        matches = mol.GetSubstructMatches(query, uniquify=True)
        if matches:
            sites[rule.name] = [tuple(match) for match in matches]
    return sites


def record_product(
    products_by_smiles: dict[str, Chem.Mol],
    product: Chem.Mol | None,
    *,
    rule: ReplacementRule,
) -> None:
    if product is None:
        return

    smiles = Chem.MolToSmiles(product, canonical=True)
    if smiles in products_by_smiles:
        return

    product.SetProp("_Name", smiles)
    product.SetProp("bioisostere_pair", rule.pair_name)
    product.SetProp("replacement", rule.name)
    product.SetProp("source_fragment", rule.source.name)
    product.SetProp("target_fragment", rule.target.name)
    product.SetProp("reaction_smarts", rule.reaction_smarts)
    products_by_smiles[smiles] = product


def enumerate_bioisosteric_products(mol: Chem.Mol) -> list[Chem.Mol]:
    products_by_smiles: dict[str, Chem.Mol] = {}

    for rule in replacement_rules():
        reaction = reaction_from_rule(rule)
        for product_set in reaction.RunReactants((mol,)):
            if not product_set:
                continue
            product = sanitize_product(product_set[0])
            record_product(products_by_smiles, product, rule=rule)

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


def print_rule_list() -> None:
    for pair_name, (first, second) in BIOISOSTERE_PAIRS.items():
        print(f"{pair_name}: {first.name} <-> {second.name}")


def print_detected_sites(sites: dict[str, list[tuple[int, ...]]]) -> None:
    if not sites:
        print("Detected 0 replacement opportunities.")
        return

    total = sum(len(matches) for matches in sites.values())
    print(f"Detected {total} replacement opportunities:")
    for rule_name, matches in sites.items():
        atom_sets = ", ".join("-".join(str(idx) for idx in match) for match in matches)
        print(f"  {rule_name}: {atom_sets}")


def main() -> int:
    args = parse_args()

    if args.list_rules:
        print_rule_list()
        return 0

    if not args.smiles:
        raise SystemExit("A SMILES string is required unless --list-rules is used.")

    mol = Chem.MolFromSmiles(args.smiles)
    if mol is None:
        raise SystemExit(f"Could not parse SMILES: {args.smiles}")

    rules = replacement_rules()
    sites = detect_replacement_sites(mol, rules)
    print_detected_sites(sites)

    products = enumerate_bioisosteric_products(mol)
    count = write_sdf(products, Path(args.output))
    print(f"Wrote {count} molecules to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
