#!/usr/bin/env python3
"""Enumerate classical and modern medicinal chemistry bioisosteric replacements.

Organized by category: halogen, acid, amide, linker, aryl, flatland.
Applies bidirectional RDKit reaction SMARTS and records complete transformation metadata.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

try:
    from rdkit import Chem
    from rdkit.Chem import rdChemReactions
except ImportError as exc:
    raise SystemExit("RDKit is required. Install with: pip install rdkit") from exc

from _chem_io import canonical_smiles, parse_smiles, sanitize_or_none, write_csv, write_sdf


DEFAULT_OUTPUT = "bioisosteres.sdf"
METADATA_COLUMNS = (
    "parent_smiles",
    "design_skill",
    "category",
    "bioisostere_pair",
    "replacement",
    "source_fragment",
    "target_fragment",
    "rationale",
)


@dataclass(frozen=True)
class Bioisostere:
    name: str
    smarts: str
    product: str


@dataclass(frozen=True)
class BioisosterePairSpec:
    category: str
    first: Bioisostere
    second: Bioisostere
    rationale: str


@dataclass(frozen=True)
class ReplacementRule:
    pair_name: str
    category: str
    source: Bioisostere
    target: Bioisostere
    rationale: str

    @property
    def name(self) -> str:
        return f"{self.source.name}_to_{self.target.name}"

    @property
    def reaction_smarts(self) -> str:
        return f"{self.source.smarts}>>{self.target.product}"


BIOISOSTERE_PAIRS: dict[str, BioisosterePairSpec] = {
    # --- Halogen & Pseudohalogen ---
    "fluoro_chloro": BioisosterePairSpec(
        "halogen",
        Bioisostere("fluoro", "[*:1][F]", "[*:1]F"),
        Bioisostere("chloro", "[*:1][Cl]", "[*:1]Cl"),
        "Tune lipophilicity, halogen-bond potential, and steric fit",
    ),
    "chloro_bromo": BioisosterePairSpec(
        "halogen",
        Bioisostere("chloro", "[*:1][Cl]", "[*:1]Cl"),
        Bioisostere("bromo", "[*:1][Br]", "[*:1]Br"),
        "Probe halogen-bonding and lipophilic sub-pocket fill",
    ),
    "chloro_cyano": BioisosterePairSpec(
        "halogen",
        Bioisostere("chloro", "[c:1][Cl]", "[c:1]Cl"),
        Bioisostere("cyano", "[c:1]C#N", "[c:1]C#N"),
        "Lower cLogP while maintaining electron-withdrawing effect and linear vector",
    ),
    "chloro_trifluoromethyl": BioisosterePairSpec(
        "halogen",
        Bioisostere("chloro", "[c:1][Cl]", "[c:1]Cl"),
        Bioisostere("trifluoromethyl", "[c:1]C(F)(F)F", "[c:1]C(F)(F)F"),
        "Increase metabolic stability and lipophilic steric bulk",
    ),
    "methyl_trifluoromethyl": BioisosterePairSpec(
        "halogen",
        Bioisostere("methyl", "[c:1][CH3]", "[c:1]C"),
        Bioisostere("trifluoromethyl", "[c:1]C(F)(F)F", "[c:1]C(F)(F)F"),
        "Block benzylic CYP oxidation while preserving hydrophobic contact",
    ),
    "methoxy_trifluoromethoxy": BioisosterePairSpec(
        "halogen",
        Bioisostere("methoxy", "[c:1]O[CH3]", "[c:1]OC"),
        Bioisostere("trifluoromethoxy", "[c:1]OC(F)(F)F", "[c:1]OC(F)(F)F"),
        "Block O-demethylation and prefer out-of-plane conformation",
    ),
    "methoxy_difluoromethoxy": BioisosterePairSpec(
        "halogen",
        Bioisostere("methoxy", "[c:1]O[CH3]", "[c:1]OC"),
        Bioisostere("difluoromethoxy", "[c:1]O[CH](F)F", "[c:1]OC(F)F"),
        "Introduce weak H-bond donor and reduce metabolic O-dealkylation",
    ),
    # --- Carboxylic Acid Bioisosteres ---
    "carboxylic_acid_tetrazole": BioisosterePairSpec(
        "acid",
        Bioisostere("carboxylic_acid", "[*:1]C(=O)[OH]", "[*:1]C(=O)O"),
        Bioisostere("tetrazole", "[*:1]c1nn[nH]n1", "[*:1]c1nn[nH]n1"),
        "Preserve pKa (~4.9) while improving permeability and avoiding acyl-glucuronidation",
    ),
    "carboxylic_acid_acylsulfonamide": BioisosterePairSpec(
        "acid",
        Bioisostere("carboxylic_acid", "[*:1]C(=O)[OH]", "[*:1]C(=O)O"),
        Bioisostere("methyl_acylsulfonamide", "[*:1]C(=O)[NH]S(=O)(=O)[CH3]", "[*:1]C(=O)NS(=O)(=O)C"),
        "Maintain acidic H-bond donor/acceptor array with higher lipophilicity and cell permeability",
    ),
    "carboxylic_acid_oxadiazolone": BioisosterePairSpec(
        "acid",
        Bioisostere("carboxylic_acid", "[*:1]C(=O)[OH]", "[*:1]C(=O)O"),
        Bioisostere("oxadiazolone", "[*:1]c1noc(=O)[nH]1", "[*:1]c1noc(=O)[nH]1"),
        "Planar acidic heterocycle bioisostere (~pKa 6) for improved oral absorption",
    ),
    "carboxylic_acid_hydroxamic_acid": BioisosterePairSpec(
        "acid",
        Bioisostere("carboxylic_acid", "[*:1]C(=O)[OH]", "[*:1]C(=O)O"),
        Bioisostere("hydroxamic_acid", "[*:1]C(=O)[NH][OH]", "[*:1]C(=O)NO"),
        "Bidentate metal-chelating acid replacement",
    ),
    # --- Amide, Ester, Urea & Carbonyl Bioisosteres ---
    "ester_secondary_amide": BioisosterePairSpec(
        "amide",
        Bioisostere("ester", "[*:1]C(=O)[O;X2][*:2]", "[*:1]C(=O)O[*:2]"),
        Bioisostere("secondary_amide", "[*:1]C(=O)[NH][*:2]", "[*:1]C(=O)N[*:2]"),
        "Eliminate plasma esterase liability and add H-bond donor",
    ),
    "secondary_amide_reverse_amide": BioisosterePairSpec(
        "amide",
        Bioisostere("secondary_amide", "[*:1]C(=O)[NH][*:2]", "[*:1]C(=O)N[*:2]"),
        Bioisostere("reverse_amide", "[*:1][NH]C(=O)[*:2]", "[*:1]NC(=O)[*:2]"),
        "Invert dipole and HBD/HBA vector for selectivity or IP novelty",
    ),
    "secondary_amide_triazole": BioisosterePairSpec(
        "amide",
        Bioisostere("secondary_amide", "[*:1]C(=O)[NH][*:2]", "[*:1]C(=O)N[*:2]"),
        Bioisostere("1_2_3_triazole", "[*:1]c1cn([*:2])nn1", "[*:1]c1cn([*:2])nn1"),
        "Protease-resistant rigid trans-amide mimic via click chemistry",
    ),
    "secondary_amide_oxadiazole": BioisosterePairSpec(
        "amide",
        Bioisostere("secondary_amide", "[*:1]C(=O)[NH][*:2]", "[*:1]C(=O)N[*:2]"),
        Bioisostere("1_2_4_oxadiazole", "[*:1]c1nc([*:2])on1", "[*:1]c1nc([*:2])on1"),
        "Remove HBD to boost CNS/cell permeability while keeping HBA geometry",
    ),
    "secondary_amide_sulfonamide": BioisosterePairSpec(
        "amide",
        Bioisostere("secondary_amide", "[*:1]C(=O)[NH][*:2]", "[*:1]C(=O)N[*:2]"),
        Bioisostere("secondary_sulfonamide", "[*:1]S(=O)(=O)[NH][*:2]", "[*:1]S(=O)(=O)N[*:2]"),
        "Shift planar geometry to tetrahedral and increase NH acidity",
    ),
    "tertiary_amide_sulfonamide": BioisosterePairSpec(
        "amide",
        Bioisostere("tertiary_amide", "[*:1]C(=O)N([*:2])[*:3]", "[*:1]C(=O)N([*:2])[*:3]"),
        Bioisostere("tertiary_sulfonamide", "[*:1]S(=O)(=O)N([*:2])[*:3]", "[*:1]S(=O)(=O)N([*:2])[*:3]"),
        "Replace planar tertiary amide with tetrahedral sulfonamide H-bond acceptor",
    ),
    "ketone_oxetane": BioisosterePairSpec(
        "amide",
        Bioisostere("ketone", "[#6:1]C(=O)[#6:2]", "[#6:1]C(=O)[#6:2]"),
        Bioisostere("oxetane", "[#6:1]C1(COC1)[#6:2]", "[#6:1]C1(COC1)[#6:2]"),
        "Carreira carbonyl bioisostere: match dipole/HBA while removing electrophilicity and boosting Fsp3",
    ),
    "ketone_gem_difluoro": BioisosterePairSpec(
        "amide",
        Bioisostere("ketone", "[#6:1]C(=O)[#6:2]", "[#6:1]C(=O)[#6:2]"),
        Bioisostere("gem_difluoro", "[#6:1]C(F)(F)[#6:2]", "[#6:1]C(F)(F)[#6:2]"),
        "Non-electrophilic polarized C=O replacement that blocks reduction",
    ),
    "urea_thiourea": BioisosterePairSpec(
        "amide",
        Bioisostere("urea", "[*:1][NH]C(=O)[NH][*:2]", "[*:1]NC(=O)N[*:2]"),
        Bioisostere("thiourea", "[*:1][NH]C(=S)[NH][*:2]", "[*:1]NC(=S)N[*:2]"),
        "Probe H-bond acidity and sulfur polarizability",
    ),
    # --- Linker / Functional Group Swaps ---
    "hydroxyl_thiol": BioisosterePairSpec(
        "linker",
        Bioisostere("hydroxyl", "[#6;!$(C=O):1][OH]", "[*:1]O"),
        Bioisostere("thiol", "[#6;!$(C=O):1][SH]", "[*:1]S"),
        "Classical monovalent OH/SH swap for soft nucleophile / metal binding",
    ),
    "hydroxyl_amine": BioisosterePairSpec(
        "linker",
        Bioisostere("hydroxyl", "[c:1][OH]", "[c:1]O"),
        Bioisostere("amine", "[c:1][NH2]", "[c:1]N"),
        "Modulate H-bond donor strength and avoid phenolic glucuronidation",
    ),
    "ether_thioether": BioisosterePairSpec(
        "linker",
        Bioisostere("ether", "[!$(C=O):1][O;X2][!$(C=O):2]", "[*:1]O[*:2]"),
        Bioisostere("thioether", "[!$(C=O):1][S;X2][!$(C=O):2]", "[*:1]S[*:2]"),
        "Adjust bond angle (~110 to ~100 deg) and lipophilicity",
    ),
    "ether_secondary_amine": BioisosterePairSpec(
        "linker",
        Bioisostere("ether", "[#6;!$(C=O):1][O;X2][#6;!$(C=O):2]", "[#6:1]O[#6:2]"),
        Bioisostere("secondary_amine", "[#6;!$(C=O):1][NH;X3][#6;!$(C=O):2]", "[#6:1]N[#6:2]"),
        "Introduce H-bond donor and basicity or lower TPSA/HBD in reverse",
    ),
    "methylene_gem_difluoro": BioisosterePairSpec(
        "linker",
        Bioisostere("acyclic_methylene", "[#6:1][CH2;!R][#6:2]", "[#6:1]C[#6:2]"),
        Bioisostere("acyclic_gem_difluoro", "[#6:1][C;!R](F)(F)[#6:2]", "[#6:1]C(F)(F)[#6:2]"),
        "Block oxidative C-H metabolism and lower adjacent amine pKa",
    ),
    # --- Aryl / Heteroaryl Replacements ---
    "phenyl_4_pyridyl": BioisosterePairSpec(
        "aryl",
        Bioisostere("phenyl", "[*:1]c1[cH][cH][cH][cH][cH]1", "[*:1]c1ccccc1"),
        Bioisostere("4_pyridyl", "[*:1]c1[cH][cH]n[cH][cH]1", "[*:1]c1ccncc1"),
        "Drop cLogP by ~1.0 unit and add para H-bond acceptor",
    ),
    "phenyl_3_pyridyl": BioisosterePairSpec(
        "aryl",
        Bioisostere("phenyl", "[*:1]c1[cH][cH][cH][cH][cH]1", "[*:1]c1ccccc1"),
        Bioisostere("3_pyridyl", "[*:1]c1[cH][cH][cH]n[cH]1", "[*:1]c1cccnc1"),
        "Drop cLogP and add meta H-bond acceptor",
    ),
    "phenyl_2_pyridyl": BioisosterePairSpec(
        "aryl",
        Bioisostere("phenyl", "[*:1]c1[cH][cH][cH][cH][cH]1", "[*:1]c1ccccc1"),
        Bioisostere("2_pyridyl", "[*:1]c1n[cH][cH][cH][cH]1", "[*:1]c1ccccn1"),
        "Lower cLogP and enable intramolecular H-bond / planarization",
    ),
    "phenyl_5_pyrimidinyl": BioisosterePairSpec(
        "aryl",
        Bioisostere("phenyl", "[*:1]c1[cH][cH][cH][cH][cH]1", "[*:1]c1ccccc1"),
        Bioisostere("5_pyrimidinyl", "[*:1]c1[cH]n[cH]n[cH]1", "[*:1]c1cncnc1"),
        "Drop cLogP by ~1.8 units and suppress aromatic CYP oxidation",
    ),
    "phenyl_2_thienyl": BioisosterePairSpec(
        "aryl",
        Bioisostere("phenyl", "[*:1]c1[cH][cH][cH][cH][cH]1", "[*:1]c1ccccc1"),
        Bioisostere("2_thienyl", "[*:1]c1[cH][cH][cH]s1", "[*:1]c1cccs1"),
        "Classical ring-equivalent replacement (benzene <-> thiophene)",
    ),
    "phenyl_2_thiazolyl": BioisosterePairSpec(
        "aryl",
        Bioisostere("phenyl", "[*:1]c1[cH][cH][cH][cH][cH]1", "[*:1]c1ccccc1"),
        Bioisostere("2_thiazolyl", "[*:1]c1n[cH][cH]s1", "[*:1]c1nccs1"),
        "Lower cLogP, avoid thiophene reactive-metabolite risk",
    ),
    # --- 3D Escape from Flatland & Saturated Bioisosteres ---
    "isopropyl_cyclopropyl": BioisosterePairSpec(
        "flatland",
        Bioisostere("isopropyl", "[*:1][CH]([CH3])[CH3]", "[*:1]C(C)C"),
        Bioisostere("cyclopropyl", "[*:1][CH]1[CH2][CH2]1", "[*:1]C1CC1"),
        "Rigidify branched alkyl, reduce metabolic susceptibility, lower MW by 2 Da",
    ),
    "tert_butyl_bcp": BioisosterePairSpec(
        "flatland",
        Bioisostere("tert_butyl", "[*:1]C([CH3])([CH3])[CH3]", "[*:1]C(C)(C)C"),
        Bioisostere("bicyclo_1_1_1_pentyl", "[*:1]C12CC(C1)C2", "[*:1]C12CC(C1)C2"),
        "Rigid 3D hydrocarbon bioisostere with improved solubility and IP novelty",
    ),
    "para_phenylene_bcp": BioisosterePairSpec(
        "flatland",
        Bioisostere("para_phenylene", "[*:1]c1[cH][cH]c([*:2])[cH][cH]1", "[*:1]c1ccc([*:2])cc1"),
        Bioisostere("1_3_bcp_linker", "[*:1]C12CC(C1)(C2)[*:2]", "[*:1]C12CC(C1)(C2)[*:2]"),
        "Escape from flatland: linear 1,4-phenylene mimic that boosts Fsp3 and solubility",
    ),
    "piperidine_morpholine": BioisosterePairSpec(
        "flatland",
        Bioisostere("n_piperidine", "[*:1]N1[CH2][CH2][CH2][CH2][CH2]1", "[*:1]N1CCCCC1"),
        Bioisostere("n_morpholine", "[*:1]N1[CH2][CH2]O[CH2][CH2]1", "[*:1]N1CCOCC1"),
        "Lower basicity (pKa drop ~2 units) and cLogP to mitigate hERG",
    ),
    "cyclohexyl_thp": BioisosterePairSpec(
        "flatland",
        Bioisostere("cyclohexyl", "[*:1][CH]1[CH2][CH2][CH2][CH2][CH2]1", "[*:1]C1CCCCC1"),
        Bioisostere("4_tetrahydropyranyl", "[*:1][CH]1[CH2][CH2]O[CH2][CH2]1", "[*:1]C1CCOCC1"),
        "Drop cLogP by ~1.5 units while retaining saturated chair geometry",
    ),
}

CATEGORIES = ("all", "halogen", "acid", "amide", "linker", "aryl", "flatland")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Enumerate classical and modern bioisosteric analogs from a SMILES."
    )
    parser.add_argument("smiles", nargs="?", help="Input SMILES string.")
    parser.add_argument("-o", "--output", default=DEFAULT_OUTPUT, help=f"Output SDF path (default: {DEFAULT_OUTPUT}).")
    parser.add_argument("--csv", type=Path, default=None, help="Optional CSV output path.")
    parser.add_argument(
        "--category",
        default="all",
        help=f"Comma-separated categories to apply: {', '.join(CATEGORIES)} (default: all).",
    )
    parser.add_argument("--list-rules", action="store_true", help="Print available bioisostere pairs and exit.")
    return parser.parse_args()


def replacement_rules(selected_categories: set[str] | None = None) -> list[ReplacementRule]:
    rules: list[ReplacementRule] = []
    for pair_name, spec in BIOISOSTERE_PAIRS.items():
        if selected_categories and "all" not in selected_categories and spec.category not in selected_categories:
            continue
        rules.append(ReplacementRule(pair_name, spec.category, spec.first, spec.second, spec.rationale))
        rules.append(ReplacementRule(pair_name, spec.category, spec.second, spec.first, spec.rationale))
    return rules


def enumerate_bioisosteric_products(
    mol: Chem.Mol, *, categories: set[str] | None = None
) -> tuple[list[Chem.Mol], dict[str, int]]:
    parent_smiles = canonical_smiles(mol)
    products_by_smiles: dict[str, Chem.Mol] = {}
    site_counts: dict[str, int] = {}

    for rule in replacement_rules(categories):
        query = Chem.MolFromSmarts(rule.source.smarts)
        if query is None:
            raise ValueError(f"Invalid source SMARTS for {rule.name}: {rule.source.smarts}")
        matches = mol.GetSubstructMatches(query, uniquify=True)
        if not matches:
            continue
        site_counts[rule.name] = len(matches)

        reaction = rdChemReactions.ReactionFromSmarts(rule.reaction_smarts)
        if reaction is None:
            raise ValueError(f"Invalid reaction SMARTS for {rule.name}: {rule.reaction_smarts}")

        for product_set in reaction.RunReactants((mol,)):
            if not product_set:
                continue
            product = sanitize_or_none(product_set[0])
            if product is None:
                continue
            smiles = canonical_smiles(product)
            if smiles == parent_smiles or smiles in products_by_smiles:
                continue
            product.SetProp("_Name", smiles)
            product.SetProp("parent_smiles", parent_smiles)
            product.SetProp("design_skill", "medchem-bioisostere")
            product.SetProp("category", rule.category)
            product.SetProp("bioisostere_pair", rule.pair_name)
            product.SetProp("replacement", rule.name)
            product.SetProp("source_fragment", rule.source.name)
            product.SetProp("target_fragment", rule.target.name)
            product.SetProp("rationale", rule.rationale)
            products_by_smiles[smiles] = product

    return list(products_by_smiles.values()), site_counts


def print_rule_list(selected_categories: set[str]) -> None:
    for pair_name, spec in BIOISOSTERE_PAIRS.items():
        if "all" not in selected_categories and spec.category not in selected_categories:
            continue
        print(f"[{spec.category:8s}] {pair_name:32s}: {spec.first.name} <-> {spec.second.name}")


def main() -> int:
    args = parse_args()
    cats = {c.strip().lower() for c in args.category.split(",") if c.strip()}
    invalid = cats - set(CATEGORIES)
    if invalid:
        raise SystemExit(f"Unknown category: {', '.join(sorted(invalid))}. Choose from: {', '.join(CATEGORIES)}")

    if args.list_rules:
        print_rule_list(cats)
        return 0

    if not args.smiles:
        raise SystemExit("A SMILES string is required unless --list-rules is used.")

    mol = parse_smiles(args.smiles)
    products, sites = enumerate_bioisosteric_products(mol, categories=cats)
    print(f"Matched {len(sites)} replacement rules ({sum(sites.values())} sites).")
    count = write_sdf(products, Path(args.output))
    print(f"Wrote {count} bioisosteric analogs to {args.output}")
    if args.csv:
        write_csv(products, args.csv, METADATA_COLUMNS)
        print(f"Wrote {count} rows to {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
