#!/usr/bin/env python3
"""Enumerate same-size fragment replacements for a SMILES string.

The fragment collection is stored as a size-keyed hashtable:
``COMMON_FRAGMENTS_BY_SIZE`` maps heavy-atom count to common medicinal
chemistry fragments. Input molecules are fragmented with BRICS bonds. For each
BRICS fragment, the program swaps in library fragments with matching attachment
labels and a similar heavy-atom count, then reconnects the unchanged fragments
through the original BRICS bond graph.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem import BRICS
except ImportError as exc:
    raise SystemExit(
        "RDKit is required. Install it with: python3 -m pip install -r requirements.txt"
    ) from exc


DEFAULT_OUTPUT = "results/fragment_replacements.sdf"
AROMATIC_ATTACHMENT_LABELS = frozenset({14, 16})


@dataclass(frozen=True)
class FragmentDefinition:
    name: str
    smiles: str
    description: str = ""


@dataclass(frozen=True)
class CommonFragment:
    name: str
    smiles: str
    description: str
    size: int
    attachment_labels: tuple[int, ...]
    mol: Chem.Mol


@dataclass(frozen=True)
class FragmentedMolecule:
    fragments: list[Chem.Mol]
    broken_bond_count: int


COMMON_FRAGMENT_DEFINITIONS: tuple[FragmentDefinition, ...] = (
    FragmentDefinition("methyl", "[4*]C"),
    FragmentDefinition("ethyl", "[4*]CC"),
    FragmentDefinition("propyl", "[4*]CCC"),
    FragmentDefinition("isopropyl", "[4*]C(C)C"),
    FragmentDefinition("tert_butyl", "[4*]C(C)(C)C"),
    FragmentDefinition("cyclopropyl", "[4*]C1CC1"),
    FragmentDefinition("cyclobutyl", "[4*]C1CCC1"),
    FragmentDefinition("cyclopentyl", "[4*]C1CCCC1"),
    FragmentDefinition("cyclohexyl", "[4*]C1CCCCC1"),
    FragmentDefinition("trifluoromethyl", "[4*]C(F)(F)F"),
    FragmentDefinition("cyano", "[4*]C#N"),
    FragmentDefinition("vinyl", "[4*]C=C"),
    FragmentDefinition("ethynyl", "[4*]C#C"),
    FragmentDefinition("methoxy", "[3*]OC"),
    FragmentDefinition("ethoxy", "[3*]OCC"),
    FragmentDefinition("trifluoromethoxy", "[3*]OC(F)(F)F"),
    FragmentDefinition("methylthio", "[3*]SC"),
    FragmentDefinition("amino", "[5*]N"),
    FragmentDefinition("methylamino", "[5*]NC"),
    FragmentDefinition("dimethylamino", "[5*]N(C)C"),
    FragmentDefinition("azetidinyl", "[5*]N1CCC1"),
    FragmentDefinition("pyrrolidinyl", "[5*]N1CCCC1"),
    FragmentDefinition("piperidinyl", "[5*]N1CCCCC1"),
    FragmentDefinition("morpholinyl", "[5*]N1CCOCC1"),
    FragmentDefinition("piperazinyl", "[5*]N1CCNCC1"),
    FragmentDefinition("methylpiperazinyl", "[5*]N1CCN(C)CC1"),
    FragmentDefinition("acetyl", "[1*]C(C)=O"),
    FragmentDefinition("propionyl", "[1*]C(=O)CC"),
    FragmentDefinition("carboxylic_acid", "[6*]C(=O)O"),
    FragmentDefinition("primary_amide", "[6*]C(N)=O"),
    FragmentDefinition("methyl_ester", "[6*]C(=O)OC"),
    FragmentDefinition("sulfonamide", "[6*]S(N)(=O)=O"),
    FragmentDefinition("phenyl", "[16*]c1ccccc1"),
    FragmentDefinition("4_pyridyl", "[16*]c1ccncc1"),
    FragmentDefinition("3_pyridyl", "[16*]c1cccnc1"),
    FragmentDefinition("pyrimidyl", "[16*]c1cnccn1"),
    FragmentDefinition("furyl", "[16*]c1ccoc1"),
    FragmentDefinition("thiazolyl", "[16*]c1nccs1"),
    FragmentDefinition("imidazolyl", "[16*]c1ncc[nH]1"),
    FragmentDefinition("pyrazolyl", "[16*]c1cc[nH]n1"),
    FragmentDefinition("triazolyl", "[16*]c1nnn[nH]1"),
    FragmentDefinition("benzyl", "[16*]c1ccccc1C"),
    FragmentDefinition("indolyl", "[16*]c1ccc2[nH]ccc2c1"),
    FragmentDefinition("benzothiazolyl", "[16*]c1nc2ccccc2s1"),
    FragmentDefinition("biphenyl", "[16*]c1ccc(-c2ccccc2)cc1"),
    FragmentDefinition("fluorophenyl", "[16*]c1ccc(F)cc1"),
    FragmentDefinition("chlorophenyl", "[16*]c1ccc(Cl)cc1"),
    FragmentDefinition("trifluoromethyl_phenyl", "[16*]c1ccc(C(F)(F)F)cc1"),
    FragmentDefinition("phenyl_14", "[14*]c1ccccc1"),
    FragmentDefinition("4_pyridyl_14", "[14*]c1ccncc1"),
    FragmentDefinition("pyrazolyl_14", "[14*]c1n[nH]cc1"),
    FragmentDefinition("ether_linker", "[3*]O[3*]"),
    FragmentDefinition("thioether_linker", "[3*]S[3*]"),
    FragmentDefinition("methylamino_linker", "[3*]N(C)[3*]"),
    FragmentDefinition("methylene", "[4*]C[4*]"),
    FragmentDefinition("ethylene", "[4*]CC[4*]"),
    FragmentDefinition("propylene", "[4*]CCC[4*]"),
    FragmentDefinition("branched_propylene", "[4*]C(C)[4*]"),
    FragmentDefinition("aminomethylene", "[4*]CN[5*]"),
    FragmentDefinition("oxymethylene", "[4*]CO[3*]"),
    FragmentDefinition("methoxy_linker", "[4*]COC[4*]"),
    FragmentDefinition("benzylic_methylene", "[4*]C[8*]"),
    FragmentDefinition("benzylic_ethylene", "[4*]CC[8*]"),
    FragmentDefinition("branched_benzylic", "[4*]C(C)[8*]"),
    FragmentDefinition("carbonyl_linker", "[1*]C([6*])=O"),
    FragmentDefinition("thiocarbonyl_linker", "[1*]C([6*])=S"),
    FragmentDefinition("sulfonyl_linker", "[1*]S([6*])(=O)=O"),
    FragmentDefinition("sulfone_linker", "[4*]S(=O)(=O)[4*]"),
    FragmentDefinition("sulfonamide_linker", "[4*]S(=O)(=O)N[5*]"),
    FragmentDefinition("secondary_amine_linker", "[5*]N[5*]"),
    FragmentDefinition("n_methyl_amine_linker", "[5*]N(C)[5*]"),
    FragmentDefinition("urea_linker", "[5*]NC(=O)N[5*]"),
    FragmentDefinition("carbamate_linker", "[3*]OC(=O)N[5*]"),
    FragmentDefinition("carbonate_linker", "[3*]OC(=O)O[3*]"),
    FragmentDefinition("tertiary_amine_hub", "[5*]N([5*])[5*]"),
    FragmentDefinition("aminomethyl_hub", "[5*]N([5*])C[5*]"),
    FragmentDefinition("para_phenylene", "[16*]c1ccc([16*])cc1"),
    FragmentDefinition("meta_phenylene", "[16*]c1cc([16*])ccc1"),
    FragmentDefinition("pyridinediyl", "[16*]c1cc([16*])ccn1"),
    FragmentDefinition("pyrazole_diyl", "[14*]c1cn[nH]c1[16*]"),
    FragmentDefinition("furan_diyl", "[14*]c1cc([16*])oc1"),
    FragmentDefinition("thiophene_diyl", "[14*]c1cc([16*])sc1"),
    FragmentDefinition("thiazole_diyl", "[14*]c1ncc([16*])s1"),
    FragmentDefinition("oxazole_diyl", "[14*]c1ncc([16*])o1"),
    FragmentDefinition("para_phenylene_14_16", "[14*]c1ccc([16*])cc1"),
    FragmentDefinition("meta_phenylene_14_16", "[14*]c1cc([16*])ccc1"),
    FragmentDefinition("pyridine_diyl_14_16", "[14*]c1cc([16*])ncc1"),
    FragmentDefinition("pyrimidine_diyl_14_16", "[14*]c1cnc([16*])cn1"),
    FragmentDefinition("fluoro_para_phenylene", "[16*]c1ccc([16*])c(F)c1"),
    FragmentDefinition("chloro_para_phenylene", "[16*]c1ccc([16*])c(Cl)c1"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Fragment a SMILES with BRICS, replace each fragment with similarly "
            "sized common fragments, and save the analogs as SDF."
        )
    )
    parser.add_argument("smiles", nargs="?", help="Input SMILES string.")
    parser.add_argument(
        "-o",
        "--output",
        default=DEFAULT_OUTPUT,
        help=f"Output SDF path. Defaults to {DEFAULT_OUTPUT}.",
    )
    parser.add_argument(
        "--size-tolerance",
        type=int,
        default=1,
        help="Allowed heavy-atom size difference for replacements. Defaults to 1.",
    )
    parser.add_argument(
        "--max-replacements-per-fragment",
        type=int,
        default=25,
        help="Maximum candidate replacements tried for each input fragment.",
    )
    parser.add_argument(
        "--fragment-library",
        action="append",
        type=Path,
        default=[],
        help=(
            "SMI/CSV/TSV file of labeled replacement fragments to add. Each row "
            "should start with a fragment SMILES such as [16*]c1ccccc1; an "
            "optional second column is used as the fragment name. May be repeated."
        ),
    )
    parser.add_argument(
        "--mine-fragments-from",
        action="append",
        type=Path,
        default=[],
        help=(
            "SMI/CSV/TSV file of full molecule SMILES. The script BRICS-fragments "
            "these molecules and adds the mined fragments to the replacement "
            "library. May be repeated."
        ),
    )
    parser.add_argument(
        "--min-mined-frequency",
        type=int,
        default=1,
        help="Minimum occurrence count for BRICS-mined fragments. Defaults to 1.",
    )
    parser.add_argument(
        "--max-library-fragment-size",
        type=int,
        default=40,
        help="Largest heavy-atom count allowed for external/mined fragments.",
    )
    parser.add_argument(
        "--list-fragments",
        action="store_true",
        help="Print the size-grouped common fragment hashtable and exit.",
    )
    return parser.parse_args()


def heavy_atom_count(mol: Chem.Mol) -> int:
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() > 0)


def dummy_atoms(mol: Chem.Mol) -> list[Chem.Atom]:
    return [atom for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0]


def attachment_labels(mol: Chem.Mol) -> tuple[int, ...]:
    return tuple(sorted(atom.GetIsotope() for atom in dummy_atoms(mol)))


def attachment_labels_are_compatible(
    source_labels: tuple[int, ...], candidate_labels: tuple[int, ...]
) -> bool:
    if source_labels == candidate_labels:
        return True
    if len(source_labels) != len(candidate_labels):
        return False
    return set(source_labels).issubset(AROMATIC_ATTACHMENT_LABELS) and set(
        candidate_labels
    ).issubset(AROMATIC_ATTACHMENT_LABELS)


def canonical_fragment_smiles(mol: Chem.Mol) -> str:
    mol_copy = Chem.Mol(mol)
    for atom in mol_copy.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol_copy, canonical=True)


def validate_common_fragment(fragment: FragmentDefinition) -> CommonFragment:
    mol = Chem.MolFromSmiles(fragment.smiles)
    if mol is None:
        raise ValueError(
            f"Invalid fragment SMILES for {fragment.name}: {fragment.smiles}"
        )

    labels = attachment_labels(mol)
    if not labels:
        raise ValueError(
            f"Common fragment {fragment.name} needs at least one dummy atom"
        )

    for atom in dummy_atoms(mol):
        if atom.GetIsotope() <= 0:
            raise ValueError(
                f"Common fragment {fragment.name} has an unlabeled attachment atom"
            )
        if atom.GetDegree() != 1:
            raise ValueError(
                f"Common fragment {fragment.name} attachment atoms must be terminal"
            )

    return CommonFragment(
        name=fragment.name,
        smiles=canonical_fragment_smiles(mol),
        description=fragment.description,
        size=heavy_atom_count(mol),
        attachment_labels=labels,
        mol=mol,
    )


def build_fragment_hashtable(
    definitions: Iterable[FragmentDefinition],
    *,
    skip_invalid: bool = False,
) -> dict[int, list[CommonFragment]]:
    fragments_by_size: dict[int, list[CommonFragment]] = defaultdict(list)
    seen: set[tuple[str, tuple[int, ...]]] = set()
    for definition in definitions:
        try:
            fragment = validate_common_fragment(definition)
        except ValueError as exc:
            if not skip_invalid:
                raise
            print(f"Skipping fragment {definition.name}: {exc}")
            continue

        key = (fragment.smiles, fragment.attachment_labels)
        if key in seen:
            continue
        seen.add(key)
        fragments_by_size[fragment.size].append(fragment)

    return {
        size: sorted(fragments, key=lambda item: (item.attachment_labels, item.name))
        for size, fragments in sorted(fragments_by_size.items())
    }


COMMON_FRAGMENTS_BY_SIZE = build_fragment_hashtable(COMMON_FRAGMENT_DEFINITIONS)


def parse_smiles_records(path: Path) -> Iterable[tuple[int, str, str]]:
    with path.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue

            if "," in line:
                fields = [field.strip() for field in line.split(",")]
            elif "\t" in line:
                fields = [field.strip() for field in line.split("\t")]
            else:
                fields = line.split(None, 1)

            if not fields:
                continue
            if line_number == 1 and fields[0].lower() in {"smiles", "smile", "smi"}:
                continue

            smiles = fields[0]
            name = (
                fields[1]
                if len(fields) > 1 and fields[1]
                else f"{path.stem}_{line_number}"
            )
            yield line_number, smiles, name


def load_external_fragment_definitions(
    paths: Iterable[Path],
    *,
    max_fragment_size: int,
) -> list[FragmentDefinition]:
    definitions: list[FragmentDefinition] = []
    for path in paths:
        for line_number, smiles, name in parse_smiles_records(path):
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                print(
                    f"Skipping {path}:{line_number}: could not parse fragment SMILES"
                )
                continue
            if heavy_atom_count(mol) > max_fragment_size:
                continue
            definitions.append(
                FragmentDefinition(
                    name=name,
                    smiles=canonical_fragment_smiles(mol),
                    description=f"external_fragment:{path.name}",
                )
            )
    return definitions


def mine_brics_fragment_definitions(
    paths: Iterable[Path],
    *,
    min_frequency: int,
    max_fragment_size: int,
) -> list[FragmentDefinition]:
    fragment_counts: Counter[str] = Counter()

    for path in paths:
        for line_number, smiles, _name in parse_smiles_records(path):
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                print(
                    f"Skipping {path}:{line_number}: could not parse molecule SMILES"
                )
                continue

            fragmented = BRICS.BreakBRICSBonds(mol)
            for fragment in Chem.GetMolFrags(
                fragmented, asMols=True, sanitizeFrags=True
            ):
                if not dummy_atoms(fragment):
                    continue
                if heavy_atom_count(fragment) > max_fragment_size:
                    continue
                smiles_key = canonical_fragment_smiles(fragment)
                fragment_counts[smiles_key] += 1

    definitions: list[FragmentDefinition] = []
    for idx, (smiles, count) in enumerate(fragment_counts.most_common(), start=1):
        if count < min_frequency:
            continue
        definitions.append(
            FragmentDefinition(
                name=f"mined_{idx}_n{count}",
                smiles=smiles,
                description=f"brics_mined_frequency:{count}",
            )
        )

    return definitions


def merge_fragment_hashtables(
    *tables: dict[int, list[CommonFragment]]
) -> dict[int, list[CommonFragment]]:
    merged_by_size: dict[int, list[CommonFragment]] = defaultdict(list)
    seen: set[tuple[str, tuple[int, ...]]] = set()

    for table in tables:
        for size, fragments in table.items():
            for fragment in fragments:
                key = (fragment.smiles, fragment.attachment_labels)
                if key in seen:
                    continue
                seen.add(key)
                merged_by_size[size].append(fragment)

    return {
        size: sorted(fragments, key=lambda item: (item.attachment_labels, item.name))
        for size, fragments in sorted(merged_by_size.items())
    }


def build_runtime_fragment_library(
    args: argparse.Namespace,
) -> dict[int, list[CommonFragment]]:
    external_definitions = load_external_fragment_definitions(
        args.fragment_library,
        max_fragment_size=args.max_library_fragment_size,
    )
    mined_definitions = mine_brics_fragment_definitions(
        args.mine_fragments_from,
        min_frequency=args.min_mined_frequency,
        max_fragment_size=args.max_library_fragment_size,
    )
    external_library = build_fragment_hashtable(
        (*external_definitions, *mined_definitions), skip_invalid=True
    )
    return merge_fragment_hashtables(COMMON_FRAGMENTS_BY_SIZE, external_library)


def require_existing_paths(paths: Iterable[Path]) -> None:
    for path in paths:
        if not path.exists():
            raise SystemExit(f"Input file does not exist: {path}")
        if not path.is_file():
            raise SystemExit(f"Input path is not a file: {path}")


def brics_endpoint_labels(
    begin_idx: int,
    end_idx: int,
    first_idx: int,
    second_idx: int,
    first_label: int,
    second_label: int,
) -> tuple[int, int]:
    if (begin_idx, end_idx) == (first_idx, second_idx):
        return first_label, second_label
    if (begin_idx, end_idx) == (second_idx, first_idx):
        return second_label, first_label
    raise ValueError("BRICS bond endpoints do not match the RDKit bond")


def fragment_on_brics_bonds(mol: Chem.Mol) -> FragmentedMolecule:
    brics_bonds = list(BRICS.FindBRICSBonds(mol))
    if not brics_bonds:
        return FragmentedMolecule([Chem.Mol(mol)], 0)

    bond_indices: list[int] = []
    dummy_labels: list[tuple[int, int]] = []
    expected_dummies: list[tuple[int, int, int]] = []

    for map_id, ((first_idx, second_idx), labels) in enumerate(brics_bonds, start=1):
        first_label, second_label = (int(label) for label in labels)
        bond = mol.GetBondBetweenAtoms(first_idx, second_idx)
        if bond is None:
            continue

        begin_idx = bond.GetBeginAtomIdx()
        end_idx = bond.GetEndAtomIdx()
        begin_label, end_label = brics_endpoint_labels(
            begin_idx,
            end_idx,
            first_idx,
            second_idx,
            first_label,
            second_label,
        )

        bond_indices.append(bond.GetIdx())
        # FragmentOnBonds assigns the first dummy label to the end atom and the
        # second label to the begin atom, so pass them in reverse endpoint order.
        dummy_labels.append((end_label, begin_label))
        expected_dummies.append((begin_idx, begin_label, map_id))
        expected_dummies.append((end_idx, end_label, map_id))

    fragmented = Chem.FragmentOnBonds(
        mol, bond_indices, addDummies=True, dummyLabels=dummy_labels
    )
    assign_dummy_pair_ids(fragmented, expected_dummies)
    fragments = list(Chem.GetMolFrags(fragmented, asMols=True, sanitizeFrags=True))
    return FragmentedMolecule(fragments, len(bond_indices))


def assign_dummy_pair_ids(
    fragmented: Chem.Mol, expected_dummies: list[tuple[int, int, int]]
) -> None:
    used: set[int] = set()
    for atom in fragmented.GetAtoms():
        if atom.GetAtomicNum() != 0:
            continue
        if atom.GetDegree() != 1:
            raise ValueError("BRICS dummy atoms must have exactly one neighbor")
        neighbor_idx = atom.GetNeighbors()[0].GetIdx()
        label = atom.GetIsotope()

        for expected_idx, (expected_neighbor, expected_label, map_id) in enumerate(
            expected_dummies
        ):
            if expected_idx in used:
                continue
            if expected_neighbor == neighbor_idx and expected_label == label:
                atom.SetAtomMapNum(map_id)
                used.add(expected_idx)
                break
        else:
            raise ValueError(
                f"Could not assign pair id to dummy label {label} near atom {neighbor_idx}"
            )


def matching_replacements(
    source_fragment: Chem.Mol,
    *,
    fragments_by_size: dict[int, list[CommonFragment]],
    size_tolerance: int,
    max_replacements: int,
) -> list[CommonFragment]:
    source_size = heavy_atom_count(source_fragment)
    source_labels = attachment_labels(source_fragment)
    source_smiles = canonical_fragment_smiles(source_fragment)
    candidates: list[CommonFragment] = []

    min_size = max(1, source_size - size_tolerance)
    max_size = source_size + size_tolerance
    for size in range(min_size, max_size + 1):
        for candidate in fragments_by_size.get(size, []):
            if not attachment_labels_are_compatible(
                source_labels, candidate.attachment_labels
            ):
                continue
            if candidate.smiles == source_smiles:
                continue
            candidates.append(candidate)

    candidates.sort(
        key=lambda item: (abs(item.size - source_size), item.size, item.name)
    )
    return candidates[:max_replacements]


def copy_replacement_with_source_maps(
    replacement: CommonFragment, source_fragment: Chem.Mol
) -> Chem.Mol:
    replacement_mol = Chem.Mol(replacement.mol)

    source_dummies = sorted(
        dummy_atoms(source_fragment),
        key=lambda atom: (atom.GetIsotope(), atom.GetIdx()),
    )
    replacement_dummies = sorted(
        dummy_atoms(replacement_mol),
        key=lambda atom: (atom.GetIsotope(), atom.GetIdx()),
    )
    if len(source_dummies) != len(replacement_dummies):
        raise ValueError(
            f"Replacement {replacement.name} does not have the same attachment count"
        )

    source_labels = tuple(atom.GetIsotope() for atom in source_dummies)
    replacement_labels = tuple(atom.GetIsotope() for atom in replacement_dummies)
    if not attachment_labels_are_compatible(source_labels, replacement_labels):
        raise ValueError(f"Replacement {replacement.name} has incompatible labels")

    for source_atom, replacement_atom in zip(source_dummies, replacement_dummies):
        replacement_atom.SetIsotope(source_atom.GetIsotope())
        replacement_atom.SetAtomMapNum(source_atom.GetAtomMapNum())

    return replacement_mol


def reconnect_fragment_set(fragments: list[Chem.Mol]) -> Chem.Mol | None:
    combined = Chem.RWMol()
    for fragment in fragments:
        combined.InsertMol(fragment)

    dummy_indices_by_map: dict[int, list[int]] = defaultdict(list)
    for atom in combined.GetAtoms():
        if atom.GetAtomicNum() == 0:
            dummy_indices_by_map[atom.GetAtomMapNum()].append(atom.GetIdx())

    try:
        for map_id, dummy_indices in dummy_indices_by_map.items():
            if map_id <= 0 or len(dummy_indices) != 2:
                return None

            first_dummy = combined.GetAtomWithIdx(dummy_indices[0])
            second_dummy = combined.GetAtomWithIdx(dummy_indices[1])
            first_neighbor = first_dummy.GetNeighbors()[0].GetIdx()
            second_neighbor = second_dummy.GetNeighbors()[0].GetIdx()
            if combined.GetBondBetweenAtoms(first_neighbor, second_neighbor) is None:
                combined.AddBond(
                    first_neighbor, second_neighbor, Chem.BondType.SINGLE
                )

        for dummy_idx in sorted(
            (idx for indices in dummy_indices_by_map.values() for idx in indices),
            reverse=True,
        ):
            combined.RemoveAtom(dummy_idx)

        product = combined.GetMol()
        Chem.SanitizeMol(product)
    except Exception:
        return None

    return product


def record_product(
    products_by_smiles: dict[str, Chem.Mol],
    product: Chem.Mol | None,
    *,
    original_smiles: str,
    fragment_index: int,
    source_fragment: Chem.Mol,
    replacement: CommonFragment,
) -> None:
    if product is None:
        return

    smiles = Chem.MolToSmiles(product, canonical=True)
    if smiles in products_by_smiles:
        return

    source_size = heavy_atom_count(source_fragment)
    labels = ",".join(str(label) for label in attachment_labels(source_fragment))
    product.SetProp("_Name", smiles)
    product.SetProp("original_smiles", original_smiles)
    product.SetIntProp("replaced_fragment_index", fragment_index)
    product.SetProp("source_fragment", canonical_fragment_smiles(source_fragment))
    product.SetProp("replacement_fragment", replacement.smiles)
    product.SetProp("replacement_name", replacement.name)
    product.SetIntProp("source_fragment_size", source_size)
    product.SetIntProp("replacement_fragment_size", replacement.size)
    product.SetProp("attachment_labels", labels)
    products_by_smiles[smiles] = product


def enumerate_fragment_replacements(
    mol: Chem.Mol,
    *,
    original_smiles: str,
    fragments_by_size: dict[int, list[CommonFragment]],
    size_tolerance: int = 1,
    max_replacements_per_fragment: int = 25,
) -> list[Chem.Mol]:
    fragmented = fragment_on_brics_bonds(mol)
    if fragmented.broken_bond_count == 0:
        return []

    products_by_smiles: dict[str, Chem.Mol] = {}
    for fragment_index, source_fragment in enumerate(fragmented.fragments):
        candidates = matching_replacements(
            source_fragment,
            fragments_by_size=fragments_by_size,
            size_tolerance=size_tolerance,
            max_replacements=max_replacements_per_fragment,
        )
        for replacement in candidates:
            replacement_mol = copy_replacement_with_source_maps(
                replacement, source_fragment
            )
            replacement_fragments = [
                replacement_mol if idx == fragment_index else Chem.Mol(fragment)
                for idx, fragment in enumerate(fragmented.fragments)
            ]
            product = reconnect_fragment_set(replacement_fragments)
            record_product(
                products_by_smiles,
                product,
                original_smiles=original_smiles,
                fragment_index=fragment_index,
                source_fragment=source_fragment,
                replacement=replacement,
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


def print_fragment_table(fragments_by_size: dict[int, list[CommonFragment]]) -> None:
    for size, fragments in fragments_by_size.items():
        print(f"size {size}:")
        for fragment in fragments:
            labels = ",".join(str(label) for label in fragment.attachment_labels)
            print(f"  {fragment.name:24s} labels=[{labels}] {fragment.smiles}")


def print_fragmentation_summary(mol: Chem.Mol) -> None:
    fragmented = fragment_on_brics_bonds(mol)
    print(f"Detected {fragmented.broken_bond_count} BRICS bonds.")
    for idx, fragment in enumerate(fragmented.fragments):
        labels = ",".join(str(label) for label in attachment_labels(fragment))
        print(
            f"  fragment {idx}: size={heavy_atom_count(fragment)} "
            f"labels=[{labels}] {canonical_fragment_smiles(fragment)}"
        )


def main() -> int:
    args = parse_args()

    if args.size_tolerance < 0:
        raise SystemExit("--size-tolerance must be non-negative.")
    if args.max_replacements_per_fragment < 1:
        raise SystemExit("--max-replacements-per-fragment must be at least 1.")
    if args.min_mined_frequency < 1:
        raise SystemExit("--min-mined-frequency must be at least 1.")
    if args.max_library_fragment_size < 1:
        raise SystemExit("--max-library-fragment-size must be at least 1.")
    require_existing_paths((*args.fragment_library, *args.mine_fragments_from))

    fragments_by_size = build_runtime_fragment_library(args)

    if args.list_fragments:
        print_fragment_table(fragments_by_size)
        return 0

    if not args.smiles:
        raise SystemExit(
            "A SMILES string is required unless --list-fragments is used."
        )

    mol = Chem.MolFromSmiles(args.smiles)
    if mol is None:
        raise SystemExit(f"Could not parse SMILES: {args.smiles}")

    print_fragmentation_summary(mol)
    products = enumerate_fragment_replacements(
        mol,
        original_smiles=args.smiles,
        fragments_by_size=fragments_by_size,
        size_tolerance=args.size_tolerance,
        max_replacements_per_fragment=args.max_replacements_per_fragment,
    )
    count = write_sdf(products, Path(args.output))
    print(f"Wrote {count} molecules to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
