#!/usr/bin/env python3
"""Shared RDKit I/O and lightweight descriptor helpers for medchem-design scripts."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Iterable, Sequence

from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, QED, rdMolDescriptors


DESCRIPTOR_COLUMNS: tuple[str, ...] = (
    "MW",
    "cLogP",
    "TPSA",
    "HBD",
    "HBA",
    "RotB",
    "Fsp3",
    "QED",
)


def parse_smiles(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise SystemExit(f"Could not parse SMILES: {smiles}")
    return mol


def canonical_smiles(mol: Chem.Mol) -> str:
    return Chem.MolToSmiles(mol, canonical=True)


def sanitize_or_none(mol: Chem.Mol | None) -> Chem.Mol | None:
    if mol is None:
        return None
    try:
        copy = Chem.Mol(mol)
        Chem.SanitizeMol(copy)
        # Reject disconnected fragments unless explicitly desired
        if "." in Chem.MolToSmiles(copy, canonical=True):
            return None
        return copy
    except Exception:
        return None


def annotate_descriptors(mol: Chem.Mol) -> dict[str, str]:
    props = {
        "MW": f"{Descriptors.MolWt(mol):.2f}",
        "cLogP": f"{Crippen.MolLogP(mol):.2f}",
        "TPSA": f"{rdMolDescriptors.CalcTPSA(mol):.2f}",
        "HBD": str(Lipinski.NumHDonors(mol)),
        "HBA": str(Lipinski.NumHAcceptors(mol)),
        "RotB": str(Lipinski.NumRotatableBonds(mol)),
        "Fsp3": f"{rdMolDescriptors.CalcFractionCSP3(mol):.3f}",
        "QED": f"{QED.qed(mol):.3f}",
    }
    for k, v in props.items():
        mol.SetProp(k, v)
    return props


def write_sdf(products: Iterable[Chem.Mol], output_path: Path, *, with_descriptors: bool = True) -> int:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    writer = Chem.SDWriter(str(output_path))
    try:
        for product in products:
            if with_descriptors:
                annotate_descriptors(product)
            AllChem.Compute2DCoords(product)
            writer.write(product)
            count += 1
    finally:
        writer.close()
    return count


def write_csv(
    products: Sequence[Chem.Mol],
    csv_path: Path,
    metadata_columns: Sequence[str],
    *,
    with_descriptors: bool = True,
) -> int:
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    cols = ["smiles", *metadata_columns, *(DESCRIPTOR_COLUMNS if with_descriptors else ())]
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols)
        writer.writeheader()
        for mol in products:
            if with_descriptors and not mol.HasProp("MW"):
                annotate_descriptors(mol)
            row = {"smiles": mol.GetProp("_Name") if mol.HasProp("_Name") else canonical_smiles(mol)}
            for col in cols[1:]:
                row[col] = mol.GetProp(col) if mol.HasProp(col) else ""
            writer.writerow(row)
    return len(products)
