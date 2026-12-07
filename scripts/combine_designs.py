#!/usr/bin/env python3
"""Merge and deduplicate SDF outputs from multiple medchem-design skills into one triage-ready SDF + CSV."""

from __future__ import annotations

import argparse
from pathlib import Path

try:
    from rdkit import Chem
except ImportError as exc:
    raise SystemExit("RDKit is required. Install with: pip install rdkit") from exc

from _chem_io import canonical_smiles, write_csv, write_sdf


METADATA_COLUMNS = (
    "parent_smiles",
    "design_skills",
    "transformations",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge multiple design SDF files into one canonical-deduplicated SDF and CSV ready for downstream triage."
    )
    parser.add_argument("inputs", nargs="+", type=Path, help="Input SDF files.")
    parser.add_argument("-o", "--output", type=Path, default=Path("combined_designs.sdf"), help="Merged SDF output path.")
    parser.add_argument("--csv", type=Path, default=Path("combined_designs.csv"), help="Merged CSV output path.")
    return parser.parse_args()


def _extract_label(mol: Chem.Mol) -> str:
    for key in ("replacement", "mutation", "transformation", "rule", "replacement_name", "action"):
        if mol.HasProp(key) and mol.GetProp(key):
            return f"{key}={mol.GetProp(key)}"
    return "design"


def main() -> int:
    args = parse_args()
    merged: dict[str, Chem.Mol] = {}
    skills_by_smi: dict[str, list[str]] = {}
    trans_by_smi: dict[str, list[str]] = {}

    for sdf_path in args.inputs:
        if not sdf_path.exists():
            print(f"Warning: skipping missing file {sdf_path}")
            continue
        suppl = Chem.SDMolSupplier(str(sdf_path))
        for mol in suppl:
            if mol is None:
                continue
            smi = canonical_smiles(mol)
            skill = mol.GetProp("design_skill") if mol.HasProp("design_skill") else sdf_path.stem
            label = _extract_label(mol)
            if smi not in merged:
                mol.SetProp("_Name", smi)
                if not mol.HasProp("parent_smiles") and mol.HasProp("original_smiles"):
                    mol.SetProp("parent_smiles", mol.GetProp("original_smiles"))
                merged[smi] = mol
                skills_by_smi[smi] = [skill]
                trans_by_smi[smi] = [label]
            else:
                if skill not in skills_by_smi[smi]:
                    skills_by_smi[smi].append(skill)
                if label not in trans_by_smi[smi]:
                    trans_by_smi[smi].append(label)

    out_mols: list[Chem.Mol] = []
    for smi, mol in merged.items():
        mol.SetProp("design_skills", "; ".join(skills_by_smi[smi]))
        mol.SetProp("transformations", "; ".join(trans_by_smi[smi]))
        out_mols.append(mol)

    count = write_sdf(out_mols, args.output)
    write_csv(out_mols, args.csv, METADATA_COLUMNS)
    print(f"Merged {count} unique molecules into {args.output} and {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
