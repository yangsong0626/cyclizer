#!/usr/bin/env python3
"""Generate publication-grade visual showcase PNGs and example CSV/SDF outputs for the README."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from PIL import Image, ImageDraw
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, QED, rdFMCS, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

REPO = Path(__file__).resolve().parent.parent
SCRIPTS = REPO / "scripts"
DOCS_OUT = REPO / "docs" / "examples"
EXAMPLES_OUT = REPO / "examples"
sys.path.insert(0, str(SCRIPTS))

import atom_walk  # noqa: E402
import bioisosteres  # noqa: E402
import cyclize  # noqa: E402
import deconstruct  # noqa: E402
import fragment_replace  # noqa: E402
import linker_design  # noqa: E402
import ring_morph  # noqa: E402


def _props_str(mol: Chem.Mol, parent: Chem.Mol | None = None) -> str:
    lp = Crippen.MolLogP(mol)
    fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
    qed = QED.qed(mol)
    if parent is None:
        return f"cLogP {lp:.2f} | Fsp3 {fsp3:.2f} | QED {qed:.2f}"
    dlp = lp - Crippen.MolLogP(parent)
    sign = "+" if dlp >= 0 else ""
    return f"cLogP {lp:.2f} ({sign}{dlp:.2f}) | Fsp3 {fsp3:.2f}"


def _diff_highlight(mol: Chem.Mol, parent: Chem.Mol) -> tuple[list[int], list[int]]:
    """Highlight atoms and bonds in `mol` that differ from the MCS with `parent`."""
    try:
        mcs = rdFMCS.FindMCS(
            [parent, mol],
            timeout=2,
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            bondCompare=rdFMCS.BondCompare.CompareOrderExact,
            atomCompare=rdFMCS.AtomCompare.CompareElements,
        )
        if mcs.numAtoms < 3:
            return [], []
        patt = Chem.MolFromSmarts(mcs.smartsString)
        if patt is None:
            return [], []
        match = mol.GetSubstructMatch(patt)
        if not match:
            return [], []
        matched_atoms = set(match)
        hl_atoms = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in matched_atoms]
        hl_bonds = [
            b.GetIdx()
            for b in mol.GetBonds()
            if b.GetBeginAtomIdx() not in matched_atoms or b.GetEndAtomIdx() not in matched_atoms
        ]
        return hl_atoms, hl_bonds
    except Exception:
        return [], []


def render_grid(
    entries: list[tuple[Chem.Mol, str, Chem.Mol | None]],
    out_path: Path,
    *,
    cols: int = 4,
    cell_w: int = 340,
    cell_h: int = 285,
) -> None:
    """Render a high-DPI 2D grid with soft crimson highlights on modified substructures."""
    mols: list[Chem.Mol] = []
    legends: list[str] = []
    hl_atoms_list: list[list[int]] = []
    hl_bonds_list: list[list[int]] = []
    hl_atom_colors: list[dict[int, tuple[float, float, float]]] = []
    hl_bond_colors: list[dict[int, tuple[float, float, float]]] = []

    accent = (0.93, 0.36, 0.34)  # Soft coral-crimson
    parent_tint = (0.16, 0.56, 0.62)  # Subtle teal for parent label border

    for mol, label, ref_parent in entries:
        m = Chem.Mol(mol)
        AllChem.Compute2DCoords(m)
        mols.append(m)
        legends.append(f"{label}\n{_props_str(m, ref_parent)}")
        if ref_parent is not None:
            ha, hb = _diff_highlight(m, ref_parent)
            hl_atoms_list.append(ha)
            hl_bonds_list.append(hb)
            hl_atom_colors.append({i: accent for i in ha})
            hl_bond_colors.append({i: accent for i in hb})
        else:
            hl_atoms_list.append([])
            hl_bonds_list.append([])
            hl_atom_colors.append({})
            hl_bond_colors.append({})

    rows = (len(mols) + cols - 1) // cols
    drawer = rdMolDraw2D.MolDraw2DCairo(cols * cell_w, rows * cell_h, cell_w, cell_h)
    opts = drawer.drawOptions()
    opts.legendFontSize = 14
    opts.legendFraction = 0.24
    opts.bondLineWidth = 2.0
    opts.padding = 0.08
    opts.highlightRadius = 0.32
    opts.setHighlightColour((0.96, 0.55, 0.52, 0.45))

    drawer.DrawMolecules(
        mols,
        legends=legends,
        highlightAtoms=hl_atoms_list,
        highlightBonds=hl_bonds_list,
        highlightAtomColors=hl_atom_colors,
        highlightBondColors=hl_bond_colors,
    )
    drawer.FinishDrawing()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(drawer.GetDrawingText())

    # Add subtle cell separator lines and parent badge frame with Pillow
    img = Image.open(out_path).convert("RGB")
    draw = ImageDraw.Draw(img)
    w, h = img.size
    for c in range(1, cols):
        draw.line([(c * cell_w, 0), (c * cell_w, h)], fill=(232, 236, 240), width=1)
    for r in range(1, rows):
        draw.line([(0, r * cell_h), (w, r * cell_h)], fill=(232, 236, 240), width=1)
    # Outline parent cells (where ref_parent is None) with a subtle teal top bar
    for idx, (_m, _lbl, ref_parent) in enumerate(entries):
        if ref_parent is None:
            r, c = divmod(idx, cols)
            x0, y0 = c * cell_w, r * cell_h
            draw.rectangle([x0 + 2, y0 + 2, x0 + cell_w - 3, y0 + 6], fill=(32, 132, 148))
    img.save(out_path)
    print(f"Rendered {out_path.relative_to(REPO)} ({len(entries)} panels)")


def build_bioisostere_showcase() -> None:
    ibu_smi = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
    ibu = Chem.MolFromSmiles(ibu_smi)
    prods, _ = bioisosteres.enumerate_bioisosteric_products(ibu, categories={"all"})
    by_rep = {p.GetProp("replacement"): p for p in prods}

    wanted = [
        ("carboxylic_acid_to_tetrazole", "COOH -> Tetrazole"),
        ("carboxylic_acid_to_methyl_acylsulfonamide", "COOH -> Acylsulfonamide"),
        ("carboxylic_acid_to_oxadiazolone", "COOH -> Oxadiazolone"),
        ("carboxylic_acid_to_hydroxamic_acid", "COOH -> Hydroxamic Acid"),
        ("para_phenylene_to_1_3_bcp_linker", "para-Ph -> 1,3-BCP (3D)"),
        ("isopropyl_to_cyclopropyl", "iPr -> Cyclopropyl"),
        ("acyclic_methylene_to_acyclic_gem_difluoro", "CH2 -> gem-CF2"),
    ]
    entries: list[tuple[Chem.Mol, str, Chem.Mol | None]] = [(ibu, "PARENT: Ibuprofen", None)]
    for key, label in wanted:
        if key in by_rep:
            entries.append((by_rep[key], label, ibu))
    render_grid(entries, DOCS_OUT / "bioisostere_ibuprofen.png", cols=4)


def build_atom_walk_showcase() -> None:
    smi = "Cc1ccc(NC(=O)c2ccccc2)cc1"
    parent = Chem.MolFromSmiles(smi)
    p_str = Chem.MolToSmiles(parent, canonical=True)

    nw: dict[str, Chem.Mol] = {}
    atom_walk.run_n_walk(parent, nw, parent_smiles=p_str, depth=1, allowed_indices=None, allow_nn=False)
    fw: dict[str, Chem.Mol] = {}
    atom_walk.run_substituent_walk(parent, fw, parent_smiles=p_str, walk_mode="f-walk", substituents=("F",), scope="aromatic", allowed_indices=None)
    mw: dict[str, Chem.Mol] = {}
    atom_walk.run_substituent_walk(parent, mw, parent_smiles=p_str, walk_mode="methyl-walk", substituents=("Me",), scope="aromatic", allowed_indices=None)

    nw_list = list(nw.values())
    fw_list = list(fw.values())
    mw_list = list(mw.values())

    entries: list[tuple[Chem.Mol, str, Chem.Mol | None]] = [
        (parent, "PARENT: Benzamide Lead", None),
        (nw_list[0], "N-Walk: Meta Pyridine", parent),
        (nw_list[1], "N-Walk: Ortho-NH Pyridine", parent),
        (nw_list[2], "N-Walk: Ortho-CO Pyridine", parent),
        (fw_list[0], "F-Walk: Ar-F (Site 1)", parent),
        (fw_list[-1], "F-Walk: Para-F Block", parent),
        (mw_list[1], "Magic Methyl: Ortho-NH", parent),
        (mw_list[2], "Magic Methyl: Ortho-CO", parent),
    ]
    render_grid(entries, DOCS_OUT / "atom_walk_benzamide.png", cols=4)


def build_cyclization_and_ring_morph_showcase() -> None:
    # Row 1: Intramolecular cyclization
    cyc_parent = Chem.MolFromSmiles("CCOc1ccc(Cl)cc1NC(=O)C")
    cyc_prods = cyclize.enumerate_cyclized_products(cyc_parent, linker_atoms=("C", "O"), min_ring_size=5, max_ring_size=6)
    # Pick diverse clean examples: direct 6-ring (HBD mask), direct 5-ring, ortho-fused 6-ring
    direct_prods = [p for p in cyc_prods if p.GetProp("rule") == "direct_bond"]
    fused_prods = [p for p in cyc_prods if p.GetProp("rule") == "aromatic_adjacent_bridge" and p.GetProp("linker_atom") == "O"]
    bridge_prods = [p for p in cyc_prods if p.GetProp("rule") == "chain_bridge" and p.GetIntProp("nominal_ring_size") == 6]

    picked_cyc = []
    if direct_prods:
        picked_cyc.append((direct_prods[0], f"Direct Closure ({direct_prods[0].GetIntProp('nominal_ring_size')}-ring)", cyc_parent))
    if len(direct_prods) > 1:
        picked_cyc.append((direct_prods[-1], f"Direct Closure ({direct_prods[-1].GetIntProp('nominal_ring_size')}-ring)", cyc_parent))
    if fused_prods:
        picked_cyc.append((fused_prods[0], "Ortho-Fused O-Ring", cyc_parent))
    elif bridge_prods:
        picked_cyc.append((bridge_prods[0], "Chain Bridge (6-ring)", cyc_parent))

    # Row 2: Ring morphing
    rm_parent = Chem.MolFromSmiles("O=C(Nc1ccccc1)N1CCCCC1")
    rm_str = Chem.MolToSmiles(rm_parent, canonical=True)
    rm_prods: dict[str, Chem.Mol] = {}
    ring_morph.run_expand_contract(rm_parent, rm_prods, parent_smiles=rm_str, do_expand=True, do_contract=True)
    ring_morph.run_smarts_morphs(rm_parent, rm_prods, parent_smiles=rm_str, morph_mode="saturate", rules=ring_morph.SATURATION_RULES)
    ring_morph.run_smarts_morphs(rm_parent, rm_prods, parent_smiles=rm_str, morph_mode="spiro", rules=ring_morph.SPIRO_RULES)
    ring_morph.run_bridge(rm_parent, rm_prods, parent_smiles=rm_str)

    by_mode: dict[str, list[Chem.Mol]] = {}
    for m in rm_prods.values():
        by_mode.setdefault(m.GetProp("morph_mode"), []).append(m)

    spiro_ox = [m for m in by_mode.get("spiro", []) if "oxetanyl" in m.GetProp("transformation")]

    entries: list[tuple[Chem.Mol, str, Chem.Mol | None]] = [
        (cyc_parent, "PARENT A: Cyclization", None),
        *picked_cyc[:3],
        (rm_parent, "PARENT B: Ring Morph", None),
        (by_mode["saturate"][0], "Saturate: Ph -> cHex", rm_parent),
        (spiro_ox[0] if spiro_ox else by_mode["spiro"][0], "Spiro-Oxetane Morph", rm_parent),
        (by_mode["bridge"][0], "Bridged Bicyclic Morph", rm_parent),
    ]
    render_grid(entries, DOCS_OUT / "cyclization_ring_morph.png", cols=4)


def build_fragment_and_linker_showcase() -> None:
    # Row 1: BRICS Fragment Hopping
    fh_parent = Chem.MolFromSmiles("CCOc1ccc(Cl)cc1C(=O)Nc1ccccc1")
    fh_str = Chem.MolToSmiles(fh_parent, canonical=True)
    fh_prods = fragment_replace.enumerate_fragment_replacements(
        fh_parent,
        original_smiles=fh_str,
        fragments_by_size=fragment_replace.COMMON_FRAGMENTS_BY_SIZE,
        size_tolerance=2,
        max_replacements_per_fragment=30,
    )
    by_name = {p.GetProp("replacement_name"): p for p in fh_prods}
    picked_fh = []
    for name, label in (
        ("4_pyridyl", "BRICS Hop: -> 4-Pyridyl"),
        ("thiazolyl", "BRICS Hop: -> Thiazolyl"),
        ("trifluoromethoxy", "BRICS Hop: -> OCF3"),
        ("pyrimidyl", "BRICS Hop: -> Pyrazinyl"),
    ):
        if name in by_name and len(picked_fh) < 3:
            picked_fh.append((by_name[name], label, fh_parent))

    # Row 2: Linker Design
    lk_parent = Chem.MolFromSmiles("c1ccccc1CCOc2ccc(Cl)cc2")
    lk_str = Chem.MolToSmiles(lk_parent, canonical=True)
    la, lb = linker_design._linker_atoms_and_bonds(lk_parent)
    lk_prods: dict[str, Chem.Mol] = {}
    linker_design.run_homologate(lk_parent, lk_prods, parent_smiles=lk_str, linker_atoms=la, linker_bonds=lb)
    linker_design.run_swap(lk_parent, lk_prods, parent_smiles=lk_str, linker_atoms=la)
    linker_design.run_rules(lk_parent, lk_prods, parent_smiles=lk_str, linker_mode="rigidify", rules=linker_design.RIGIDIFICATION_RULES)

    by_trans = {p.GetProp("transformation"): p for p in lk_prods.values()}
    picked_lk = []
    for key, label in (
        ("ethylene_to_alkyne", "Rigidify: -> Alkyne"),
        ("ethylene_to_1_2_cyclopropyl", "Rigidify: -> 1,2-cPr"),
    ):
        if key in by_trans:
            picked_lk.append((by_trans[key], label, lk_parent))
    cf2_prods = [p for k, p in by_trans.items() if k.endswith("_to_CF2")]
    if cf2_prods:
        picked_lk.append((cf2_prods[0], "Linker Swap: CH2 -> CF2", lk_parent))

    entries: list[tuple[Chem.Mol, str, Chem.Mol | None]] = [
        (fh_parent, "PARENT A: Fragment Hop", None),
        *picked_fh[:3],
        (lk_parent, "PARENT B: Linker Design", None),
        *picked_lk[:3],
    ]
    render_grid(entries, DOCS_OUT / "fragment_linker_showcase.png", cols=4)


def run_end_to_end_ibuprofen_pipeline() -> None:
    """Run a realistic multi-strategy pipeline on Ibuprofen and save a clean merged CSV/SDF example."""
    ibu = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
    tmp_dir = Path("/tmp/ibu_showcase")
    tmp_dir.mkdir(parents=True, exist_ok=True)
    cmds = [
        [sys.executable, str(SCRIPTS / "bioisosteres.py"), ibu, "-o", str(tmp_dir / "bio.sdf")],
        [sys.executable, str(SCRIPTS / "atom_walk.py"), ibu, "--mode", "n-walk,f-walk", "--scope", "aromatic", "-o", str(tmp_dir / "walk.sdf")],
        [sys.executable, str(SCRIPTS / "ring_morph.py"), ibu, "--mode", "saturate", "-o", str(tmp_dir / "ring.sdf")],
        [sys.executable, str(SCRIPTS / "deconstruct.py"), ibu, "--mode", "prune", "-o", str(tmp_dir / "prune.sdf")],
        [
            sys.executable,
            str(SCRIPTS / "combine_designs.py"),
            str(tmp_dir / "bio.sdf"),
            str(tmp_dir / "walk.sdf"),
            str(tmp_dir / "ring.sdf"),
            str(tmp_dir / "prune.sdf"),
            "-o",
            str(EXAMPLES_OUT / "ibuprofen_ideation.sdf"),
            "--csv",
            str(EXAMPLES_OUT / "ibuprofen_ideation.csv"),
        ],
    ]
    for cmd in cmds:
        subprocess.run(cmd, check=True)


if __name__ == "__main__":
    build_bioisostere_showcase()
    build_atom_walk_showcase()
    build_cyclization_and_ring_morph_showcase()
    build_fragment_and_linker_showcase()
    run_end_to_end_ibuprofen_pipeline()
    print("ALL SHOWCASE ASSETS GENERATED SUCCESSFULLY!")
