---
name: medchem-design
description: Medicinal chemistry molecular design strategist and ideation coordinator. Use when the user wants to generate analogs, hop scaffolds, lower cLogP, block metabolic soft spots, escape flatland, rigidify a lead, or run multi-strategy molecular ideation on one or more SMILES before downstream triage.
---

# MedChem Design — Molecular Ideation Strategist

Use this skill as the entry point when a medicinal chemistry design request spans multiple structural transformation strategies or starts from a property/SAR objective rather than a single named transform.

## Strategy Routing Matrix (Objective → Skills)

| Medicinal Chemistry Objective | Primary Skills to Run | Suggested Flags |
|---|---|---|
| **Drop cLogP / improve solubility / mitigate hERG** | `medchem-atom-walk`, `medchem-bioisostere`, `medchem-ring-morph` | `atom_walk --mode n-walk,ring-hetero-walk`; `bioisosteres --category aryl,flatland`; `ring_morph --mode saturate,spiro` |
| **Block CYP metabolic soft spots** | `medchem-atom-walk`, `medchem-bioisostere`, `medchem-cyclization` | `atom_walk --mode f-walk,gem-f-walk`; `bioisosteres --category halogen,linker`; `cyclize --linker-atom C,O` |
| **Boost potency / lock bioactive conformation** | `medchem-cyclization`, `medchem-atom-walk`, `medchem-linker-design` | `cyclize`; `atom_walk --mode methyl-walk`; `linker_design --mode rigidify,homologate` |
| **Scaffold hopping / IP novelty** | `medchem-fragment-hopping`, `medchem-bioisostere`, `medchem-ring-morph` | `fragment_replace --size-tolerance 2`; `bioisosteres --category amide,flatland`; `ring_morph --mode expand,contract,bridge` |
| **Escape from flatland (raise Fsp3)** | `medchem-bioisostere`, `medchem-ring-morph` | `bioisosteres --category flatland`; `ring_morph --mode saturate,spiro,bridge` |
| **Hit exploration / minimal pharmacophore** | `medchem-deconstruct`, `medchem-atom-walk` | `deconstruct --mode both`; `atom_walk --mode sub-walk` |

## Standard Multi-Strategy Workflow

All scripts live in `scripts/`.

1. **Validate the parent SMILES** and note its baseline descriptors (`MW`, `cLogP`, `TPSA`, `HBD`, `HBA`, `Fsp3`, `QED`) and key motifs (aryl rings, acids, amides, aliphatic linkers, basic amines).
2. **Choose 2–4 complementary design scripts** matching the user's objective (avoid blindly running all 7 on huge molecules unless requested).
3. **Run each selected script** writing individual `.sdf` files into a clean output directory (e.g., `./medchem_ideas/`).
4. **Merge and deduplicate** all generated SDFs into one unified triage-ready SDF + CSV:
   ```bash
   python3 scripts/combine_designs.py \
     ./medchem_ideas/*.sdf \
     -o ./medchem_ideas/all_designs.sdf \
     --csv ./medchem_ideas/all_designs.csv
   ```
5. **Present a concise medicinal chemistry summary**:
   - Breakdown of unique analogs per design strategy.
   - 5–10 standout, chemically sensible representative ideas with SMILES, transformation rationale, and key descriptor deltas (`ΔcLogP`, `ΔFsp3`, `ΔTPSA`, `ΔRotB`).
   - Explicit note on what the merged `.sdf` / `.csv` contains so the user can proceed directly to downstream triage (ADMET filtering, docking, FEP, SA score, or viewing in Chemva).

## Design Principles

- **Generate cleanly, defer hard filtering to triage**: do not silently discard valid generated analogs unless they fail RDKit chemical sanitization or duplicate the parent.
- **Flag obvious synthetic or strain caveats transparently** in your commentary (e.g., strained bridged rings from cyclization or ortho-substituted twists from methyl-walk) while keeping the SDF complete.
