# AnCore Scientific Studio v2.0.0 (`AnCore_v2/`)

[![Version](https://img.shields.io/badge/version-v2.0.0-2563eb.svg)](https://github.com/norseenhosameldeen/AnCore-Scientific-Studio/releases/tag/v2.0.0)
[![License](https://img.shields.io/badge/license-Apache--2.0-16a34a.svg)](../LICENSE)
[![Python](https://img.shields.io/badge/Python-3.12-3776ab.svg)](environment_v2.yml)
[![Desktop](https://img.shields.io/badge/Desktop-Tauri%201.6%20%2F%20Rust-f97316.svg)](src-tauri/Cargo.toml)
[![Physics](https://img.shields.io/badge/Physics-OpenMM%208.5.2-7c3aed.svg)](src/stage6_md_triage.py)
[![Platform](https://img.shields.io/badge/Platform-Local--First%20macOS-111827.svg)](#installation--launch)

This directory contains **AnCore Scientific Studio v2.0.0**, superseding the archived v1.2.0 files at the repository root.

![AnCore Scientific Studio v2.0.0 Desktop GUI](figures_v2/Fig1_Desktop_GUI_v2.png)

---

## Six-Stage Pipeline Overview

1. **Stage 1 — Target & Pocket Preparation (`src/stage1_target_prep.py`):** Biological assembly expansion (`REMARK 350 BIOMT`) and interface chain retention; 5.0 Å catalytic metals and bridging crystallographic waters; holo and apo workflows (`--apo` with `--box-center`/`--box-size` or `--pocket-residues`); pH 7.4 OpenMM `AMBER14/GBn2` restrained minimization; Eq. 2 steric clash gate (`min d_ij >= 2.10 Å`).
2. **Stage 2 — Non-Circular Redocking Gate (`src/stage2_redock_gate.py`):** `spyrmsd` graph-automorphism symmetry-corrected heavy-atom RMSD (`<= 2.00 Å`) evaluated exclusively on unbiased Phase B Top-1 poses (Phase A crystal-seeded BFGS is excluded from `gate_passed`). Apo targets record `SKIPPED_APO`.
3. **Stage 3 — Ligand Library Preparation (`src/stage3_ligand_prep.py`):** pH 7.4 ionization via `dimorphite_dl` (OpenBabel/SMARTS fallback), RDKit ETKDGv3 3D embedding + MMFF94s minimization, Meeko PDBQT export, physicochemical descriptors, and undefined-stereocenter / covalent-warhead flags.
4. **Stage 4 — Tri-Scoring Consensus Screening (`src/stage4_tri_screening.py`):** AutoDock Vina, Vinardo, and pairwise/grid AutoDock4 (AD4) fused via tie-aware Cormack Reciprocal Rank Fusion (`RRF k=60`), with RawMean and Mean Z-score comparators.
5. **Stage 5 — Multi-Chain Interaction Fingerprints (`src/stage5_interaction_fingerprints.py`):** Geometric 3D IFPs enforcing `D–H···A >= 120°` hydrogen-bond angles across all receptor chains (with distance-only fallback tracking) and Tanimoto similarity (`T_IFP`) to the co-crystal reference.
6. **Stage 6 — OpenMM MD Triage & Export (`src/stage6_md_triage.py`):** All-atom OpenMM 8.5.2 `AMBER14 / GAFF-2.11 / GBn2` Mode A minimization and Mode B Langevin MD triage (with zero-polar-contact penalty guard), plus Mode C explicit-solvent `TIP3P / PME` (50–100 ns) package export. GROMACS export is explicitly labeled `TEMPLATE_ONLY` (`.mdp` and driver scripts are written; ligand `.itp` files must be generated via `acpype` or `openff-interchange` — no fabricated `.itp` is written).

---

## Authoritative DEKOIS 2.0 Benchmark Metrics (`audit_exports/master_audit_v2.json`)

| Metric | Value | Source |
| :--- | :--- | :--- |
| DEKOIS 2.0 benchmark scope | **10 targets**, **11,523** compounds (`400` actives, `11,123` decoys; `5` Stage 4 failures) | `audit_exports/master_audit_v2.json` |
| Stage 1 clash gate (`min d_ij >= 2.10 Å`) | **10/10 PASS** | `audit_exports/table_dekois10_stages1to3.csv` |
| Stage 2 non-circular Phase B gate (`<= 2.00 Å`) | **7/10 PASS** | `audit_exports/table_dekois10_stages1to3.csv` |
| Stage 4 `RRF (k=60)` Mean ROC-AUC | **0.675 ± 0.128** (unchanged at `0.675` for `Tc < 0.70`; Vina `0.637`, Vinardo `0.666`, AD4 `0.622`) | `audit_exports/table_dekois10_stage4_summary.csv` |
| Stage 5 `T_IFP` Mean ROC-AUC | **0.677 ± 0.090** (`10/10` targets active > decoy; **19,648** invalid H-bonds rejected) | `audit_exports/table_dekois10_stage5_ifp.csv` |
| Stage 6 OpenMM MD Triage (8 targets, 79 OK) | **56/56** docked clashes relieved; `pocket_contact_retention` **`p_Holm = 0.0477`** | `audit_exports/table_stage6_md_mannwhitney.csv` |
| Automated unit & audit tests | **7/7 PASS** | `tests/test_ancore_v2.py` |

Raw third-party DEKOIS 2.0 structures and libraries are not redistributed in Git; obtain them from the official [DEKOIS 2.0 repository](http://www.pharmchem.uni-tuebingen.de/dekois/) and place them under `AnCore_v2/dekois2_data/`.

---

## Installation & Launch

* **Pre-built macOS `.dmg`:** Download from [GitHub Releases `v2.0.0`](https://github.com/norseenhosameldeen/AnCore-Scientific-Studio/releases/tag/v2.0.0).
* **From source (from repository root):**

```bash
conda env create -f AnCore_v2/environment_v2.yml
conda activate ancore-v2

# Launch desktop GUI (dev) or build release .dmg/.app
cd AnCore_v2/src-tauri && cargo tauri dev
# or:
cd AnCore_v2/src-tauri && cargo tauri build
```

---

## Quick CLI Reference & Verification

Run from the repository root with `ancore-v2` active:

```bash
# Run the 7/7 automated validation suite
pytest AnCore_v2/tests/test_ancore_v2.py -v
```

See the root [`README.md`](../README.md) for the complete copy-pasteable 6-stage Holo and Apo custom target CLI walkthroughs.

---

## Authors, License & Citation

* **Authors:** Norseen H. Abdelhakim and Ahmed M. Senary — Department of Medicinal Chemistry, Faculty of Pharmacy, Galala University, New Galala 43713, Egypt.
* **License:** Apache License 2.0 ([`../LICENSE`](../LICENSE), [`src-tauri/Cargo.toml`](src-tauri/Cargo.toml)).
* **Manuscript:** Revised manuscript submitted to *Journal of Molecular Graphics and Modelling* (JMGM), superseding ChemRxiv preprint [10.26434/chemrxiv.15012010](https://doi.org/10.26434/chemrxiv.15012010).
