# AnCore Scientific Studio v2.0.0

[![Version](https://img.shields.io/badge/version-v2.0.0-2563eb.svg)](https://github.com/norseenhosameldeen/AnCore-Scientific-Studio/releases/tag/v2.0.0)
[![License](https://img.shields.io/badge/license-Apache--2.0-16a34a.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-3.12-3776ab.svg)](AnCore_v2/environment_v2.yml)
[![Desktop](https://img.shields.io/badge/Desktop-Tauri%201.6%20%2F%20Rust-f97316.svg)](AnCore_v2/src-tauri/Cargo.toml)
[![Physics](https://img.shields.io/badge/Physics-OpenMM%208.5.2-7c3aed.svg)](AnCore_v2/src/stage6_md_triage.py)
[![Platform](https://img.shields.io/badge/Platform-Local--First%20macOS-111827.svg)](#installation--launch)

**An audit-traceable, local-first six-stage structure-based virtual screening (SBVS) and OpenMM molecular dynamics triage workbench.**

> **Repository layout notice:** **`AnCore_v2/`** houses **AnCore Scientific Studio v2.0.0** (the current, authoritative codebase, desktop shell, DEKOIS 2.0 audit exports, figures, and automated test suite). Root-level legacy folders (`src/`, `ancore-tauri/`, `workspaces/`, `environment.yml`) are archived **v1.2.0** artifacts preserved strictly for backward reference and are superseded by `AnCore_v2/`. See [`AnCore_v2/README.md`](AnCore_v2/README.md) for the standalone v2.0.0 directory guide.

---

## Desktop Workbench Preview

![AnCore Scientific Studio v2.0.0 Desktop GUI](AnCore_v2/figures_v2/Fig1_Desktop_GUI_v2.png)

*AnCore Scientific Studio v2.0.0 native macOS desktop application (Tauri 1.6 / Rust + `WKWebView` + offline 3Dmol.js), supporting Welcome Hub workspace discovery, dark/light themes, real-time 3D complex inspection, and stage-by-stage audit manifest browsing with zero cloud telemetry.*

---

## Six-Stage Pipeline Architecture (`AnCore_v2/src/`)

| Stage | Script | Core Engines & Methodology | Key Quality Gates & Outputs |
| :---: | :--- | :--- | :--- |
| **1** | [`stage1_target_prep.py`](AnCore_v2/src/stage1_target_prep.py) | PDBFixer, OpenMM `AMBER14 / GBn2`, OpenBabel | Biological assembly expansion (`REMARK 350 BIOMT`) & interface chain retention; catalytic metals (`6.0 Å` CLI / `5.0 Å` GUI) & `5.0 Å` bridging crystallographic waters; **holo and apo** pocket/box workflows; pH 7.4 restrained L-BFGS minimization; **Eq. 1 steric clash gate** (`min d_ij >= 2.10 Å`) |
| **2** | [`stage2_redock_gate.py`](AnCore_v2/src/stage2_redock_gate.py) | AutoDock Vina 1.2, `spyrmsd` | **Non-circular Phase B redocking gate** (`spyrmsd` graph-automorphism symmetry-corrected heavy-atom RMSD `<= 2.00 Å` evaluated strictly on unbiased Phase B Top-1; Phase A crystal-seeded local BFGS excluded from `gate_passed`); clean `SKIPPED_APO` bypass for apo targets |
| **3** | [`stage3_ligand_prep.py`](AnCore_v2/src/stage3_ligand_prep.py) | RDKit (SMARTS pH 7.4 / ETKDGv3 / MMFF94s), OpenBabel, `dimorphite_dl`, Meeko | pH 7.4 microspecies ionization (`rdkit_smarts_pH7.4` default in `auto` mode, with OpenBabel/`dimorphite_dl` selectable/fallback), ETKDGv3 3D conformer generation & MMFF94s relaxation, Meeko PDBQT preparation, physicochemical descriptors, and automated **undefined-stereocenter & covalent-warhead audit flags** |
| **4** | [`stage4_tri_screening.py`](AnCore_v2/src/stage4_tri_screening.py) | AutoDock Vina, Vinardo, AutoDock4 (pairwise/grid) | Tri-scoring consensus docking fused via **tie-aware Cormack Reciprocal Rank Fusion (`RRF k=60`)**, reported alongside single-engine scores, RawMean, and Mean Z-score comparators |
| **5** | [`stage5_interaction_fingerprints.py`](AnCore_v2/src/stage5_interaction_fingerprints.py) | AnCore 3D Multi-Chain Geometric IFP Engine | Multi-chain interaction fingerprints enforcing **`D–H···A >= 120°`** hydrogen-bond angular geometry (with explicit distance-only fallback tracking when hydrogens are absent) and Tanimoto IFP similarity (`T_IFP`) to the co-crystal reference |
| **6** | [`stage6_md_triage.py`](AnCore_v2/src/stage6_md_triage.py) | OpenMM 8.5.2 (`AMBER14 / GAFF-2.11 / GBn2` & `TIP3P`), GROMACS template exporter | **Mode A**: all-atom minimization; **Mode B**: unbiased all-atom Langevin MD triage (clash relief, core/full RMSD, pocket & polar contact retention with zero-polar-contact guard); **Mode C**: explicit-solvent `TIP3P / PME` 50–100 ns production package export (see GROMACS `TEMPLATE_ONLY` notice below) |

> **Mode C GROMACS Export Notice (`TEMPLATE_ONLY`):** Mode C writes ready-to-run OpenMM explicit-solvent (`AMBER14 / TIP3P / PME`) systems (`complex_solvated.pdb`, `system.xml`, Python driver) plus GROMACS `.mdp` and shell driver templates. GROMACS export is explicitly marked `TEMPLATE_ONLY`: ligand `.itp` topology files must be generated with `acpype` or `openff-interchange` prior to running `gmx grompp` — AnCore never fabricates GAFF `.itp` files, and Mode B implicit-solvent triage metrics are never substituted for Mode C explicit-solvent production MD.

---

## 10-Target DEKOIS 2.0 Benchmark Summary

All headline metrics below are taken verbatim from [`AnCore_v2/audit_exports/master_audit_v2.json`](AnCore_v2/audit_exports/master_audit_v2.json) and the companion CSV tables in [`AnCore_v2/audit_exports/`](AnCore_v2/audit_exports/) across **10 diverse DEKOIS 2.0 targets** (`AR`, `CDK2`, `DHFR`, `HDAC8`, `HIV1PR`, `P38_ALPHA`, `PARP_1`, `PDE5`, `PPARG`, `THROMBIN`) comprising **11,523 prepared compounds** (`400` actives, `11,123` decoys; `11,518` docked/analyzed, `5` Stage 4 failures).

### Scoring & Interaction Fingerprint Performance (10-Target Mean)

| Method | Mean ROC-AUC | SD ROC-AUC | Mean PR-AUC | Mean EF1% | Mean EF5% | Mean BEDROC20 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| AutoDock Vina | 0.637 | 0.087 | 0.079 | 3.08 | 2.80 | 0.167 |
| Vinardo | 0.666 | 0.101 | 0.120 | 4.35 | 3.90 | 0.224 |
| AutoDock4 (AD4) | 0.622 | 0.160 | 0.109 | 4.86 | 2.95 | 0.185 |
| RawMean (Tri-Score) | 0.664 | 0.130 | 0.109 | 4.60 | 3.15 | 0.206 |
| MeanZ (Tri-Score) | 0.661 | 0.139 | 0.109 | 4.35 | 3.20 | 0.200 |
| **RRF (`k = 60`, Tri-Score)** | **0.675** | **0.128** | **0.109** | **4.35** | **3.05** | **0.206** |
| **Stage 5 `T_IFP` (`IFP_Tanimoto`)** | **0.677** | **0.090** | **0.115** | **5.58** | **4.15** | **0.235** |

### Key Validation & Audit Highlights

* **Stage 1 Steric Clash Gate:** **10/10 targets PASS** (`min d_ij >= 2.563 Å`, well above the `2.10 Å` threshold).
* **Stage 2 Non-Circular Redocking Gate:** **7/10 targets PASS** (`<= 2.00 Å` Phase B Top-1 `spyrmsd`: `AR` 0.527 Å, `DHFR` 0.975 Å, `HDAC8` 1.536 Å, `P38_ALPHA` 0.770 Å, `PARP_1` 1.157 Å, `PDE5` 0.806 Å, `THROMBIN` 0.989 Å; disclosed failures: `CDK2`, `HIV1PR`, `PPARG`).
* **Analogue & Ligand-Property Controls:** `RRF k=60` mean ROC-AUC remains **0.675** after excluding close co-crystal analogues (Morgan Tanimoto `Tc < 0.70`), and outperforms all 7 ligand-only descriptor baselines (highest: HBD `0.610`, cLogP `0.576`, MW `0.566`).
* **Stage 5 Angular H-Bond Filtering:** Across `11,518` analyzed complexes, Stage 5 accepted `13,127` angle-validated H-bonds (`2,082` distance-fallback) and **rejected 19,648 geometrically invalid H-bonds** (`D–H···A < 120°`), achieving higher mean active vs. decoy `T_IFP` on **10/10 targets** (`Mean ROC-AUC = 0.677`).
* **Stage 6 OpenMM MD Triage:** Evaluated across `8` non-metalloenzyme targets (`79` Mode B OK, `1` failed): relieved **56/56** positive docked steric clashes (`100%` relief to negative interaction energies) and separated actives from decoys via `pocket_contact_retention` (median `0.971` vs. `0.941`, two-sided Mann–Whitney `p = 0.0080`, Holm–Bonferroni **`p_Holm = 0.0477`**). Size/charge diagnostics (`rho_size_eint = -0.466`, absolute charge `|q|` `rho_charge_eint = 0.0392`) are transparently reported.
* **Automated Validation Suite:** **7/7** unit and regression tests pass in [`AnCore_v2/tests/test_ancore_v2.py`](AnCore_v2/tests/test_ancore_v2.py).

> **Obtaining Raw DEKOIS 2.0 Datasets:** Third-party raw DEKOIS 2.0 input files (`dekois2_data/`, `00_Inputs/`) and multi-gigabyte docked pose/trajectory caches are excluded from Git to respect third-party redistribution terms and keep cloning fast. Download the official DEKOIS 2.0 benchmark sets from the [DEKOIS 2.0 repository (University of Tübingen)](http://www.pharmchem.uni-tuebingen.de/dekois/) (Bauer et al., *J. Chem. Inf. Model.* 2013, 53, 1447–1462) and place them under `AnCore_v2/dekois2_data/` to re-run the full benchmark from scratch via [`AnCore_v2/src/run_dekois2_benchmark.py`](AnCore_v2/src/run_dekois2_benchmark.py). Lightweight stage manifests, audit exports, and triage summaries are included so the test suite passes out of the box on a fresh clone.

---

## Installation & Launch

### Option A — Pre-Built macOS Desktop App (`.dmg`)

Download the signed/packaged macOS `.dmg` installer directly from **[GitHub Releases `v2.0.0`](https://github.com/norseenhosameldeen/AnCore-Scientific-Studio/releases/tag/v2.0.0)**, drag **AnCore Scientific Studio.app** to `Applications`, and point the Welcome Hub to any workspace directory (or install the Conda environment below to launch pipeline runs directly from the GUI).

### Option B — Build & Run from Source (Conda + Tauri / Rust)

**Prerequisites:** Miniforge/Conda (macOS Apple Silicon `arm64`), [Rust toolchain](https://rustup.rs/), and Tauri CLI v1 (`cargo install tauri-cli --version "^1.5"`).

```bash
git clone https://github.com/norseenhosameldeen/AnCore-Scientific-Studio.git
cd AnCore-Scientific-Studio

# 1. Create the version-locked Python 3.12 / OpenMM 8.5.2 environment
conda env create -f AnCore_v2/environment_v2.yml
conda activate ancore-v2

# 2. Launch the desktop workbench in development mode
cd AnCore_v2/src-tauri && cargo tauri dev

# Or build the standalone macOS .app / .dmg bundle
cd AnCore_v2/src-tauri && cargo tauri build
```

---

## Six-Stage Custom Target CLI Walkthrough

Activate the environment first (`conda activate ancore-v2`) from the repository root.

### 1. Holo Target Workflow (Co-Crystal Ligand Present)

```bash
# Stage 1 — Target prep (biological assembly + 6.0 Å CLI / 5.0 Å GUI metals, 5.0 Å waters + OpenMM relaxation + clash gate)
python3 AnCore_v2/src/stage1_target_prep.py \
  --pdb-id 1STP --out-dir workspaces_custom/1STP \
  --chain ALL --keep-interface-chains --keep-metals --keep-waters

# Stage 2 — Non-circular Phase B redocking gate (spyrmsd <= 2.00 Å)
python3 AnCore_v2/src/stage2_redock_gate.py \
  --pdb-id 1STP --out-dir workspaces_custom --exhaustiveness 16 --seed 42

# Stage 3 — pH 7.4 ligand ionization (rdkit_smarts_pH7.4 default) + ETKDGv3/MMFF94s + stereo/warhead audit
python3 AnCore_v2/src/stage3_ligand_prep.py \
  --pdb-id 1STP --out-dir workspaces_custom --smiles my_ligands.smi --ph 7.4

# Stage 4 — Tri-scoring consensus docking (Vina + Vinardo + AD4, RRF k=60)
python3 AnCore_v2/src/stage4_tri_screening.py \
  --pdb-id 1STP --out-dir workspaces_custom --box-source auto --exhaustiveness 8 --rrf-k 60 --seed 42

# Stage 5 — Multi-chain angle-filtered interaction fingerprints (D-H...A >= 120 deg)
python3 AnCore_v2/src/stage5_interaction_fingerprints.py \
  --pdb-id 1STP --out-dir workspaces_custom

# Stage 6 — OpenMM AMBER14/GAFF-2.11/GBn2 Mode A/B triage + Mode C explicit TIP3P export
python3 AnCore_v2/src/stage6_md_triage.py \
  --pdb-id 1STP --out-dir workspaces_custom --mode all --top-n 5 --prod-ps 50.0 --prod-ns 100.0 --seed 42
```

### 2. Apo Target Workflow (Ligand-Free Receptor)

Provide either an explicit 3D search box (`--box-center X Y Z --box-size SX SY SZ`) or binding-site residue identifiers (`--pocket-residues "A:315,A:318,A:381"`):

```bash
# Stage 1 — Apo preparation (flags is_apo=True in stage1_manifest.json)
python3 AnCore_v2/src/stage1_target_prep.py \
  --pdb-id MY_APO --local-pdb receptor_apo.pdb --out-dir workspaces_custom/MY_APO \
  --apo --box-center 15.2 28.4 10.6 --box-size 22.0 22.0 22.0

# Stage 2 — Automatically records status="SKIPPED_APO" and gate_passed=null
python3 AnCore_v2/src/stage2_redock_gate.py \
  --pdb-id MY_APO --out-dir workspaces_custom

# Stages 3–6 — Proceed identically to the Holo workflow above
python3 AnCore_v2/src/stage3_ligand_prep.py --pdb-id MY_APO --out-dir workspaces_custom --smiles my_ligands.smi --ph 7.4
python3 AnCore_v2/src/stage4_tri_screening.py --pdb-id MY_APO --out-dir workspaces_custom --box-source stage1 --rrf-k 60 --seed 42
python3 AnCore_v2/src/stage5_interaction_fingerprints.py --pdb-id MY_APO --out-dir workspaces_custom
python3 AnCore_v2/src/stage6_md_triage.py --pdb-id MY_APO --out-dir workspaces_custom --mode B --top-n 5 --seed 42
```

### 3. Automated Verification Suite

Verify all 7 mathematical invariants, apo/biological-assembly workflows, non-circular Stage 2 gates, 10-target audit integrity, and Stage 6 clash relief on a fresh clone:

```bash
python3 -m unittest -v AnCore_v2/tests/test_ancore_v2.py
# (or: pytest AnCore_v2/tests/test_ancore_v2.py -v)
```

---

## Repository Structure

```text
├── AnCore_v2/                          # ★ AnCore Scientific Studio v2.0.0 (Current Release)
│   ├── src/                            #   6-stage Python engine + DEKOIS 2.0 benchmark runner
│   ├── ui/                             #   Offline desktop frontend (HTML/JS + 3Dmol-min.js)
│   ├── src-tauri/                      #   Tauri 1.6 / Rust macOS native shell
│   ├── tests/                          #   7-test automated validation suite (test_ancore_v2.py)
│   ├── audit_exports/                  #   Authoritative DEKOIS 2.0 JSON & CSV audit tables
│   ├── figures_v2/                     #   Publication & GUI showcase figures (Fig1–Fig5)
│   ├── benchmarks_dekois2/             #   Lightweight 10-target manifests & summary CSVs
│   ├── workspaces_test/                #   Lightweight Holo/Apo/1STP/factorial test manifests
│   ├── environment_v2.yml              #   Version-locked Conda environment (Python 3.12 / OpenMM 8.5.2)
│   └── README.md                       #   Standalone v2.0.0 guide
├── src/, ancore-tauri/, workspaces/    # Archived v1.2.0 artifacts (superseded by AnCore_v2/)
├── LICENSE                             # Apache License 2.0
└── README.md                           # This file
```

---

## Authors, License & Citation

* **Authors:** Norseen H. Abdelhakim and Ahmed M. Senary
* **Affiliation:** Department of Medicinal Chemistry, Faculty of Pharmacy, Galala University, New Galala 43713, Egypt
* **License:** Distributed under the **Apache License 2.0** (see [`LICENSE`](LICENSE) and [`AnCore_v2/src-tauri/Cargo.toml`](AnCore_v2/src-tauri/Cargo.toml)).

### Citation

If you use AnCore Scientific Studio v2.0.0 in published research, please cite the accompanying *Journal of Molecular Graphics and Modelling* (JMGM) manuscript (under revision) and the software release:

> Abdelhakim, N. H., & Senary, A. M. (2026). *AnCore Scientific Studio v2.0.0: A Local-First Six-Stage Structure-Based Virtual Screening and OpenMM Molecular Dynamics Triage Workbench.* Manuscript submitted to *Journal of Molecular Graphics and Modelling* (superseding ChemRxiv preprint [10.26434/chemrxiv.15012010](https://doi.org/10.26434/chemrxiv.15012010)). Software repository: https://github.com/norseenhosameldeen/AnCore-Scientific-Studio (tag `v2.0.0`).
