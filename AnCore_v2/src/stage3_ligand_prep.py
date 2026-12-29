#!/usr/bin/env python3
"""
AnCore-Scientific-Studio v2.0.0 — Stage 3: Multi-Molecule 3D Ligand Library Preparation
(Salt stripping, TRUE physiological-pH ionization, stereochemical authentication, 3D-SDF preservation,
ETKDGv3 embedding for 1D/2D inputs, MMFF94s relaxation with explicit convergence logging,
DEKOIS 2.0 / DUD-E / custom library ingestion, covalent-warhead flagging, and PDBQT compilation).

Final frozen v2.0.0 script:
  * Default `auto` pH ionization priority: `rdkit_smarts_pH7.4` -> `obabel -p <pH>` -> `dimorphite_dl`
    (prevents Dimorphite-DL over-protonation of amides/sulfonamides and diprotonation of piperazines).
  * Default `mmff_max_iters = 1500` (eliminates premature MMFF94s non-convergence on flexible ligands).
  * Silences RDKit INFO log spam (`Running Uncharger`) for large DEKOIS 2.0 / DUD-E libraries.
  * Optional multi-core `workers` parameter (deterministic per-ligand `seed + idx`, macOS `spawn`-safe).
  * Strict v2.0 import isolation (never injects legacy v1.2 `src/` onto `sys.path`).

CLI usage (run from AnCore-Scientific-Studio-main/):
  1) Built-in benchmark suite (5 targets):
       python3 AnCore_v2/src/stage3_ligand_prep.py --run-all --out-dir AnCore_v2/workspaces_test
  2) Single target, DEKOIS 2.0 / DUD-E style split files (original IDs + roles preserved):
       python3 AnCore_v2/src/stage3_ligand_prep.py --pdb-id 1M17 \
           --actives-sdf actives_final.sdf --decoys-sdf decoys_final.sdf
  3) Combined custom library (SDF with 3D coordinates is preserved, only protonated + minimized):
       python3 AnCore_v2/src/stage3_ligand_prep.py --pdb-id 4WKQ --sdf my_compounds.sdf
       python3 AnCore_v2/src/stage3_ligand_prep.py --pdb-id 4WKQ --smiles my_compounds.smi
"""

import argparse
import concurrent.futures as cf
import csv
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, QED, rdMolDescriptors

# Suppress noisy RDKit info messages ("Running Uncharger") across 1,000+ ligand libraries
RDLogger.DisableLog("rdApp.info")

# Cross-version RDKit MolStandardize import (Python 3.10–3.12 / RDKit 2022–2025 compatible)
try:
    from rdkit.Chem.MolStandardize import rdMolStandardize
except ImportError:
    try:
        from rdkit.Chem import rdMolStandardize  # type: ignore
    except ImportError:
        rdMolStandardize = None

try:
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
except ImportError:  # pragma: no cover
    EnumerateStereoisomers = None
    StereoEnumerationOptions = None

try:
    _THIS_DIR = Path(__file__).resolve().parent
except NameError:
    _THIS_DIR = Path.cwd() / "AnCore_v2" / "src"
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

STAGE3_VERSION = "2.0.0"
DEFAULT_PH = 7.4
FLAT_DELTA_Z_A = 0.05  # Δz (Å) below which an SDF structure is treated as flat 2D and re-embedded

BENCHMARK_IDS = ["1IEP", "3ERT", "1UYG", "1M17", "1STP"]

# ── Built-In Benchmark Library (5 curated actives + 5 decoy-labelled drug-like inactives per target) ──
#    NOTE: the "decoys" below are illustrative drug-like compounds labelled DECOY for the built-in demo.
#    They are NOT property-matched DUD-E / DEKOIS 2.0 decoys. For validated enrichment benchmarking
#    supply real sets with --actives-sdf / --decoys-sdf or labeled --smiles (original IDs preserved).
BENCHMARK_LIBRARIES: Dict[str, List[dict]] = {
    "1IEP": [
        {"id": "ABL_ACT_01", "name": "Imatinib (ABL_ACT_01)",      "role": "ACTIVE", "potency": "IC50 = 13 nM",  "smiles": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc4nccc(n4)c5cccnc5"},
        {"id": "ABL_ACT_02", "name": "Nilotinib (ABL_ACT_02)",     "role": "ACTIVE", "potency": "IC50 = 15 nM",  "smiles": "Cc1cn(cn1)c2cc(NC(=O)c3ccc(C)c(Nc4nccc(n4)c5cccnc5)c3)cc(c2)C(F)(F)F"},
        {"id": "ABL_ACT_03", "name": "Ponatinib (ABL_ACT_03)",     "role": "ACTIVE", "potency": "IC50 = 0.4 nM", "smiles": "Cc1ccc(C(=O)Nc2ccc(CN3CCN(C)CC3)c(c2)C(F)(F)F)cc1C#Cc4cnc5cccnn45"},
        {"id": "ABL_ACT_04", "name": "Dasatinib (ABL_ACT_04)",     "role": "ACTIVE", "potency": "IC50 = 0.8 nM", "smiles": "Cc1cccc(Cl)c1NC(=O)c2cnc(Nc3cc(nc(C)n3)N4CCN(CCO)CC4)s2"},
        {"id": "ABL_ACT_05", "name": "Bosutinib (ABL_ACT_05)",     "role": "ACTIVE", "potency": "IC50 = 1.2 nM", "smiles": "COc1cc2c(Nc3ccc(Cl)c(Cl)c3OC)c(C#N)cnc2cc1OCCCN4CCN(C)CC4"},
        {"id": "ABL_DEC_01", "name": "ZINC_Decoy_A1",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1)S(=O)(=O)N2CCN(CC2)C(=O)c3ccc4ccccc4c3"},
        {"id": "ABL_DEC_02", "name": "ZINC_Decoy_A2",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1ccc(cc1)C(=O)N2CCC(CC2)CNC(=O)c3cc4ccccc4o3"},
        {"id": "ABL_DEC_03", "name": "ZINC_Decoy_A3",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1OC)C(=O)N2CCN(CC2)c3nc4ccccc4s3"},
        {"id": "ABL_DEC_04", "name": "ZINC_Decoy_A4",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1cc(C)nc(SCC(=O)Nc2ccc(cc2)S(=O)(=O)N3CCOCC3)n1"},
        {"id": "ABL_DEC_05", "name": "ZINC_Decoy_A5",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Fc1ccc(cc1)C(=O)N2CCN(CC2)C(=O)Cc3ccc4OCOc4c3"},
    ],
    "3ERT": [
        {"id": "ERA_ACT_01", "name": "4-Hydroxytamoxifen (OHT)",   "role": "ACTIVE", "potency": "Ki = 0.5 nM",   "smiles": "CC/C(=C(\\c1ccccc1)/c2ccc(OCCN(C)C)cc2)/c3ccc(O)cc3"},
        {"id": "ERA_ACT_02", "name": "Raloxifene (ERA_ACT_02)",    "role": "ACTIVE", "potency": "Ki = 0.4 nM",   "smiles": "Oc1ccc2c(c1)sc(c3ccc(O)cc3)c2C(=O)c4ccc(OCCN5CCCCC5)cc4"},
        {"id": "ERA_ACT_03", "name": "Lasofoxifene (ERA_ACT_03)",  "role": "ACTIVE", "potency": "Ki = 1.5 nM",   "smiles": "C1CCN(C1)CCOc2ccc(cc2)[C@@H]3[C@H](CCc4c3ccc(O)c4)c5ccccc5"},
        {"id": "ERA_ACT_04", "name": "Bazedoxifene (ERA_ACT_04)",  "role": "ACTIVE", "potency": "Ki = 0.1 nM",   "smiles": "Cc1c(c2ccc(O)cc2)n(Cc3ccc(OCCN4CCCCCC4)cc3)c5ccc(O)cc15"},
        {"id": "ERA_ACT_05", "name": "17beta-Estradiol",           "role": "ACTIVE", "potency": "Kd = 0.1 nM",   "smiles": "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCc4c3ccc(O)c4"},
        {"id": "ERA_DEC_01", "name": "ZINC_Decoy_E1",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1)C2CCN(CC2)C(=O)c3ccc(cc3)S(=O)(=O)N(C)C"},
        {"id": "ERA_DEC_02", "name": "ZINC_Decoy_E2",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1ccc(cc1)S(=O)(=O)N2CCCC2C(=O)Nc3ccc(Cl)cc3"},
        {"id": "ERA_DEC_03", "name": "ZINC_Decoy_E3",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1)NC(=O)C2CCCN(C2)S(=O)(=O)c3ccc(F)cc3"},
        {"id": "ERA_DEC_04", "name": "ZINC_Decoy_E4",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "CCOC(=O)c1ccc(NC(=O)CN2CCN(CC2)c3ccccc3)cc1"},
        {"id": "ERA_DEC_05", "name": "ZINC_Decoy_E5",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1ccc(NC(=O)c2CCCN(C2)C(=O)c3ccco3)cc1C"},
    ],
    "1UYG": [
        {"id": "HSP_ACT_01", "name": "PU3 purine (HSP_ACT_01)",    "role": "ACTIVE", "potency": "IC50 = 15 nM",  "smiles": "COc1cc(OC)c(Cl)c(c1)Cc2nc(N)nc3n(CCCC#C)cnc23"},
        {"id": "HSP_ACT_02", "name": "BIIB021 (HSP_ACT_02)",       "role": "ACTIVE", "potency": "IC50 = 5.1 nM", "smiles": "COc1nc(C)c(Cc2cnc3nc(N)ncn23)c(Cl)c1C"},
        {"id": "HSP_ACT_03", "name": "Ganetespib (HSP_ACT_03)",    "role": "ACTIVE", "potency": "IC50 = 4.0 nM", "smiles": "CC(C)c1cc(c(O)cc1O)c2nn(c3ccc4ccccc4c3)c(=O)[nH]2"},
        {"id": "HSP_ACT_04", "name": "Luminespib (HSP_ACT_04)",    "role": "ACTIVE", "potency": "IC50 = 1.7 nM", "smiles": "CCNC(=O)c1noc(c2cc(C(C)C)c(O)cc2O)c1c3ccc(CN4CCOCC4)cc3"},
        {"id": "HSP_ACT_05", "name": "Onalespib (HSP_ACT_05)",     "role": "ACTIVE", "potency": "IC50 = 0.7 nM", "smiles": "CC(C)c1cc(C(=O)N2Cc3ccc(CN4CCN(C)CC4)cc3C2)c(O)cc1O"},
        {"id": "HSP_DEC_01", "name": "ZINC_Decoy_H1",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1)C(=O)Nc2cccc(c2)S(=O)(=O)N3CCCC3"},
        {"id": "HSP_DEC_02", "name": "ZINC_Decoy_H2",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1ccc(cc1)S(=O)(=O)NCC(=O)N2CCN(CC2)c3ccccc3"},
        {"id": "HSP_DEC_03", "name": "ZINC_Decoy_H3",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "CCOC(=O)c1ccc(cc1)N2CCN(CC2)C(=O)c3ccc(F)cc3"},
        {"id": "HSP_DEC_04", "name": "ZINC_Decoy_H4",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1)NC(=O)c2ccc(cc2)S(=O)(=O)N3CCOCC3"},
        {"id": "HSP_DEC_05", "name": "ZINC_Decoy_H5",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1cccc(c1)N2CCN(CC2)C(=O)CNS(=O)(=O)c3ccc(Cl)cc3"},
    ],
    "1M17": [
        {"id": "EGF_ACT_01", "name": "Erlotinib (EGF_ACT_01)",     "role": "ACTIVE", "potency": "IC50 = 2.0 nM",  "smiles": "COCCOc1cc2ncnc(Nc3cccc(c3)C#C)c2cc1OCCOC"},
        {"id": "EGF_ACT_02", "name": "Gefitinib (EGF_ACT_02)",     "role": "ACTIVE", "potency": "IC50 = 33 nM",   "smiles": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN4CCOCC4"},
        {"id": "EGF_ACT_03", "name": "Afatinib (EGF_ACT_03)",      "role": "ACTIVE", "potency": "IC50 = 0.5 nM",  "smiles": "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]4CCOC4"},
        {"id": "EGF_ACT_04", "name": "Lapatinib (EGF_ACT_04)",     "role": "ACTIVE", "potency": "IC50 = 10.8 nM", "smiles": "CS(=O)(=O)CCNCc1ccc(o1)c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2"},
        {"id": "EGF_ACT_05", "name": "Osimertinib (EGF_ACT_05)",   "role": "ACTIVE", "potency": "IC50 = 12 nM",   "smiles": "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc2nccc(n2)c3cn(C)c4ccccc34"},
        {"id": "EGF_DEC_01", "name": "ZINC_Decoy_G1",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1)C(=O)N2CCN(CC2)S(=O)(=O)c3ccc(C)cc3"},
        {"id": "EGF_DEC_02", "name": "ZINC_Decoy_G2",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1ccc(cc1)NC(=O)CN2CCN(CC2)C(=O)c3ccc(Cl)cc3"},
        {"id": "EGF_DEC_03", "name": "ZINC_Decoy_G3",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "CCOC(=O)c1ccc(NC(=O)c2ccc(cc2)S(=O)(=O)N3CCCC3)cc1"},
        {"id": "EGF_DEC_04", "name": "ZINC_Decoy_G4",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1OC)S(=O)(=O)N2CCN(CC2)C(=O)c3ccco3"},
        {"id": "EGF_DEC_05", "name": "ZINC_Decoy_G5",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Fc1ccc(cc1)S(=O)(=O)N2CCN(CC2)C(=O)Nc3ccc(C)cc3"},
    ],
    "1STP": [
        {"id": "STP_ACT_01", "name": "D-Biotin (STP_ACT_01)",      "role": "ACTIVE", "potency": "Kd = 0.04 pM",   "smiles": "C1[C@H]2[C@@H]([C@@H](S1)CCCCC(=O)O)NC(=O)N2"},
        {"id": "STP_ACT_02", "name": "Desthiobiotin (STP_ACT_02)", "role": "ACTIVE", "potency": "Kd = 1.0 nM",    "smiles": "C[C@H]1[C@H](NC(=O)N1)CCCCCC(=O)O"},
        {"id": "STP_ACT_03", "name": "2-Iminobiotin (STP_ACT_03)", "role": "ACTIVE", "potency": "Kd = 3.5 nM",    "smiles": "C1[C@H]2[C@@H]([C@@H](S1)CCCCC(=O)O)NC(=N)N2"},
        {"id": "STP_ACT_04", "name": "Diaminobiotin (STP_ACT_04)", "role": "ACTIVE", "potency": "Kd = 12 nM",     "smiles": "C1[C@H](N)[C@@H]([C@@H](S1)CCCCC(=O)O)N"},
        {"id": "STP_ACT_05", "name": "alpha-Lipoic acid (STP_ACT_05)", "role": "ACTIVE", "potency": "Kd = 700 nM", "smiles": "C1CSS[C@@H]1CCCCC(=O)O"},
        {"id": "STP_DEC_01", "name": "ZINC_Decoy_S1",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1ccc(cc1)S(=O)(=O)NC2CCCC2=O"},
        {"id": "STP_DEC_02", "name": "ZINC_Decoy_S2",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "O=C1CCC(C(=O)N1c2ccc(Cl)cc2)c3ccccc3"},
        {"id": "STP_DEC_03", "name": "ZINC_Decoy_S3",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "O=C1CC(C(=O)N1c2ccc(F)cc2)c3ccc(F)cc3"},
        {"id": "STP_DEC_04", "name": "ZINC_Decoy_S4",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1)N2C(=O)CCC2C(=O)O"},
        {"id": "STP_DEC_05", "name": "ZINC_Decoy_S5",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1ccc(NC(=O)C2CCCN2C(=O)C)cc1"},
    ],
    "4WKQ": [
        {"id": "WKQ_ACT_01", "name": "Gefitinib (WKQ_ACT_01)",     "role": "ACTIVE", "potency": "IC50 = 33 nM",   "smiles": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN4CCOCC4"},
        {"id": "WKQ_ACT_02", "name": "Erlotinib (WKQ_ACT_02)",     "role": "ACTIVE", "potency": "IC50 = 2.0 nM",  "smiles": "COCCOc1cc2ncnc(Nc3cccc(c3)C#C)c2cc1OCCOC"},
        {"id": "WKQ_ACT_03", "name": "Osimertinib (WKQ_ACT_03)",   "role": "ACTIVE", "potency": "IC50 = 12 nM",   "smiles": "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc2nccc(n2)c3cn(C)c4ccccc34"},
        {"id": "WKQ_ACT_04", "name": "Imatinib (WKQ_ACT_04)",      "role": "ACTIVE", "potency": "IC50 = 13 nM",   "smiles": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc4nccc(n4)c5cccnc5"},
        {"id": "WKQ_DEC_01", "name": "ZINC_Decoy_W1",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "COc1ccc(cc1)C(=O)N2CCN(CC2)S(=O)(=O)c3ccc(C)cc3"},
        {"id": "WKQ_DEC_02", "name": "ZINC_Decoy_W2",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Cc1ccc(cc1)NC(=O)CN2CCN(CC2)C(=O)c3ccc(Cl)cc3"},
        {"id": "WKQ_DEC_03", "name": "ZINC_Decoy_W3",              "role": "DECOY",  "potency": "Decoy (>10 uM)", "smiles": "Fc1ccc(cc1)S(=O)(=O)N2CCN(CC2)C(=O)Nc3ccc(C)cc3"},
    ],
}


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Covalent warhead flagging (R1 #5)
# ══════════════════════════════════════════════════════════════════════════════════════════════════
COVALENT_WARHEAD_SMARTS: Dict[str, str] = {
    "acrylamide_michael_acceptor": "[CX3;!R]=[CX3;!R][CX3;!R](=O)[NX3]",
    "acrylate_or_enone_michael_acceptor": "[CX3;!R]=[CX3;!R][CX3;!R](=O)[#6,OX2]",
    "vinyl_sulfone_or_sulfonamide": "[CX3;!R]=[CX3;!R][SX4](=O)(=O)",
    "alkynamide_or_ynone": "[CX2]#[CX2][CX3](=O)",
    "cyanoacrylamide": "[CX3]=[CX3](C#N)[CX3]=O",
    "alpha_halo_carbonyl": "[CX4;H2,H1]([Cl,Br,I])[CX3]=O",
    "aldehyde": "[CX3H1](=O)[#6]",
    "isothiocyanate": "N=C=S",
    "epoxide_or_aziridine": "[C]1[O,N][C]1",
    "sulfonyl_fluoride": "[SX4](=O)(=O)F",
    "boronic_acid": "[BX3]([OX2H1])[OX2H1]",
}
_COVALENT_PATTERNS = {k: Chem.MolFromSmarts(v) for k, v in COVALENT_WARHEAD_SMARTS.items()}


def flag_covalent_warheads(mol: Chem.Mol) -> Tuple[bool, List[str]]:
    """Lightweight SMARTS screen; docking is always non-covalent (pre-reaction recognition state)."""
    hits = [name for name, patt in _COVALENT_PATTERNS.items() if patt is not None and mol.HasSubstructMatch(patt)]
    return bool(hits), hits


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Stereochemistry authentication (R1 #5, R2 #5)
# ══════════════════════════════════════════════════════════════════════════════════════════════════
def analyze_stereo(mol: Chem.Mol) -> dict:
    """Detects defined/undefined tetrahedral centers and undefined stereogenic double bonds."""
    try:
        centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    except TypeError:
        centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    undefined = [int(i) for i, lab in centers if lab == "?"]
    defined = [(int(i), lab) for i, lab in centers if lab != "?"]

    n_undef_db = 0
    n_def_db = 0
    try:
        for si in Chem.FindPotentialStereo(mol):
            if si.type == Chem.StereoType.Bond_Double:
                if si.specified == Chem.StereoSpecified.Unspecified:
                    n_undef_db += 1
                else:
                    n_def_db += 1
    except Exception:
        pass

    return {
        "n_stereocenters": len(centers),
        "n_defined_stereocenters": len(defined),
        "n_undefined_stereocenters": len(undefined),
        "cip_labels": [f"{i}:{lab}" for i, lab in defined],
        "n_defined_double_bonds": n_def_db,
        "n_undefined_double_bonds": n_undef_db,
        "stereo_fully_defined": (len(undefined) == 0 and n_undef_db == 0),
    }


def enumerate_stereo_entries(entry: dict, max_isomers: int) -> List[dict]:
    """Expands an entry with undefined stereo into explicit stereoisomer entries (only unassigned elements)."""
    if EnumerateStereoisomers is None or entry.get("mol_3d") is not None:
        return [entry]
    mol = Chem.MolFromSmiles(entry["smiles"])
    if mol is None:
        return [entry]
    st = analyze_stereo(mol)
    if st["stereo_fully_defined"]:
        return [entry]
    opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=int(max_isomers), tryEmbedding=False)
    isomers = list(EnumerateStereoisomers(mol, options=opts))
    if len(isomers) <= 1:
        return [entry]
    out = []
    for k, iso in enumerate(isomers, start=1):
        e = dict(entry)
        e["id"] = f"{entry['id']}_iso{k}"
        e["name"] = f"{entry['name']} [stereoisomer {k}/{len(isomers)}]"
        e["smiles"] = Chem.MolToSmiles(iso, isomericSmiles=True, canonical=True)
        e["parent_id"] = entry["id"]
        e["stereo_enumerated"] = True
        out.append(e)
    return out


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Standardization (salt stripping + neutral parent)
# ══════════════════════════════════════════════════════════════════════════════════════════════════
def standardize_and_strip_salts(raw_mol: Chem.Mol) -> Chem.Mol:
    """
    Largest-fragment selection + Uncharger (neutral PARENT only). This is NOT the physiological state:
    ionization at the target pH is applied afterwards by `protonate_at_ph()`. Conformers are preserved.
    """
    frags = Chem.GetMolFrags(raw_mol, asMols=True, sanitizeFrags=True)
    clean = max(frags, key=lambda m: m.GetNumHeavyAtoms()) if frags else raw_mol
    if rdMolStandardize is not None:
        try:
            unch = rdMolStandardize.Uncharger().uncharge(clean)
            if unch is not None and (clean.GetNumConformers() == 0 or unch.GetNumConformers() > 0):
                clean = unch
        except Exception:
            pass
    return clean


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# TRUE physiological-pH ionization (R2 #5 + audit): rdkit_smarts -> obabel -p -> dimorphite_dl
# ══════════════════════════════════════════════════════════════════════════════════════════════════
def available_protonation_engines() -> Dict[str, bool]:
    try:
        import dimorphite_dl  # noqa: F401
        has_dimorphite = True
    except Exception:
        has_dimorphite = False
    return {"dimorphite_dl": has_dimorphite, "obabel": shutil.which("obabel") is not None, "rdkit_smarts": True}


def _dimorphite_smiles(smiles: str, ph: float) -> Optional[str]:
    import dimorphite_dl as dd

    out = None
    if hasattr(dd, "protonate_smiles"):  # Dimorphite-DL 2.x functional API
        try:
            out = dd.protonate_smiles(smiles, ph_min=ph, ph_max=ph, max_variants=1, precision=0.0)
        except TypeError:
            out = dd.protonate_smiles(smiles, ph_min=ph, ph_max=ph)
    elif hasattr(dd, "DimorphiteDL"):  # Dimorphite-DL 1.3 class API
        out = dd.DimorphiteDL(min_ph=ph, max_ph=ph, max_variants=1, label_states=False, pka_precision=0.0).protonate(smiles)
    if not out:
        return None
    first = out[0]
    if isinstance(first, Chem.Mol):
        return Chem.MolToSmiles(first, isomericSmiles=True)
    return str(first).split()[0]


def _obabel_smiles(smiles: str, ph: float) -> Optional[str]:
    ob = shutil.which("obabel")
    if not ob:
        return None
    res = subprocess.run([ob, f"-:{smiles}", "-osmi", "-p", str(ph)], capture_output=True, text=True, timeout=60)
    if res.returncode != 0 or not res.stdout.strip():
        return None
    return res.stdout.strip().split()[0]


# SMARTS rule tables: (rule name, SMARTS, index of the atom to ionize, pKa used for pH comparison)
_ACID_RULES = [
    ("carboxylic_acid", "[CX3](=O)[OX2H1]", 2, 4.2),
    ("sulfonic_acid", "[SX4](=O)(=O)[OX2H1]", 3, -1.0),
]
_AMIDINE_RULE = ("amidine_guanidine", "[CX3;!$(C-[OX2,SX2])](=[NX2;!$(N~[!#6;!#1;!#7]);!$(N-C=O);!$(N-a)])[NX3;!$(N-C=O);!$(N-S)]", 2, 12.0)
_AMINE_SMARTS = (
    "[NX3;+0;!$(N-[!#6;!#1]);!$(N-[#6;!X4]);"
    "!$(N-[CX4]-[CX3]=O);"
    "!$(N1CCOCC1);!$(N1CCN(-C=O)CC1);!$(N1CCN(-S(=O)=O)CC1)]"
)
_ACID_PATTS = [(n, Chem.MolFromSmarts(s), i, p) for n, s, i, p in _ACID_RULES]
_AMIDINE_PATT = (_AMIDINE_RULE[0], Chem.MolFromSmarts(_AMIDINE_RULE[1]), _AMIDINE_RULE[2], _AMIDINE_RULE[3])
_AMINE_PATT = Chem.MolFromSmarts(_AMINE_SMARTS)


def _set_cation(atom: Chem.Atom) -> None:
    h = atom.GetTotalNumHs()
    atom.SetFormalCharge(atom.GetFormalCharge() + 1)
    atom.SetNumExplicitHs(h + 1)
    atom.SetNoImplicit(True)


def _set_anion(atom: Chem.Atom) -> None:
    atom.SetFormalCharge(atom.GetFormalCharge() - 1)
    atom.SetNumExplicitHs(0)
    atom.SetNoImplicit(False)


def smarts_ph_ionize(mol: Chem.Mol, ph: float) -> Tuple[Chem.Mol, List[str]]:
    """
    Order-preserving explicit RDKit pH rules (coordinates/atom indices untouched):
      carboxylic/sulfonic acids -> anions when pH > pKa; amidines/guanidines -> cations (pKa ~12);
      aliphatic amines (pKa ~9-10.5) -> cations when pH < pKa; sulfonamides, phenols, anilines, amides,
      aromatic N-heterocycles, morpholines & acyl-piperazines stay neutral. Only one cation per 3-bond
      neighbourhood (second protonation is suppressed).
    """
    rw = Chem.RWMol(mol)
    Chem.SanitizeMol(rw)
    sites: List[str] = []

    for name, patt, idx, pka in _ACID_PATTS:
        if ph > pka:
            for match in rw.GetSubstructMatches(patt):
                atom = rw.GetAtomWithIdx(match[idx])
                if atom.GetFormalCharge() == 0:
                    _set_anion(atom)
                    sites.append(f"{name}@{match[idx]}")

    dm = Chem.GetDistanceMatrix(rw)
    candidates = []  # (priority, benzylic_score, atom_idx, rule)
    for match in rw.GetSubstructMatches(_AMIDINE_PATT[1]):
        if ph < _AMIDINE_PATT[3]:
            candidates.append((0, 0, match[_AMIDINE_PATT[2]], _AMIDINE_PATT[0]))
    for (n_idx,) in rw.GetSubstructMatches(_AMINE_PATT):
        atom = rw.GetAtomWithIdx(n_idx)
        n_h = atom.GetTotalNumHs()
        pka = 10.5 if n_h == 1 else (10.0 if n_h == 2 else 9.0)
        if ph < pka:
            benzylic = sum(
                1 for nb in atom.GetNeighbors()
                if any(nn.GetIsAromatic() for nn in nb.GetNeighbors() if nn.GetIdx() != n_idx)
            )
            candidates.append((1, benzylic, n_idx, "aliphatic_amine"))
    candidates.sort(key=lambda c: (c[0], c[1], c[2]))

    chosen: List[int] = []
    for _, _, idx, rule in candidates:
        if any(dm[idx][c] <= 3 for c in chosen):
            continue
        if rw.GetAtomWithIdx(idx).GetFormalCharge() != 0:
            continue
        _set_cation(rw.GetAtomWithIdx(idx))
        chosen.append(idx)
        sites.append(f"{rule}@{idx}")

    Chem.SanitizeMol(rw)
    return rw.GetMol(), sites


def _inchi_skeleton(mol: Chem.Mol) -> Optional[str]:
    """Connectivity + double-bond + tetrahedral stereo InChI layers (independent of charge/H state)."""
    try:
        inchi = Chem.MolToInchi(mol)
    except Exception:
        return None
    if not inchi:
        return None
    layers = inchi.split("/")[2:]
    return "/".join(l for l in layers if l[:1] in ("c", "b", "t", "m", "s"))


def _same_skeleton(a: Chem.Mol, b: Chem.Mol) -> bool:
    sa, sb = _inchi_skeleton(a), _inchi_skeleton(b)
    if sa is None or sb is None:
        return a.GetNumHeavyAtoms() == b.GetNumHeavyAtoms()
    return sa == sb


def _transfer_protonation(base: Chem.Mol, prot: Chem.Mol) -> Optional[Chem.Mol]:
    """Maps charges/H-counts of an engine-produced protomer onto the coordinate-bearing base molecule."""
    try:
        q = Chem.RWMol(prot)
        for a in q.GetAtoms():
            a.SetFormalCharge(0)
        for b in list(q.GetBonds()):
            q.ReplaceBond(b.GetIdx(), Chem.BondFromSmarts("~"))
        match = base.GetSubstructMatch(q)
        if len(match) != prot.GetNumAtoms() or prot.GetNumAtoms() != base.GetNumAtoms():
            return None
        rw = Chem.RWMol(base)
        for p_idx, b_idx in enumerate(match):
            pa, ba = prot.GetAtomWithIdx(p_idx), rw.GetAtomWithIdx(b_idx)
            if pa.GetFormalCharge() != ba.GetFormalCharge() or pa.GetTotalNumHs() != ba.GetTotalNumHs():
                ba.SetFormalCharge(pa.GetFormalCharge())
                ba.SetNumExplicitHs(pa.GetTotalNumHs())
                ba.SetNoImplicit(True)
        Chem.SanitizeMol(rw)
        return rw.GetMol()
    except Exception:
        return None


def protonate_at_ph(
    neutral_mol: Chem.Mol,
    ph: float = DEFAULT_PH,
    engine_pref: str = "auto",
    neutralize_only: bool = False,
) -> Tuple[Chem.Mol, str, List[str]]:
    """
    Returns (protonated heavy-atom mol, engine label, notes). Engine priority in `auto` mode:
    RDKit SMARTS pH rules -> `obabel -p <pH>` -> `dimorphite_dl`. Engine output is rejected if it
    changes the heavy-atom skeleton or stereochemistry (InChI c/b/t layers), falling through cleanly.
    """
    notes: List[str] = []
    if neutralize_only or engine_pref == "neutralize":
        return neutral_mol, "uncharger_neutral_only", ["--neutralize-only requested: no pH ionization applied"]

    avail = available_protonation_engines()
    order = ["smarts", "obabel", "dimorphite"] if engine_pref == "auto" else [engine_pref, "smarts"]
    has_coords = neutral_mol.GetNumConformers() > 0
    neutral_smi = Chem.MolToSmiles(neutral_mol, isomericSmiles=True, canonical=True)

    for eng in order:
        try:
            if eng == "smarts":
                mol_out, sites = smarts_ph_ionize(neutral_mol, ph)
                return mol_out, f"rdkit_smarts_pH{ph:g}", notes + [f"sites: {', '.join(sites) if sites else 'none (neutral at this pH)'}"]

            if eng == "dimorphite":
                if not avail["dimorphite_dl"]:
                    notes.append("dimorphite_dl not installed")
                    continue
                smi, label = _dimorphite_smiles(neutral_smi, ph), "dimorphite_dl"
            elif eng == "obabel":
                if not avail["obabel"]:
                    notes.append("obabel not on PATH")
                    continue
                smi, label = _obabel_smiles(neutral_smi, ph), f"obabel_p{ph:g}"
            else:
                notes.append(f"unknown engine '{eng}'")
                continue

            if not smi:
                notes.append(f"{label} returned no structure")
                continue
            p = Chem.MolFromSmiles(smi)
            if p is None or not _same_skeleton(neutral_mol, p):
                notes.append(f"{label} output rejected (skeleton/stereo mismatch or unparsable)")
                continue
            if has_coords:
                mapped = _transfer_protonation(neutral_mol, p)
                if mapped is None:
                    notes.append(f"{label} protomer could not be mapped onto 3D coordinates")
                    continue
                return mapped, label, notes
            return p, label, notes
        except Exception as exc:  # engine failure -> next engine
            notes.append(f"{eng} failed: {exc}")
            continue

    return neutral_mol, "uncharger_neutral_only", notes + ["all ionization engines failed"]


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# PDBQT utilities
# ══════════════════════════════════════════════════════════════════════════════════════════════════
def strip_pdbqt_model_tags(pdbqt_text: str) -> str:
    """Strips MODEL / ENDMDL tags so AutoDock Vina's C++ parser accepts single-ligand PDBQT files."""
    return "".join(
        line + "\n" for line in pdbqt_text.splitlines() if not line.startswith(("MODEL", "ENDMDL"))
    )


def translate_mol_to_center(mol: Chem.Mol, target_center: List[float]) -> None:
    """Rigidly translates a conformer centroid to the receptor binding-pocket center (geometry unchanged)."""
    conf = mol.GetConformer()
    pts = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())], dtype=float)
    centroid = pts.mean(axis=0)
    shift = np.array(target_center, dtype=float) - centroid
    for i in range(mol.GetNumAtoms()):
        p = pts[i] + shift
        conf.SetAtomPosition(i, (float(p[0]), float(p[1]), float(p[2])))


def compile_ligand_to_pdbqt(mol_h: Chem.Mol, temp_sdf: Path, out_pdbqt: Path) -> str:
    """Compiles a 3D protonated RDKit molecule into a flexible torsion-tree .pdbqt file."""
    try:
        from meeko import MoleculePreparation, PDBQTWriterLegacy

        prep = MoleculePreparation()
        setup_list = prep.prepare(mol_h)
        pdbqt_str, is_ok, _ = PDBQTWriterLegacy.write_string(setup_list[0])
        if is_ok and ("ATOM" in pdbqt_str or "HETATM" in pdbqt_str):
            out_pdbqt.write_text(strip_pdbqt_model_tags(pdbqt_str), encoding="utf-8")
            return "Meeko Torsion-Tree Compiler"
    except Exception:
        pass

    obabel_bin = shutil.which("obabel")
    if obabel_bin:
        cmd = [obabel_bin, "-isdf", str(temp_sdf), "-opdbqt", "-O", str(out_pdbqt)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0 and out_pdbqt.is_file() and out_pdbqt.stat().st_size > 100:
            clean_txt = strip_pdbqt_model_tags(out_pdbqt.read_text(encoding="utf-8", errors="ignore"))
            out_pdbqt.write_text(clean_txt, encoding="utf-8")
            return "OpenBabel Torsion-Tree Compiler"

    raise RuntimeError(f"Failed to compile {out_pdbqt.name}: ensure `meeko` or `obabel` is installed.")


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Library ingestion: built-in / SMILES / SDF (3D-preserving) / DEKOIS-DUD-E actives+decoys
# ══════════════════════════════════════════════════════════════════════════════════════════════════
_ID_TAGS = ("_Name", "ID", "ZINC_ID", "CHEMBL_ID", "DEKOIS_ID", "MOLECULE_ID", "Molecule_ID", "NAME", "TITLE", "COMPOUND_NAME")
_NAME_TAGS = ("NAME", "COMPOUND_NAME", "TITLE")
_ROLE_TAGS = ("ROLE", "ACTIVITY", "CLASS", "LABEL", "TYPE")
_ACTIVE_TOKENS = {"ACTIVE", "ACTIVES", "1", "TRUE", "A", "LIGAND"}
_DECOY_TOKENS = {"DECOY", "DECOYS", "INACTIVE", "0", "FALSE", "D", "NONBINDER"}


def _safe_id(raw: str, fallback: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.\-]+", "_", (raw or "").strip()).strip("_")
    return s or fallback


def mol_delta_z(mol: Chem.Mol) -> float:
    """Δz = z_max − z_min (Å) of the first conformer (0.0 when no conformer exists)."""
    if mol.GetNumConformers() == 0:
        return 0.0
    conf = mol.GetConformer()
    zs = [conf.GetAtomPosition(i).z for i in range(mol.GetNumAtoms())]
    return float(max(zs) - min(zs)) if zs else 0.0


def _role_from_props(mol: Chem.Mol, name: str, role_override: Optional[str]) -> str:
    if role_override:
        return role_override
    for tag in _ROLE_TAGS:
        if mol.HasProp(tag):
            val = mol.GetProp(tag).strip().upper()
            if val in _ACTIVE_TOKENS:
                return "ACTIVE"
            if val in _DECOY_TOKENS:
                return "DECOY"
    return "DECOY" if "DECOY" in name.upper() else "ACTIVE"


def _read_sdf_records(
    path: Path, pdb_id: str, role_override: Optional[str], used_ids: set, load_log: List[str]
) -> List[dict]:
    records: List[dict] = []
    suppl = Chem.SDMolSupplier(str(path), removeHs=False)
    n_skipped = 0
    for idx, mol in enumerate(suppl, start=1):
        if mol is None:
            n_skipped += 1
            continue
        orig_id = ""
        for tag in _ID_TAGS:
            val = mol.GetProp(tag).strip() if mol.HasProp(tag) else ""
            if val:
                orig_id = val
                break
        lig_id = _safe_id(orig_id, f"{pdb_id}_{path.stem}_{idx:04d}")
        base_id, dup = lig_id, 1
        while lig_id in used_ids:
            dup += 1
            lig_id = f"{base_id}_dup{dup}"
        used_ids.add(lig_id)

        name = orig_id or lig_id
        for tag in _NAME_TAGS:
            if mol.HasProp(tag) and mol.GetProp(tag).strip():
                name = mol.GetProp(tag).strip()
                break

        dz = mol_delta_z(mol)
        has_3d = mol.GetNumConformers() > 0 and dz >= FLAT_DELTA_Z_A
        work = Chem.Mol(mol)
        if has_3d:
            try:
                Chem.AssignStereochemistryFrom3D(work)
            except Exception:
                pass
        try:
            smi = Chem.MolToSmiles(Chem.RemoveHs(work), isomericSmiles=True, canonical=True)
        except Exception:
            n_skipped += 1
            continue

        records.append({
            "id": lig_id,
            "name": name,
            "source_id": orig_id or lig_id,
            "role": _role_from_props(mol, name, role_override),
            "potency": mol.GetProp("POTENCY").strip() if mol.HasProp("POTENCY") else "Custom Upload",
            "smiles": smi,
            "source": f"sdf:{path.name}",
            "mol_3d": work if has_3d else None,
            "input_delta_z_A": round(dz, 4),
            "input_format": "SDF_3D" if has_3d else "SDF_2D_or_flat",
        })
    if n_skipped:
        load_log.append(f"{path.name}: {n_skipped} unreadable molecule(s) skipped")
    return records


def load_custom_sdf_or_smiles(
    sdf_path: Optional[Path],
    smiles_file: Optional[Path],
    pdb_id: str,
    actives_sdf: Optional[Path] = None,
    decoys_sdf: Optional[Path] = None,
    load_log: Optional[List[str]] = None,
) -> List[dict]:
    """
    Loads molecules from --actives-sdf / --decoys-sdf (DEKOIS 2.0, DUD-E, LIT-PCBA style; roles forced),
    a combined --sdf (ROLE tag or name-based roles), a --smiles file (`SMILES  ID  [ACTIVE|DECOY]`),
    or the built-in benchmark cohort. Original molecule IDs are preserved. SDF molecules that already
    carry valid 3D coordinates (Δz >= 0.05 Å) keep their geometry (`mol_3d`); flat/2D ones are re-embedded.
    """
    load_log = load_log if load_log is not None else []
    used_ids: set = set()
    records: List[dict] = []

    for p, role in ((actives_sdf, "ACTIVE"), (decoys_sdf, "DECOY")):
        if p is not None:
            p = Path(p)
            if not p.is_file():
                raise FileNotFoundError(f"SDF not found: {p}")
            records.extend(_read_sdf_records(p, pdb_id, role, used_ids, load_log))

    if sdf_path is not None and Path(sdf_path).is_file():
        records.extend(_read_sdf_records(Path(sdf_path), pdb_id, None, used_ids, load_log))

    if smiles_file is not None and Path(smiles_file).is_file():
        for idx, ln in enumerate(Path(smiles_file).read_text(encoding="utf-8").splitlines(), start=1):
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            parts = ln.replace(",", " ").split()
            smi = parts[0]
            orig = parts[1] if len(parts) > 1 else ""
            lig_id = _safe_id(orig, f"{pdb_id}_LIG_{idx:04d}")
            base_id, dup = lig_id, 1
            while lig_id in used_ids:
                dup += 1
                lig_id = f"{base_id}_dup{dup}"
            used_ids.add(lig_id)
            tok = parts[2].upper() if len(parts) > 2 else ""
            role = "ACTIVE" if tok in _ACTIVE_TOKENS else "DECOY" if tok in _DECOY_TOKENS else (
                "DECOY" if "DECOY" in (orig or "").upper() else "ACTIVE")
            records.append({
                "id": lig_id, "name": orig or lig_id, "source_id": orig or lig_id, "role": role,
                "potency": "Custom SMILES", "smiles": smi, "source": f"smiles:{Path(smiles_file).name}",
                "mol_3d": None, "input_delta_z_A": 0.0, "input_format": "SMILES_1D",
            })

    if records:
        return records

    key = pdb_id.upper()
    if key not in BENCHMARK_LIBRARIES:
        raise ValueError(
            f"No ligand source for '{pdb_id}': supply --sdf / --smiles / --actives-sdf + --decoys-sdf "
            f"(built-in libraries exist only for {', '.join(BENCHMARK_LIBRARIES)})."
        )
    out = []
    for e in BENCHMARK_LIBRARIES[key]:
        d = dict(e)
        d.update({"source": "builtin_benchmark", "source_id": e["id"], "mol_3d": None,
                  "input_delta_z_A": 0.0, "input_format": "SMILES_1D"})
        out.append(d)
    return out


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Single-ligand preparation
# ══════════════════════════════════════════════════════════════════════════════════════════════════
def prepare_single_ligand(
    entry: dict,
    pocket_center: List[float],
    pdbqt_dir: Path,
    seed: int = 42,
    ph: float = DEFAULT_PH,
    protonation_engine: str = "auto",
    neutralize_only: bool = False,
    mmff_max_iters: int = 1500,
) -> Tuple[dict, Chem.Mol]:
    """
    Strips salts -> neutral parent -> stereo audit -> pH ionization -> (preserve SDF 3D | ETKDGv3 embed)
    -> MMFF94s relaxation with convergence code -> descriptors/covalent flag -> centering -> PDBQT.
    """
    lig_id = entry["id"]
    mol3d_in = entry.get("mol_3d")
    use_3d = mol3d_in is not None and mol3d_in.GetNumConformers() > 0 and mol_delta_z(mol3d_in) >= FLAT_DELTA_Z_A

    # 1. Parse input (3D SDF heavy-atom skeleton with coordinates, or SMILES)
    if use_3d:
        raw_mol = Chem.RemoveHs(mol3d_in)
        try:
            Chem.AssignStereochemistryFrom3D(raw_mol)
        except Exception:
            pass
        input_dz = mol_delta_z(mol3d_in)
    else:
        raw_mol = Chem.MolFromSmiles(entry["smiles"])
        input_dz = float(entry.get("input_delta_z_A", 0.0))
    if raw_mol is None:
        raise ValueError(f"Invalid structure for {lig_id}: {entry.get('smiles')}")

    # 2. Salt stripping + neutral parent; stereo audit and descriptors on the neutral parent
    clean_mol = standardize_and_strip_salts(raw_mol)
    if use_3d and clean_mol.GetNumConformers() == 0:
        use_3d = False  # coordinates lost during standardization -> fall back to embedding
    neutral_smiles = Chem.MolToSmiles(clean_mol, isomericSmiles=True, canonical=True)
    stereo = analyze_stereo(clean_mol)

    mw = float(Descriptors.MolWt(clean_mol))
    clogp = float(Descriptors.MolLogP(clean_mol))
    tpsa = float(Descriptors.TPSA(clean_mol))
    hbd = int(Descriptors.NumHDonors(clean_mol))
    hba = int(Descriptors.NumHAcceptors(clean_mol))
    rotb = int(Descriptors.NumRotatableBonds(clean_mol))
    n_heavy = int(clean_mol.GetNumHeavyAtoms())
    qed_score = float(QED.qed(clean_mol))
    formula = rdMolDescriptors.CalcMolFormula(clean_mol)
    ro5_violations = int(mw > 500.0) + int(clogp > 5.0) + int(hbd > 5) + int(hba > 10)
    has_warhead, warhead_types = flag_covalent_warheads(clean_mol)

    # 3. TRUE pH ionization
    if not use_3d:
        clean_mol.RemoveAllConformers()
    prot_mol, engine_label, engine_notes = protonate_at_ph(
        clean_mol, ph=ph, engine_pref=protonation_engine, neutralize_only=neutralize_only
    )
    formal_charge = int(Chem.GetFormalCharge(prot_mol))
    protonated_smiles = Chem.MolToSmiles(prot_mol, isomericSmiles=True, canonical=True)

    # 4. Coordinates: preserve SDF 3D geometry, else ETKDGv3 embedding
    mol_h = Chem.AddHs(prot_mol, addCoords=True) if use_3d else Chem.AddHs(prot_mol)
    if use_3d:
        coordinate_source, embedding_method = "SDF_3D_preserved", "none (input geometry retained)"
    else:
        coordinate_source = "embedded_from_SMILES" if entry.get("input_format", "SMILES_1D").startswith("SMILES") \
            else "embedded_from_flat_SDF"
        params = AllChem.ETKDGv3()
        params.randomSeed = int(seed)
        embedding_method = "ETKDGv3"
        if AllChem.EmbedMolecule(mol_h, params) != 0:
            params2 = AllChem.ETKDGv2()
            params2.randomSeed = int(seed)
            embedding_method = "ETKDGv2"
            if AllChem.EmbedMolecule(mol_h, params2) != 0:
                embedding_method = "random_coords"
                if AllChem.EmbedMolecule(mol_h, useRandomCoords=True, randomSeed=int(seed)) != 0:
                    raise RuntimeError(f"3D embedding failed for {lig_id}")

    # 5. MMFF94s relaxation with explicit convergence code (0 = converged, 1 = maxIters reached, -1 = setup failed)
    forcefield_used = "MMFF94s"
    mmff_energy = 0.0
    mmff_rc: Optional[int] = None
    if AllChem.MMFFHasAllMoleculeParams(mol_h):
        mmff_rc = int(AllChem.MMFFOptimizeMolecule(mol_h, mmffVariant="MMFF94s", maxIters=int(mmff_max_iters)))
        mp = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
        if mp is not None:
            ff = AllChem.MMFFGetMoleculeForceField(mol_h, mp)
            if ff is not None:
                mmff_energy = float(ff.CalcEnergy())
        mmff_converged = (mmff_rc == 0)
    else:
        forcefield_used = "UFF"
        mmff_rc = int(AllChem.UFFOptimizeMolecule(mol_h, maxIters=int(mmff_max_iters)))
        ff = AllChem.UFFGetMoleculeForceField(mol_h)
        if ff is not None:
            mmff_energy = float(ff.CalcEnergy())
        mmff_converged = False  # MMFF94s did not run; UFF code kept in forcefield_return_code

    # 6. Stereo round-trip check (3D -> perceived stereo must equal the input stereo)
    stereo_roundtrip_ok: Optional[bool] = None
    try:
        chk = Chem.Mol(mol_h)
        Chem.AssignStereochemistryFrom3D(chk)
        stereo_roundtrip_ok = Chem.MolToSmiles(Chem.RemoveHs(chk), isomericSmiles=True) == protonated_smiles \
            if stereo["n_defined_stereocenters"] or stereo["n_defined_double_bonds"] else None
    except Exception:
        stereo_roundtrip_ok = None

    # 7. Translate rigidly to the Stage 1 pocket center
    translate_mol_to_center(mol_h, pocket_center)

    mol_h.SetProp("_Name", entry["name"])
    props = {
        "LIGAND_ID": lig_id, "ROLE": entry["role"], "CANONICAL_ISOMERIC_SMILES": neutral_smiles,
        "PROTONATED_SMILES": protonated_smiles, "FORMULA": formula, "MW": f"{mw:.2f}",
        "CLOGP": f"{clogp:.2f}", "TPSA": f"{tpsa:.2f}", "HBD": str(hbd), "HBA": str(hba), "ROTB": str(rotb),
        "QED": f"{qed_score:.3f}", "TARGET_PH": f"{ph:g}", "PROTONATION_ENGINE": engine_label,
        "FORMAL_CHARGE": str(formal_charge), "FORCEFIELD": forcefield_used,
        "MMFF94S_CONVERGED": str(bool(mmff_converged)), "MMFF94S_ENERGY_KCAL": f"{mmff_energy:.2f}",
        "COORDINATE_SOURCE": coordinate_source, "HAS_COVALENT_WARHEAD": str(has_warhead),
        "EXPERIMENTAL_POTENCY": entry.get("potency", "N/A"),
    }
    for k, v in props.items():
        mol_h.SetProp(k, v)

    # 8. Export individual .sdf and compile torsion-tree .pdbqt
    temp_sdf = pdbqt_dir / f"{lig_id}_prepared.sdf"
    with Chem.SDWriter(str(temp_sdf)) as w:
        w.write(mol_h)
    out_pdbqt = pdbqt_dir / f"{lig_id}.pdbqt"
    compiler_name = compile_ligand_to_pdbqt(mol_h, temp_sdf, out_pdbqt)

    rec_dict = {
        "ligand_id": lig_id,
        "name": entry["name"],
        "source_id": entry.get("source_id", lig_id),
        "parent_id": entry.get("parent_id"),
        "source": entry.get("source", "unknown"),
        "role": entry["role"],
        "canonical_smiles": neutral_smiles,
        "canonical_isomeric_smiles": neutral_smiles,
        "protonated_smiles": protonated_smiles,
        "formula": formula,
        "heavy_atoms": n_heavy,
        "mw": round(mw, 1),
        "clogp": round(clogp, 2),
        "tpsa_A2": round(tpsa, 1),
        "hbd": hbd,
        "hba": hba,
        "hbd_hba": f"{hbd}/{hba}",
        "rot_bonds": rotb,
        "formal_charge": formal_charge,
        "qed": round(qed_score, 3),
        "lipinski_violations": ro5_violations,
        "lipinski_pass": ro5_violations <= 1,
        "target_ph": float(ph),
        "protonation_engine": engine_label,
        "protonation_notes": engine_notes,
        "n_stereocenters": stereo["n_stereocenters"],
        "n_defined_stereocenters": stereo["n_defined_stereocenters"],
        "n_undefined_stereocenters": stereo["n_undefined_stereocenters"],
        "n_undefined_double_bonds": stereo["n_undefined_double_bonds"],
        "cip_labels": stereo["cip_labels"],
        "stereo_fully_defined": stereo["stereo_fully_defined"],
        "stereo_roundtrip_ok": stereo_roundtrip_ok,
        "stereo_enumerated": bool(entry.get("stereo_enumerated", False)),
        "coordinate_source": coordinate_source,
        "input_delta_z_A": round(float(input_dz), 4),
        "embedding_method": embedding_method,
        "forcefield": forcefield_used,
        "mmff94s_converged": bool(mmff_converged),
        "mmff94s_return_code": mmff_rc,
        "mmff94s_max_iters": int(mmff_max_iters),
        "mmff94s_energy_kcal_mol": round(mmff_energy, 2),
        "has_covalent_warhead": bool(has_warhead),
        "covalent_warhead_types": warhead_types,
        "docking_mode_note": "non-covalent pre-reaction recognition state" if has_warhead else "",
        "experimental_potency": entry.get("potency", "N/A"),
        "pdbqt_compiler": compiler_name,
        "pdbqt_path": str(out_pdbqt),
        "sdf_path": str(temp_sdf),
    }
    return rec_dict, mol_h


def _prep_worker(task: tuple) -> Tuple[int, Optional[dict], Optional[dict]]:
    """Top-level macOS spawn-safe worker for parallel SMILES ligand preparation."""
    idx, entry, pocket_center, pdbqt_dir_str, seed, ph, engine, neut_only, max_iters = task
    try:
        rec, _ = prepare_single_ligand(
            entry, pocket_center, Path(pdbqt_dir_str), seed=seed + idx, ph=ph,
            protonation_engine=engine, neutralize_only=neut_only, mmff_max_iters=max_iters,
        )
        return idx, rec, None
    except Exception as exc:  # noqa: BLE001
        return idx, None, {"ligand_id": entry.get("id"), "error": str(exc)}


def _mean(vals: List[float], nd: int) -> float:
    return round(float(np.mean(vals)), nd) if vals else 0.0


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Target-level driver
# ══════════════════════════════════════════════════════════════════════════════════════════════════
def run_stage3_for_target(
    pdb_id: str,
    workspace_dir: Path,
    sdf_path: Optional[Path] = None,
    smiles_file: Optional[Path] = None,
    seed: int = 42,
    ph: float = DEFAULT_PH,
    protonation_engine: str = "auto",
    neutralize_only: bool = False,
    enumerate_stereoisomers: bool = False,
    max_stereoisomers: int = 8,
    mmff_max_iters: int = 1500,
    actives_sdf: Optional[Path] = None,
    decoys_sdf: Optional[Path] = None,
    workers: int = 1,
) -> dict:
    """Runs Stage 3 v2.0.0 for one target and writes stage3_manifest.json + CSV + combined SDF + PDBQTs."""
    workspace_dir = Path(workspace_dir).resolve()
    s1_manifest_path = workspace_dir / "stage1_manifest.json"
    if not s1_manifest_path.is_file():
        from stage1_target_prep import run_stage1_target_prep
        run_stage1_target_prep(pdb_id=pdb_id, out_dir=workspace_dir)

    s1 = json.loads(s1_manifest_path.read_text(encoding="utf-8"))
    pocket_center = [s1["docking_box"]["center_x"], s1["docking_box"]["center_y"], s1["docking_box"]["center_z"]]

    s3_dir = workspace_dir / "03_Stage3_Ligand_Library"
    pdbqt_dir = s3_dir / "meeko_pdbqt_inputs"
    pdbqt_dir.mkdir(parents=True, exist_ok=True)

    load_log: List[str] = []
    raw_entries = load_custom_sdf_or_smiles(
        Path(sdf_path) if sdf_path else None, Path(smiles_file) if smiles_file else None,
        pdb_id.upper(), actives_sdf=actives_sdf, decoys_sdf=decoys_sdf, load_log=load_log,
    )
    if enumerate_stereoisomers:
        expanded: List[dict] = []
        for e in raw_entries:
            expanded.extend(enumerate_stereo_entries(e, max_stereoisomers))
        raw_entries = expanded

    n_workers = (os.cpu_count() or 1) if workers == 0 else max(1, int(workers))
    can_parallel = n_workers > 1 and len(raw_entries) > 1 and all(e.get("mol_3d") is None for e in raw_entries)

    prepared_records: List[dict] = []
    failures: List[dict] = []
    combined_sdf = s3_dir / "standardized_ligands_3D_MMFF94s.sdf"

    if can_parallel:
        tasks = [
            (idx, entry, pocket_center, str(pdbqt_dir), seed, ph, protonation_engine, neutralize_only, mmff_max_iters)
            for idx, entry in enumerate(raw_entries)
        ]
        results_by_idx: Dict[int, dict] = {}
        with cf.ProcessPoolExecutor(max_workers=min(n_workers, len(tasks))) as ex:
            for idx, rec, err in ex.map(_prep_worker, tasks, chunksize=max(1, len(tasks) // (n_workers * 8))):
                if err is not None:
                    failures.append(err)
                elif rec is not None:
                    results_by_idx[idx] = rec
        prepared_records = [results_by_idx[i] for i in sorted(results_by_idx)]
        with open(combined_sdf, "w", encoding="utf-8") as out_f:
            for rec in prepared_records:
                sdf_f = Path(rec["sdf_path"])
                if sdf_f.is_file():
                    out_f.write(sdf_f.read_text(encoding="utf-8"))
    else:
        mol_objects: List[Chem.Mol] = []
        for idx, entry in enumerate(raw_entries):
            try:
                rec, mol_h = prepare_single_ligand(
                    entry, pocket_center, pdbqt_dir, seed=seed + idx, ph=ph,
                    protonation_engine=protonation_engine, neutralize_only=neutralize_only,
                    mmff_max_iters=mmff_max_iters,
                )
            except Exception as exc:
                failures.append({"ligand_id": entry.get("id"), "error": str(exc)})
                continue
            prepared_records.append(rec)
            mol_objects.append(mol_h)
        with Chem.SDWriter(str(combined_sdf)) as writer:
            for m in mol_objects:
                writer.write(m)

    csv_path = s3_dir / "ligand_physicochemical_properties.csv"
    csv_fields = [
        "ligand_id", "name", "source_id", "role", "canonical_isomeric_smiles", "protonated_smiles",
        "mw", "clogp", "tpsa_A2", "hbd", "hba", "rot_bonds", "heavy_atoms", "formal_charge", "qed",
        "lipinski_violations", "lipinski_pass", "target_ph", "protonation_engine",
        "n_undefined_stereocenters", "n_undefined_double_bonds", "coordinate_source",
        "forcefield", "mmff94s_converged", "mmff94s_return_code", "mmff94s_energy_kcal_mol",
        "has_covalent_warhead", "experimental_potency",
    ]
    with open(csv_path, "w", newline="", encoding="utf-8") as fc:
        w = csv.DictWriter(fc, fieldnames=csv_fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(prepared_records)

    actives = [r for r in prepared_records if r["role"] == "ACTIVE"]
    decoys = [r for r in prepared_records if r["role"] == "DECOY"]
    undefined_stereo = [r for r in prepared_records if not r["stereo_fully_defined"]]
    engines: Dict[str, int] = {}
    for r in prepared_records:
        engines[r["protonation_engine"]] = engines.get(r["protonation_engine"], 0) + 1

    warnings_list: List[str] = list(load_log)
    if undefined_stereo and not enumerate_stereoisomers:
        warnings_list.append(
            f"{len(undefined_stereo)}/{len(prepared_records)} ligands have undefined stereocenters or E/Z bonds; "
            f"a single arbitrary stereoisomer was embedded for each. Re-run with --enumerate-stereoisomers "
            f"or supply fully specified isomeric SMILES / 3D SDF."
        )
    if failures:
        warnings_list.append(f"{len(failures)} ligand(s) failed preparation (see 'failures').")
    for msg in warnings_list:
        print(f"[Stage3 WARNING] {pdb_id.upper()}: {msg}", file=sys.stderr)

    manifest = {
        "stage": 3,
        "version": STAGE3_VERSION,
        "status": "COMPLETED" if prepared_records else "FAILED_NO_LIGANDS",
        "pdb_id": pdb_id.upper(),
        "target_ph": float(ph),
        "protonation_engine_requested": "neutralize_only" if neutralize_only else protonation_engine,
        "protonation_engines_available": available_protonation_engines(),
        "protonation_engine_counts": engines,
        "enumerate_stereoisomers": bool(enumerate_stereoisomers),
        "total_ligands": len(prepared_records),
        "active_count": len(actives),
        "decoy_count": len(decoys),
        "undefined_stereo_ligand_count": len(undefined_stereo),
        "undefined_stereo_ligand_ids": [r["ligand_id"] for r in undefined_stereo],
        "preserved_3d_sdf_count": sum(1 for r in prepared_records if r["coordinate_source"] == "SDF_3D_preserved"),
        "mmff94s_converged_count": sum(1 for r in prepared_records if r["mmff94s_converged"]),
        "mmff94s_not_converged_count": sum(1 for r in prepared_records if not r["mmff94s_converged"]),
        "covalent_warhead_count": sum(1 for r in prepared_records if r["has_covalent_warhead"]),
        "charged_ligand_count": sum(1 for r in prepared_records if r["formal_charge"] != 0),
        "mean_mw": _mean([r["mw"] for r in prepared_records], 1),
        "mean_clogp": _mean([r["clogp"] for r in prepared_records], 2),
        "mean_tpsa_A2": _mean([r["tpsa_A2"] for r in prepared_records], 1),
        "mean_rot_bonds": _mean([r["rot_bonds"] for r in prepared_records], 1),
        "active_mean_rot_bonds": _mean([r["rot_bonds"] for r in actives], 1),
        "decoy_mean_rot_bonds": _mean([r["rot_bonds"] for r in decoys], 1),
        "mean_qed": _mean([r["qed"] for r in prepared_records], 3),
        "mean_mmff94s_energy_kcal_mol": _mean([r["mmff94s_energy_kcal_mol"] for r in prepared_records], 2),
        "warnings": warnings_list,
        "failures": failures,
        "ligands": prepared_records,
        "files": {
            "standardized_sdf": str(combined_sdf),
            "physicochemical_csv": str(csv_path),
            "pdbqt_dir": str(pdbqt_dir),
        },
    }
    (workspace_dir / "stage3_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="AnCore v2.0.0 Stage 3: Multi-Molecule 3D Ligand Library Preparation")
    parser.add_argument("--pdb-id", type=str, default=None, help="Single 4-character PDB ID (omit to run all 5 benchmark targets)")
    parser.add_argument("--run-all", action="store_true", help="Run the built-in libraries across the 5 benchmark targets")
    parser.add_argument("--include-4wkq", action="store_true", help="Also prepare the 7-compound 4WKQ library")
    parser.add_argument("--sdf", type=str, default=None, help="Combined custom .sdf (3D coordinates preserved when Δz >= 0.05 Å)")
    parser.add_argument("--smiles", type=str, default=None, help="Custom .smi file: 'SMILES ID [ACTIVE|DECOY]'")
    parser.add_argument("--actives-sdf", type=str, default=None, help="DEKOIS 2.0 / DUD-E actives .sdf (role forced to ACTIVE)")
    parser.add_argument("--decoys-sdf", type=str, default=None, help="DEKOIS 2.0 / DUD-E decoys .sdf (role forced to DECOY)")
    parser.add_argument("--out-dir", type=str, default="workspaces", help="Base workspaces directory")
    parser.add_argument("--ph", type=float, default=DEFAULT_PH, help="Target pH for ionization (default 7.4)")
    parser.add_argument("--protonation-engine", choices=["auto", "dimorphite", "obabel", "smarts"], default="auto")
    parser.add_argument("--neutralize-only", action="store_true", help="Legacy behaviour: neutral parent only, no pH ionization")
    parser.add_argument("--enumerate-stereoisomers", action="store_true", help="Enumerate undefined stereocenters (default: off)")
    parser.add_argument("--max-stereoisomers", type=int, default=8)
    parser.add_argument("--mmff-max-iters", type=int, default=1500)
    parser.add_argument("--workers", type=int, default=1, help="Parallel workers for SMILES libraries (0 = all CPU cores)")
    parser.add_argument("--seed", type=int, default=42)
    args, _ = parser.parse_known_args()

    base_out = Path(args.out_dir)
    common = dict(
        seed=args.seed, ph=args.ph, protonation_engine=args.protonation_engine,
        neutralize_only=args.neutralize_only, enumerate_stereoisomers=args.enumerate_stereoisomers,
        max_stereoisomers=args.max_stereoisomers, mmff_max_iters=args.mmff_max_iters,
        workers=args.workers,
    )

    if args.run_all or args.pdb_id is None:
        targets = list(BENCHMARK_IDS)
        if args.include_4wkq:
            targets.append("4WKQ")

        print("=" * 124)
        print(f"ANCORE v{STAGE3_VERSION} — STAGE 3 MULTI-TARGET LIGAND PREP (pH {args.ph:g} ionization + ETKDGv3/SDF-3D + MMFF94s)")
        print("=" * 124)
        print(f"{'PDB':<6} {'Cohort':<10} {'MeanMW':<8} {'cLogP':<7} {'TPSA':<8} {'QED':<7} {'Charged':<8} {'Covalent':<9} {'MMFF conv':<10} {'UndefStereo':<12} Status")
        print("-" * 124)
        suite = []
        for pid in targets:
            m = run_stage3_for_target(pid, base_out / pid, **common)
            suite.append(m)
            print(
                f"{pid:<6} {str(m['active_count']) + 'A+' + str(m['decoy_count']) + 'D':<10} {m['mean_mw']:<8.1f} "
                f"{m['mean_clogp']:<7.2f} {m['mean_tpsa_A2']:<8.1f} {m['mean_qed']:<7.3f} {m['charged_ligand_count']:<8} "
                f"{m['covalent_warhead_count']:<9} {m['mmff94s_converged_count']}/{m['total_ligands']:<8} "
                f"{m['undefined_stereo_ligand_count']:<12} {m['status']}"
            )
        print("=" * 124)
        suite_json = base_out / "stage3_suite_summary.json"
        suite_json.write_text(json.dumps(suite, indent=2), encoding="utf-8")
        print(f"Saved multi-target Stage 3 summary -> {suite_json}")
        return

    m = run_stage3_for_target(
        args.pdb_id.upper(), base_out / args.pdb_id.upper(),
        sdf_path=Path(args.sdf) if args.sdf else None,
        smiles_file=Path(args.smiles) if args.smiles else None,
        actives_sdf=Path(args.actives_sdf) if args.actives_sdf else None,
        decoys_sdf=Path(args.decoys_sdf) if args.decoys_sdf else None,
        **common,
    )
    print(json.dumps({k: v for k, v in m.items() if k != "ligands"}, indent=2))


if __name__ == "__main__":
    main()
