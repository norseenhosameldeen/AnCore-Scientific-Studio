#!/usr/bin/env python3
"""
======================================================================================
ANCORE SCIENTIFIC STUDIO v2.0.0 - STAGE 6: STRICTLY SEPARATED MD TRIAGE MODES (A / B / C)
======================================================================================
Three modes with DIFFERENT scientific claims - they are never merged or relabelled:

  Mode A  (--mode A)  Implicit-solvent (amber14 + GBn2) restrained ENERGY MINIMISATION only.
                      Timescale = 0 ps. Evidence: clash/strain relief of the docked pose.
  Mode B  (--mode B)  Mode A + restrained heating/equilibration + SHORT unbiased implicit-solvent
                      Langevin MD (tens of ps, 300 K). A POSE-STABILITY TRIAGE FILTER. It is NOT
                      production MD, is not converged, and yields no free energies.
  Mode C  (--mode C)  EXPORT ONLY. Writes reproducible explicit-solvent production-MD input
                      bundles (OpenMM + GROMACS templates, 50-100 ns) for the top-ranked ligands
                      into 06_Stage6_MD_Triage/production_export/. NO production MD is run here.
  --mode all          A + B + C.

Physics (Modes A/B) - real force field, real dynamics, nothing interpolated or imputed:
  * Protein : amber14-all.xml ; solvent: implicit/gbn2.xml (GBn2), 300 K, dt = 2 fs, HBond constraints.
  * Ligand  : GAFF-2.11 (openmmforcefields) or OpenFF-2.1.0 (SMIRNOFF), recorded per ligand.
              If parameterisation fails the ligand is flagged PARAM_FAILED and gets NO numbers.
  * All trajectory coordinates come from OpenMM `context.getState(getPositions=True)`.
  * Ligand RMSD = heavy atoms, after Kabsch alignment on receptor backbone (N, CA, C), reference =
    the docked pose. Reported for the full ligand, the pharmacophoric core (ring-system atoms) and
    the flexible tail (acyclic remainder) SEPARATELY. Time axis is in PICOSECONDS everywhere.
  * Pocket-contact retention: residue-level (heavy atoms <= 4.5 A at t0 -> still <= 5.0 A).
  * Polar-contact retention (Stage 5 HBond/SaltBridge): purely distance based,
    d_now <= max(3.85 A, d0 + 0.65 A); DECOUPLED from global RMSD.

S_relax (kcal/mol, lower = better, TRIAGE score - not a binding free energy):

  S_relax = <E_int> + lambda_R * max(0, <RMSD_core> - R_tol)
                    + lambda_P * (1 - <f_pocket>)
                    + lambda_H * (1 - <f_polar>)          (omitted when no mapped polar contacts)

  <E_int> = <E_complex - E_receptor - E_ligand>  (MM/GBn2, no SA term, no entropy; averaged over
  production frames in Mode B, single minimised frame in Mode A). Weights: lambda_R = 2.0 kcal/mol/A,
  R_tol = 1.0 A, lambda_P = 5.0 kcal/mol, lambda_H = 2.0 kcal/mol. Every component is written to
  stage6_triage_summary.csv and stage6_manifest.json. Ranking is by S_relax ONLY (no tier-first
  sorting, so tables and ranks cannot disagree); the STABLE/METASTABLE/UNSTABLE tier is a label.

Zero label leakage: `role` (ACTIVE/DECOY) is stripped from every record before any physics runs.
It is re-attached ONLY after ranking, by `posthoc_role_report()` and the `role_posthoc` CSV column.

Inputs : Stage 1 receptor, Stage 4 top-N docked poses (scoring_failed skipped), Stage 5 contacts.
Usage  : python AnCore_v2/src/stage6_md_triage.py --pdb-id 1STP --top-n 2 --mode all
         python AnCore_v2/src/stage6_md_triage.py --pdb-id 1STP --mode C --prod-ns 100
======================================================================================
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

STAGE6_VERSION = "2.0.0"
DEFAULT_OUT_DIR = "AnCore_v2/workspaces_test"
DEFAULT_BENCHMARK_SUITE = ["1IEP", "3ERT", "1UYG", "1M17", "1STP"]
STAGE6_DIRNAME = "06_Stage6_MD_Triage"

KJ_PER_KCAL = 4.184
PROTEIN_FF_FILES = ["amber14-all.xml"]
IMPLICIT_SOLVENT_FILE = "implicit/gbn2.xml"
EXPLICIT_WATER_FILE = "amber14/tip3p.xml"
BACKBONE_NAMES = ("N", "CA", "C")

# ---- S_relax definition (single source of truth; logged verbatim in the manifest) ----
S_RELAX_WEIGHTS = {"lambda_R_kcal_mol_per_A": 2.0, "R_tol_A": 1.0, "lambda_P_kcal_mol": 5.0, "lambda_H_kcal_mol": 2.0}
S_RELAX_FORMULA = (
    "S_relax[kcal/mol] = <E_int> + lambda_R*max(0, <RMSD_core> - R_tol) + lambda_P*(1 - <f_pocket>) "
    "+ lambda_H*(1 - <f_polar>); last term omitted when no Stage-5 polar contact could be mapped; "
    "<E_int> = <E_complex - E_receptor - E_ligand> (MM/GBn2, no SA, no entropy); lower = better; "
    "triage score, NOT a free energy."
)
POCKET_CONTACT_T0_A = 4.5
POCKET_CONTACT_KEEP_A = 5.0
POLAR_FLOOR_A = 3.85
POLAR_TOL_A = 0.65
TIER_RULES = ("STABLE: core_mean<=2.0 A & core_end<=2.5 A & f_pocket>=0.75 | "
              "UNSTABLE: core_mean>3.5 A or f_pocket<0.40 | else METASTABLE (label only; never used for ranking)")

MODE_DEFINITIONS: Dict[str, dict] = {
    "A": {"name": "Implicit-solvent restrained minimisation", "dynamics": False, "timescale_ps": 0.0,
          "is_production_md": False,
          "claim": "clash/strain relief and local-minimum interaction energy of the docked pose",
          "not_claimed": "stability over time, free energies, or any production-MD result"},
    "B": {"name": "Restrained equilibration + short implicit-solvent Langevin MD pose-stability triage",
          "dynamics": True, "is_production_md": False,
          "claim": "short-timescale (tens of ps) pose-retention triage filter, 300 K, GBn2 implicit solvent",
          "not_claimed": "converged sampling, residence time, binding free energy, or explicit-solvent MD"},
    "C": {"name": "Explicit-solvent production-MD input export (OpenMM + GROMACS templates)", "dynamics": False,
          "is_production_md": False, "production_md_executed_by_stage6": False,
          "claim": "reproducible, runnable input bundles for 50-100 ns production runs",
          "not_claimed": "that any production simulation has been executed or analysed by Stage 6"},
}
LABEL_KEYS = {"role", "label", "labels", "is_active", "active", "decoy", "y", "class"}
BLIND_LIGAND_KEYS = ("ligand_id", "name", "consensus_rank", "score_vina", "score_vinardo", "score_ad4", "rrf_score",
                     "top_pose_pdbqt", "docked_pose_sdf", "docked_complex_pdb")


class ParamError(RuntimeError):
    """Ligand force-field parameterisation failed (never silently replaced by fake parameters)."""


# ======================================================================================
# Generic helpers
# ======================================================================================
def _json_default(o: Any):
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    if isinstance(o, (set, frozenset)):
        return sorted(o)
    raise TypeError(type(o))


def _num(v) -> Optional[float]:
    if v in (None, ""):
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _resolve(path_str: Optional[str], fallback: Path) -> Path:
    if path_str:
        p = Path(path_str)
        if p.is_file():
            return p
    return fallback


def assert_no_labels(record: dict, where: str) -> None:
    """Hard guard: a physics/scoring record must never carry class labels."""
    bad = sorted(k for k in record if str(k).lower() in LABEL_KEYS)
    if bad:
        raise AssertionError(f"LABEL LEAKAGE in {where}: keys {bad}")


def kabsch(P: np.ndarray, Q: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Rotation R and translation t minimising |R P + t - Q| (Kabsch). P, Q: (N, 3)."""
    Pc, Qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - Pc).T @ (Q - Qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)) or 1.0
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, Qc - R @ Pc


def _rmsd(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1)))) if len(a) else float("nan")


# ======================================================================================
# Stage 1 / 4 / 5 input loading (label-blind)
# ======================================================================================
def load_inputs(pdb_id: str, ws: Path, top_n: int) -> dict:
    s1p, s4p, s5p = ws / "stage1_manifest.json", ws / "stage4_manifest.json", ws / "stage5_manifest.json"
    for p, nm in ((s1p, "Stage 1"), (s4p, "Stage 4"), (s5p, "Stage 5")):
        if not p.is_file():
            raise FileNotFoundError(f"{nm} manifest missing for {pdb_id}: {p}")
    s1 = json.loads(s1p.read_text(encoding="utf-8"))
    s4 = json.loads(s4p.read_text(encoding="utf-8"))
    s5 = json.loads(s5p.read_text(encoding="utf-8"))
    if s4.get("status") != "COMPLETED":
        raise RuntimeError(f"Stage 4 status is {s4.get('status')} for {pdb_id}; nothing to triage.")

    rec_pdb = _resolve((s1.get("files") or {}).get("minimized_receptor_pdb"),
                       ws / "01_Stage1_Target_and_Pocket" / "receptor_prepared_pH74_minimized.pdb")
    if not rec_pdb.is_file():
        raise FileNotFoundError(f"Stage 1 minimised receptor missing: {rec_pdb}")

    failed_ids = set((s4.get("counts") or {}).get("failed_ligand_ids") or [])
    s4dir = ws / "04_Stage4_Consensus_Docking"
    blind: List[dict] = []
    role_map: Dict[str, str] = {}          # ONLY consumed by posthoc_role_report()/CSV column
    skipped_failed: List[str] = sorted(failed_ids)
    for r in s4.get("ranked_ligands") or []:
        lid = r["ligand_id"]
        role_map[lid] = str(r.get("role", "UNKNOWN"))
        failed = r.get("scoring_failed")
        if isinstance(failed, str):
            failed = failed.strip().lower() == "true"
        if failed or lid in failed_ids:
            if lid not in skipped_failed:
                skipped_failed.append(lid)
            continue
        rec = {k: r.get(k) for k in BLIND_LIGAND_KEYS}          # whitelist => `role` cannot pass
        rec["top_pose_pdbqt"] = str(_resolve(rec.get("top_pose_pdbqt"), s4dir / "docked_poses_pdbqt" / f"{lid}_top_pose.pdbqt"))
        rec["docked_pose_sdf"] = str(_resolve(rec.get("docked_pose_sdf"), s4dir / "docked_poses_sdf" / f"{lid}_docked.sdf"))
        rec["docked_complex_pdb"] = str(_resolve(rec.get("docked_complex_pdb"), s4dir / "docked_complexes_pdb" / f"{lid}_complex.pdb"))
        try:
            rec["consensus_rank"] = int(float(rec.get("consensus_rank")))
        except (TypeError, ValueError):
            rec["consensus_rank"] = 10 ** 9
        assert_no_labels(rec, "load_inputs/blind ligand record")
        blind.append(rec)
    blind.sort(key=lambda r: (r["consensus_rank"], r["ligand_id"]))
    n_scored_available = len(blind)
    if top_n and top_n > 0:
        blind = blind[:top_n]

    # Stage 5 contacts: whitelist columns (drops `role`)
    contacts_csv = _resolve((s5.get("files") or {}).get("interaction_contacts_csv"),
                            ws / "05_Stage5_Interaction_Fingerprints" / "interaction_contacts.csv")
    contacts: Dict[str, List[dict]] = {}
    if contacts_csv.is_file():
        with open(contacts_csv, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                c = {k: row.get(k) for k in ("ligand_id", "interaction_type", "receptor_residue",
                                             "receptor_atom", "ligand_atom", "distance_A")}
                contacts.setdefault(c["ligand_id"], []).append(c)
    return {"pdb_id": pdb_id, "ws": ws, "s1": s1, "s4": s4, "s5": s5, "receptor_pdb": rec_pdb, "ligands": blind,
            "n_scored_available": n_scored_available, "skipped_scoring_failed": skipped_failed,
            "role_map": role_map, "contacts": contacts, "contacts_csv": contacts_csv}


def parse_pdbqt_heavy_names(pdbqt: Path) -> List[str]:
    """Heavy-atom names in file order (same order Stage 4 used to place the SDF coordinates)."""
    names: List[str] = []
    if not pdbqt.is_file():
        return names
    for line in pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        ad = line[76:79].strip().upper() if len(line) >= 77 else ""
        if ad in ("H", "D", "HD"):
            continue
        names.append(line[12:16].strip())
    return names


# ======================================================================================
# Receptor / ligand preparation
# ======================================================================================
_HIS_CYS_MAP = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS", "HIS": "HIS",
                "CYX": "CYS", "CYM": "CYS", "ASH": "ASP", "GLH": "GLU", "LYN": "LYS"}


def prepare_receptor(rec_pdb: Path, work_dir: Path, ph: float = 7.4) -> dict:
    """Heavy atoms from Stage 1 are preserved; HETATM dropped; H rebuilt by OpenMM Modeller at pH."""
    from openmm import app
    from pdbfixer import PDBFixer

    work_dir.mkdir(parents=True, exist_ok=True)
    clean = work_dir / "_receptor_heavy_clean.pdb"
    n_het = n_h = 0
    out: List[str] = []
    for line in rec_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("HETATM"):
            n_het += 1
            continue
        if line.startswith("ATOM  "):
            el = line[76:78].strip().upper() if len(line) >= 78 else ""
            nm = line[12:16].strip()
            if el == "H" or (not el and nm[:1] == "H") or (el == "" and nm[:1].isdigit() and nm[1:2] == "H"):
                n_h += 1
                continue
            rn = line[17:20].strip().upper()
            if rn in _HIS_CYS_MAP:
                line = line[:17] + f"{_HIS_CYS_MAP[rn]:>3s}" + line[20:]
            out.append(line)
        elif line.startswith(("TER", "END")):
            out.append(line)
    clean.write_text("\n".join(out) + "\nEND\n", encoding="utf-8")

    fixer = PDBFixer(filename=str(clean))
    fixer.findMissingResidues()
    fixer.missingResidues = {}                       # never invent loops
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    n_missing = sum(len(v) for v in fixer.missingAtoms.values())
    fixer.addMissingAtoms()
    modeller = app.Modeller(fixer.topology, fixer.positions)
    ff = app.ForceField(*PROTEIN_FF_FILES, IMPLICIT_SOLVENT_FILE)
    modeller.addHydrogens(ff, pH=ph)
    return {"topology": modeller.topology, "positions": modeller.positions,
            "info": {"source_pdb": str(rec_pdb), "hetatm_records_dropped": n_het, "stage1_hydrogens_dropped": n_h,
                     "missing_heavy_atoms_added": n_missing, "hydrogens_rebuilt_by": f"openmm.Modeller.addHydrogens(pH={ph})",
                     "n_atoms": modeller.topology.getNumAtoms(), "n_residues": modeller.topology.getNumResidues(),
                     "note": "Stage-1 metals/waters (HETATM) are not carried into Stage 6 MD; counts logged above."}}


def _load_stage3_template(sdf: Path):
    """Find Stage 3 pH 7.4 ligand template (SDF or SMILES) to restore exact bond orders & formal charges."""
    from rdkit import Chem

    lid = sdf.stem[:-7] if sdf.stem.endswith("_docked") else sdf.stem
    ws = sdf.parents[2] if len(sdf.parents) >= 3 else sdf.parent
    s3_dir = ws / "03_Stage3_Ligand_Prep"
    if s3_dir.is_dir():
        for cand in (s3_dir / "ligands_sdf" / f"{lid}.sdf", s3_dir / "sdf" / f"{lid}.sdf", s3_dir / f"{lid}.sdf"):
            if cand.is_file():
                m = Chem.SDMolSupplier(str(cand), removeHs=True, sanitize=True)[0]
                if m is not None:
                    return m
    s3_manifest = ws / "stage3_manifest.json"
    if s3_manifest.is_file():
        data = json.loads(s3_manifest.read_text(encoding="utf-8"))
        for rec in (data.get("ligands") or data.get("prepared_ligands") or []):
            if isinstance(rec, dict) and rec.get("ligand_id") == lid:
                for key in ("smiles_ph74", "protonated_smiles", "standardized_smiles", "smiles"):
                    smi = rec.get(key)
                    if smi:
                        m = Chem.MolFromSmiles(smi)
                        if m is not None:
                            return m
    return None


def load_ligand_mol(sdf: Path):
    """Stage 4 docked pose -> clean pH 7.4 RDKit mol with full 3D hydrogens and zero radicals."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    if not sdf.is_file():
        raise FileNotFoundError(f"docked pose SDF missing: {sdf}")
    mol = Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=False)[0]
    if mol is None:
        raise ValueError(f"RDKit could not parse {sdf}")
    mol = Chem.RemoveHs(mol, sanitize=False)
    for a in mol.GetAtoms():
        a.SetNoImplicit(False)
        a.SetNumRadicalElectrons(0)
        a.SetNumExplicitHs(0)
    Chem.SanitizeMol(mol)
    tmpl = _load_stage3_template(sdf)
    if tmpl is not None and tmpl.GetNumHeavyAtoms() == mol.GetNumHeavyAtoms():
        try:
            mol = AllChem.AssignBondOrdersFromTemplate(tmpl, mol)
        except Exception:
            pass
    mol = Chem.AddHs(mol, addCoords=True)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol


def parameterize_ligand(mol_h, ff_files: Sequence[str], ligand_ff: str, charge_method: str,
                        charge_fallback: str) -> Tuple[Any, Any, dict]:
    """
    Returns (ForceField with ligand template generator registered, openff Molecule, info).
    Raises ParamError - NEVER fabricates parameters or charges silently.
    """
    from openmm import app
    info: dict = {"ligand_ff_requested": ligand_ff, "charge_method_requested": charge_method,
                  "charge_fallback_policy": charge_fallback, "attempts": [], "fallback_used": False}
    try:
        from openff.toolkit import Molecule
        from openmmforcefields.generators import GAFFTemplateGenerator, SMIRNOFFTemplateGenerator
    except Exception as exc:  # noqa: BLE001
        raise ParamError("openmmforcefields/openff-toolkit not importable "
                         f"({type(exc).__name__}: {exc}). Install: conda install -c conda-forge "
                         "openmmforcefields openff-toolkit ambertools") from exc

    off_mol = Molecule.from_rdkit(mol_h, allow_undefined_stereo=True, hydrogens_are_explicit=True)
    info["net_charge"] = int(off_mol.total_charge.m) if hasattr(off_mol.total_charge, "m") else int(off_mol.total_charge)

    methods = [charge_method] + (["gasteiger"] if charge_fallback == "gasteiger" and charge_method != "gasteiger" else [])
    used = None
    for m in methods:
        try:
            off_mol.assign_partial_charges(m)
            used = m
            break
        except Exception as exc:  # noqa: BLE001
            info["attempts"].append({"step": f"charges:{m}", "error": f"{type(exc).__name__}: {str(exc)[:200]}"})
    if used is None:
        raise ParamError("partial-charge assignment failed (" + "; ".join(a["error"] for a in info["attempts"]) + ")")
    info["charge_method_used"] = used
    info["fallback_used"] = used != charge_method

    order = {"gaff2": ["gaff"], "openff": ["smirnoff"], "auto": ["gaff", "smirnoff"]}[ligand_ff]
    lig_top = off_mol.to_topology().to_openmm()
    for kind in order:
        try:
            if kind == "gaff":
                gen, label = GAFFTemplateGenerator(molecules=off_mol, forcefield="gaff-2.11"), "GAFF-2.11"
            else:
                gen, label = SMIRNOFFTemplateGenerator(molecules=off_mol, forcefield="openff-2.1.0"), "OpenFF-2.1.0 (SMIRNOFF)"
            ff = app.ForceField(*ff_files)
            ff.registerTemplateGenerator(gen.generator)
            ff.createSystem(lig_top, nonbondedMethod=app.NoCutoff)           # proves templates exist
            info.update({"ligand_ff_used": label, "param_status": "OK"})
            return ff, off_mol, info
        except Exception as exc:  # noqa: BLE001
            info["attempts"].append({"step": f"ff:{kind}", "error": f"{type(exc).__name__}: {str(exc)[:200]}"})
    raise ParamError("ligand force-field generation failed: " + "; ".join(a["error"] for a in info["attempts"]))


def _versions() -> dict:
    v: Dict[str, Any] = {}
    for mod in ("openmm", "openmmforcefields", "openff.toolkit", "rdkit", "pdbfixer"):
        try:
            m = __import__(mod, fromlist=["x"])
            v[mod] = getattr(m, "__version__", "unknown")
        except Exception:  # noqa: BLE001
            v[mod] = None
    return v


def select_platform(name: str):
    import openmm as mm
    avail = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    if name != "auto":
        if name not in avail:
            raise RuntimeError(f"Platform {name} unavailable; available: {avail}")
        return mm.Platform.getPlatformByName(name)
    for n in ("CUDA", "HIP", "OpenCL", "CPU"):
        if n in avail:
            return mm.Platform.getPlatformByName(n)
    raise RuntimeError(f"No OpenMM platform found: {avail}")


# ======================================================================================
# Frame analysis (label-free geometry)
# ======================================================================================
def _res_label_parse(lab: str) -> Optional[Tuple[str, int]]:
    try:
        chain, rest = lab.split(":", 1)
    except ValueError:
        return None
    m = re.match(r"^[A-Za-z0-9]{3}(-?\d+)[A-Za-z]?$", rest.strip())
    return (chain, int(m.group(1))) if m else None


class PoseAnalyzer:
    """Alignment on receptor backbone + RMSD (full/core/tail) + pocket and polar contact retention."""

    def __init__(self, topology, ref_pos_A: np.ndarray, n_rec: int, lig_global: List[int], core_local: List[int],
                 contacts: List[dict], lig_name_to_local: Dict[str, int]):
        self.ref = ref_pos_A.copy()
        self.n_rec = n_rec
        self.lig_idx = np.array(lig_global, dtype=int)
        self.bb_idx = np.array([a.index for a in topology.atoms() if a.index < n_rec and a.name in BACKBONE_NAMES], dtype=int)
        core = sorted(set(core_local))
        tail = [i for i in range(len(lig_global)) if i not in set(core)]
        self.core_local = np.array(core if core else list(range(len(lig_global))), dtype=int)
        self.tail_local = np.array(tail if core else [], dtype=int)
        self.core_definition = "ring-system atoms" if core else "all heavy atoms (acyclic ligand)"
        rec_heavy = [a.index for a in topology.atoms() if a.index < n_rec and a.element is not None and a.element.symbol != "H"]
        self.rec_heavy = np.array(rec_heavy, dtype=int)
        res_of = {a.index: a.residue.index for a in topology.atoms() if a.index < n_rec}
        # initial pocket residues (heavy atoms within 4.5 A of ligand heavy atoms at t0)
        d0 = np.linalg.norm(self.ref[self.rec_heavy][:, None, :] - self.ref[self.lig_idx][None, :, :], axis=-1)
        near = self.rec_heavy[np.any(d0 <= POCKET_CONTACT_T0_A, axis=1)]
        groups: Dict[int, List[int]] = {}
        for i in near:
            groups.setdefault(res_of[int(i)], []).append(int(i))
        self.res_groups = {r: np.array(v, dtype=int) for r, v in groups.items()}
        # all heavy atoms of the contacting residues (retention uses whole residue)
        full: Dict[int, List[int]] = {r: [] for r in self.res_groups}
        for a in topology.atoms():
            if a.index < n_rec and a.residue.index in full and a.element is not None and a.element.symbol != "H":
                full[a.residue.index].append(a.index)
        self.res_groups = {r: np.array(v, dtype=int) for r, v in full.items()}
        # Stage 5 polar contacts mapped onto this topology
        lookup = {(a.residue.chain.id, int(re.sub(r"\D", "", str(a.residue.id)) or 0), a.name): a.index
                  for a in topology.atoms() if a.index < n_rec}
        self.polar: List[Tuple[int, int, float]] = []
        self.n_polar_total = 0
        for c in contacts:
            if c["interaction_type"] not in ("HBond", "SaltBridge"):
                continue
            self.n_polar_total += 1
            pr = _res_label_parse(c["receptor_residue"] or "")
            d0c = _num(c["distance_A"])
            if pr is None or d0c is None:
                continue
            ri = lookup.get((pr[0], pr[1], c["receptor_atom"]))
            if ri is None:
                continue
            li = lig_name_to_local.get(c["ligand_atom"])
            if li is None:
                el_sym = re.sub(r"[^A-Za-z]", "", str(c["ligand_atom"] or "")).upper()
                lig_atoms = [a for a in topology.atoms() if a.index in set(lig_global)]
                cands = [k for k, a in enumerate(lig_atoms) if a.element and a.element.symbol.upper() == el_sym]
                if not cands:
                    cands = list(range(len(self.lig_idx)))
                dists = [abs(float(np.linalg.norm(self.ref[ri] - self.ref[self.lig_idx[k]])) - d0c) for k in cands]
                best = int(np.argmin(dists))
                if dists[best] <= 0.35:
                    li = cands[best]
            if li is not None:
                self.polar.append((ri, int(self.lig_idx[li]), d0c))

    def frame(self, pos_A: np.ndarray) -> dict:
        R, t = kabsch(pos_A[self.bb_idx], self.ref[self.bb_idx])
        lig = (R @ pos_A[self.lig_idx].T).T + t
        ref_l = self.ref[self.lig_idx]
        full = _rmsd(lig, ref_l)
        core = _rmsd(lig[self.core_local], ref_l[self.core_local])
        tail = _rmsd(lig[self.tail_local], ref_l[self.tail_local]) if len(self.tail_local) else None
        keep = [bool(np.min(np.linalg.norm(pos_A[idx][:, None, :] - pos_A[self.lig_idx][None, :, :], axis=-1))
                     <= POCKET_CONTACT_KEEP_A) for idx in self.res_groups.values()]
        f_pocket = float(np.mean(keep)) if keep else None
        f_polar = None
        if self.polar:
            ok = [float(np.linalg.norm(pos_A[r] - pos_A[l])) <= max(POLAR_FLOOR_A, d0 + POLAR_TOL_A) for r, l, d0 in self.polar]
            f_polar = float(np.mean(ok))
        return {"rmsd_full_A": full, "rmsd_core_A": core, "rmsd_tail_A": tail, "f_pocket": f_pocket, "f_polar": f_polar}


def compute_s_relax(frames: List[dict], w: Dict[str, float] = S_RELAX_WEIGHTS) -> dict:
    """Pure function of simulation outputs - takes NO labels. `frames` = list of per-frame dicts."""
    for f in frames:
        assert_no_labels(f, "compute_s_relax frame")
    def mean(key):
        v = [f[key] for f in frames if f.get(key) is not None]
        return float(np.mean(v)) if v else None
    e = [f["e_int_kcal_mol"] for f in frames]
    e_mean, e_std = float(np.mean(e)), float(np.std(e))
    core_mean, fp_mean, fh_mean = mean("rmsd_core_A"), mean("f_pocket"), mean("f_polar")
    if core_mean is None or fp_mean is None:
        raise ValueError("S_relax undefined: no core RMSD / pocket-contact data (no initial pocket contacts?)")
    t_rmsd = w["lambda_R_kcal_mol_per_A"] * max(0.0, core_mean - w["R_tol_A"])
    t_pocket = w["lambda_P_kcal_mol"] * (1.0 - fp_mean)
    t_polar = w["lambda_H_kcal_mol"] * (1.0 - fh_mean) if fh_mean is not None else 0.0
    last = frames[-1]
    core_end = last["rmsd_core_A"]
    if core_mean <= 2.0 and core_end <= 2.5 and fp_mean >= 0.75:
        tier = "STABLE"
    elif core_mean > 3.5 or fp_mean < 0.40:
        tier = "UNSTABLE"
    else:
        tier = "METASTABLE"
    return {"e_int_mean_kcal_mol": e_mean, "e_int_std_kcal_mol": e_std,
            "rmsd_full_mean_A": mean("rmsd_full_A"), "rmsd_full_end_A": last["rmsd_full_A"],
            "rmsd_core_mean_A": core_mean, "rmsd_core_end_A": core_end, "rmsd_tail_mean_A": mean("rmsd_tail_A"),
            "pocket_contact_retention": fp_mean, "polar_contact_retention": fh_mean,
            "term_rmsd_kcal_mol": t_rmsd, "term_pocket_kcal_mol": t_pocket, "term_polar_kcal_mol": t_polar,
            "s_relax_kcal_mol": e_mean + t_rmsd + t_pocket + t_polar, "stability_tier": tier}


# ======================================================================================
# Modes A / B : relaxation on one ligand
# ======================================================================================
def relax_one_ligand(pdb_id: str, lig: dict, receptor: dict, contacts: List[dict], cfg: dict, out_dir: Path) -> dict:
    """Runs Mode A (minimisation) and, if cfg['run_b'], Mode B (equilibration + short MD). No labels in `lig`."""
    import openmm as mm
    from openmm import app, unit
    from rdkit import Chem

    assert_no_labels(lig, "relax_one_ligand")
    lid = lig["ligand_id"]
    mol_h = load_ligand_mol(Path(lig["docked_pose_sdf"]))
    ff, off_mol, pinfo = parameterize_ligand(mol_h, PROTEIN_FF_FILES + [IMPLICIT_SOLVENT_FILE], cfg["ligand_ff"],
                                             cfg["charge_method"], cfg["charge_fallback"])
    lig_top = off_mol.to_topology().to_openmm()
    lig_xyz_A = np.array(mol_h.GetConformer().GetPositions(), dtype=float)
    n_lig = mol_h.GetNumAtoms()
    modeller = app.Modeller(receptor["topology"], receptor["positions"])
    n_rec = modeller.topology.getNumAtoms()
    modeller.add(lig_top, unit.Quantity(lig_xyz_A * 0.1, unit.nanometer))
    top = modeller.topology
    for res in list(top.residues())[-1:]:
        res.name = "LIG"
    pos_nm = np.array(modeller.positions.value_in_unit(unit.nanometer))

    heavy_local = [a.GetIdx() for a in mol_h.GetAtoms() if a.GetAtomicNum() > 1]
    ring_atoms = {i for ring in mol_h.GetRingInfo().AtomRings() for i in ring}
    core_local = [k for k, i in enumerate(heavy_local) if i in ring_atoms]
    names = parse_pdbqt_heavy_names(Path(lig["top_pose_pdbqt"]))
    name_map: Dict[str, int] = {}
    if len(names) == len(heavy_local):
        dup = {n for n in names if names.count(n) > 1}
        name_map = {n: k for k, n in enumerate(names) if n not in dup}
    lig_global = [n_rec + i for i in heavy_local]
    analyzer = PoseAnalyzer(top, pos_nm * 10.0, n_rec, lig_global, core_local, contacts, name_map)
    if not analyzer.res_groups:
        raise RuntimeError("NO_INITIAL_CONTACTS: docked ligand has no receptor residue within 4.5 A")

    # ---- systems (implicit GBn2). Energy decomposition on unrestrained systems ----
    kw = dict(nonbondedMethod=app.NoCutoff, constraints=app.HBonds, soluteDielectric=1.0, solventDielectric=78.5)
    system = ff.createSystem(top, **kw)
    sys_rec = ff.createSystem(receptor["topology"], **kw)
    sys_lig = ff.createSystem(lig_top, **kw)

    k_bb = 5.0 * KJ_PER_KCAL * 100.0                  # 5 kcal/mol/A^2 in kJ/mol/nm^2
    f_bb = mm.CustomExternalForce("0.5*kb*((x-xr)^2+(y-yr)^2+(z-zr)^2)")
    for nm in ("kb", "xr", "yr", "zr"):
        f_bb.addPerParticleParameter(nm)
    for i in analyzer.bb_idx:
        f_bb.addParticle(int(i), [k_bb, *pos_nm[i]])
    f_lg = mm.CustomExternalForce("0.5*k_lig*((x-xl)^2+(y-yl)^2+(z-zl)^2)")
    f_lg.addGlobalParameter("k_lig", 0.0)
    for nm in ("xl", "yl", "zl"):
        f_lg.addPerParticleParameter(nm)
    for i in lig_global:
        f_lg.addParticle(int(i), list(pos_nm[i]))
    f_bb.setForceGroup(1)
    f_lg.setForceGroup(1)
    system.addForce(f_bb)
    system.addForce(f_lg)

    dt_ps, T = cfg["dt_fs"] / 1000.0, cfg["temperature_K"]
    integ = mm.LangevinMiddleIntegrator(T * unit.kelvin, 1.0 / unit.picosecond, dt_ps * unit.picosecond)
    integ.setRandomNumberSeed(int(cfg["seed"]))
    integ.setConstraintTolerance(1e-6)
    platform = select_platform(cfg["platform"])
    sim = app.Simulation(top, system, integ, platform)
    sim.context.setPositions(pos_nm)
    cpu = mm.Platform.getPlatformByName("CPU")
    ctx_r = mm.Context(sys_rec, mm.VerletIntegrator(0.001), cpu)
    ctx_l = mm.Context(sys_lig, mm.VerletIntegrator(0.001), cpu)

    def snapshot(time_ps: float, phase: str) -> dict:
        st = sim.context.getState(getPositions=True, getEnergy=True, groups={0})
        p = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        e_c = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        ctx_r.setPositions(p[:n_rec])
        ctx_l.setPositions(p[n_rec:])
        e_r = ctx_r.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        e_l = ctx_l.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        e_int = (e_c - e_r - e_l) / KJ_PER_KCAL
        if not math.isfinite(e_int):
            raise RuntimeError("non-finite interaction energy (simulation blew up)")
        fr = analyzer.frame(np.asarray(p) * 10.0)
        fr.update({"phase": phase, "time_ps": time_ps, "e_int_kcal_mol": e_int})
        return fr

    result: dict = {"ligand_id": lid, "param": pinfo, "platform": platform.getName(), "n_ligand_atoms_with_H": n_lig,
                    "core_definition": analyzer.core_definition, "n_core_atoms": len(analyzer.core_local),
                    "n_tail_atoms": len(analyzer.tail_local), "n_pocket_contact_residues": len(analyzer.res_groups),
                    "n_polar_mapped": len(analyzer.polar), "n_polar_total": analyzer.n_polar_total}
    frame0 = snapshot(0.0, "docked")                                  # RMSD = 0 by construction
    result["e_int_docked_kcal_mol"] = frame0["e_int_kcal_mol"]

    # ---- Mode A: minimisation (ligand free, receptor backbone restrained) ----
    e_pre = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    sim.minimizeEnergy(tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=cfg["min_iter"])
    e_post = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    fmin = snapshot(0.0, "minimized")
    result["A"] = {"frames": [fmin], "e_pot_before_kcal_mol": e_pre / KJ_PER_KCAL, "e_pot_after_kcal_mol": e_post / KJ_PER_KCAL,
                   "min_max_iter": cfg["min_iter"], **compute_s_relax([fmin])}
    result["A"]["stability_tier"] = None                              # single minimised frame: no stability claim

    # ---- Mode B: restrained heating/equilibration then unbiased short MD ----
    if cfg["run_b"]:
        n_eq = max(5, int(round(cfg["equil_ps"] / dt_ps)))
        sim.context.setParameter("k_lig", k_bb)                       # ligand heavy atoms restrained to docked pose
        sim.context.setVelocitiesToTemperature(60.0 * unit.kelvin, int(cfg["seed"]))
        stages = 5
        for s in range(stages):
            integ.setTemperature((60.0 + (T - 60.0) * (s + 1) / stages) * unit.kelvin)
            sim.step(n_eq // stages)
        integ.setTemperature(T * unit.kelvin)
        sim.context.setParameter("k_lig", 0.0)                        # RELEASE ligand: unbiased from here on
        n_prod = int(round(cfg["prod_ps"] / dt_ps))
        spf = max(1, int(round(cfg["report_ps"] / dt_ps)))
        frames: List[dict] = []
        done = 0
        while done + spf <= n_prod:
            sim.step(spf)
            done += spf
            frames.append(snapshot(done * dt_ps, "production"))
        if not frames:
            raise RuntimeError("prod_ps shorter than report_ps: no production frames")
        traj = out_dir / "trajectories" / f"{lid}_modeB_trajectory.csv"
        traj.parent.mkdir(parents=True, exist_ok=True)
        cols = ["time_ps", "phase", "rmsd_full_A", "rmsd_core_A", "rmsd_tail_A", "f_pocket", "f_polar", "e_int_kcal_mol"]
        with open(traj, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(cols)
            for f in [frame0, fmin] + frames:
                w.writerow(["" if f.get(c) is None else f.get(c) for c in cols])
        final_pdb = out_dir / "relaxed_complexes" / f"{lid}_modeB_final.pdb"
        final_pdb.parent.mkdir(parents=True, exist_ok=True)
        stf = sim.context.getState(getPositions=True)
        with open(final_pdb, "w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(top, stf.getPositions(), fh, keepIds=True)
        result["B"] = {"frames": frames, "equil_steps": n_eq - (n_eq % stages), "prod_steps": done, "n_frames": len(frames),
                       "trajectory_csv": str(traj), "final_complex_pdb": str(final_pdb), **compute_s_relax(frames)}
    return result


# ======================================================================================
# Mode C : explicit-solvent production-MD export
# ======================================================================================
_OPENMM_SCRIPT = r'''#!/usr/bin/env python3
"""AnCore v@@VER@@ Mode C - explicit-solvent production MD (OpenMM). Ligand: @@LIG@@ | Target: @@PDB@@
Force field: amber14-all + amber14/tip3p (water, 0.15 M NaCl) + @@LIGFF@@ ligand (parameters frozen inside system.xml).
Protocol: minimise -> NVT 100 ps (backbone + ligand restrained) -> NPT 200 ps (restraints off ligand, kept on backbone)
-> NPT production (default @@NS@@ ns, dt = 2 fs, 300 K, 1 bar). Resumable via production.chk.
Usage: python run_production_openmm.py --ns 100 [--platform CUDA]   (50-100 ns recommended)"""
import argparse, time
from pathlib import Path
import openmm as mm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
T_K, DT_PS, K_RES = @@T@@, 0.002, 2092.0   # 5 kcal/mol/A^2


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ns", type=float, default=@@NS@@)
    p.add_argument("--platform", default="auto")
    p.add_argument("--report-ps", type=float, default=10.0)
    p.add_argument("--checkpoint-ns", type=float, default=1.0)
    p.add_argument("--seed", type=int, default=@@SEED@@)
    a, _ = p.parse_known_args()
    pdb = app.PDBFile(str(HERE / "complex_solvated.pdb"))
    system = mm.XmlSerializer.deserialize((HERE / "system.xml").read_text())
    water_ions = {"HOH", "WAT", "NA", "CL", "Na+", "Cl-"}
    bb = [x.index for x in pdb.topology.atoms() if x.name in ("N", "CA", "C") and x.residue.name not in water_ions | {"LIG"}]
    lg = [x.index for x in pdb.topology.atoms() if x.residue.name == "LIG" and x.element is not None and x.element.symbol != "H"]
    f = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    f.addGlobalParameter("k", K_RES)
    for n in ("x0", "y0", "z0"):
        f.addPerParticleParameter(n)
    pos = pdb.positions
    for i in bb + lg:
        f.addParticle(i, [pos[i].x, pos[i].y, pos[i].z])
    system.addForce(f)
    names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    pname = a.platform if a.platform != "auto" else next(n for n in ("CUDA", "HIP", "OpenCL", "CPU") if n in names)
    integ = mm.LangevinMiddleIntegrator(T_K * unit.kelvin, 1.0 / unit.picosecond, DT_PS * unit.picosecond)
    integ.setRandomNumberSeed(a.seed)
    sim = app.Simulation(pdb.topology, system, integ, mm.Platform.getPlatformByName(pname))
    sim.context.setPositions(pos)
    chk, eq_state = HERE / "production.chk", HERE / "equilibrated_state.xml"
    total_steps = int(round(a.ns * 1000.0 / DT_PS))
    resume = chk.is_file() and eq_state.is_file()
    if resume:
        sim.loadCheckpoint(str(chk))
        print(f"[resume] t = {sim.context.getTime()}")
    else:
        sim.minimizeEnergy(maxIterations=5000)
        sim.context.setVelocitiesToTemperature(T_K * unit.kelvin, a.seed)
        sim.step(int(100.0 / DT_PS))                                   # NVT 100 ps, restrained
        system.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, T_K * unit.kelvin, 25))
        sim.context.reinitialize(preserveState=True)                   # switch on NPT
        sim.step(int(100.0 / DT_PS))
        sim.context.setParameter("k", 0.0)                             # release restraints for production
        sim.context.setParameter("k", K_RES * 0.0)
        sim.step(int(100.0 / DT_PS))
        sim.context.setTime(0.0)
        sim.saveState(str(eq_state))
    if not any(isinstance(system.getForce(i), mm.MonteCarloBarostat) for i in range(system.getNumForces())):
        system.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, T_K * unit.kelvin, 25))
        sim.context.reinitialize(preserveState=True)
    done = int(round(sim.context.getTime().value_in_unit(unit.picosecond) / DT_PS)) if resume else 0
    interval = max(1, int(round(a.report_ps / DT_PS)))
    sim.reporters.append(app.DCDReporter(str(HERE / "production.dcd"), interval, append=resume))
    sim.reporters.append(app.StateDataReporter(str(HERE / "production_log.csv"), interval, step=True, time=True,
                         potentialEnergy=True, temperature=True, volume=True, density=True, speed=True,
                         remainingTime=True, totalSteps=total_steps, append=resume))
    sim.reporters.append(app.CheckpointReporter(str(chk), max(1, int(round(a.checkpoint_ns * 1000.0 / DT_PS)))))
    t0 = time.time()
    sim.step(max(0, total_steps - done))
    sim.saveState(str(HERE / "production_final_state.xml"))
    print(f"Done: {a.ns} ns in {(time.time() - t0) / 3600.0:.2f} h wall")


if __name__ == "__main__":
    main()
'''

_MDP_COMMON = """constraints = h-bonds
constraint-algorithm = lincs
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
DispCorr = EnerPres
pbc = xyz
"""


def _mdp_templates(ns: float, temp: float) -> Dict[str, str]:
    prod_steps = int(round(ns * 500000))                     # dt = 2 fs
    return {
        "em.mdp": "integrator = steep\nemtol = 1000.0\nemstep = 0.01\nnsteps = 50000\n" + _MDP_COMMON,
        "nvt.mdp": ("define = -DPOSRES\nintegrator = md\ndt = 0.002\nnsteps = 50000          ; 100 ps\n"
                    f"tcoupl = V-rescale\ntc-grps = Protein_LIG Water_and_ions\ntau-t = 0.1 0.1\nref-t = {temp:.0f} {temp:.0f}\n"
                    f"gen-vel = yes\ngen-temp = {temp:.0f}\npcoupl = no\nnstxout-compressed = 5000\n" + _MDP_COMMON),
        "npt.mdp": ("define = -DPOSRES\nintegrator = md\ndt = 0.002\nnsteps = 100000         ; 200 ps\n"
                    f"tcoupl = V-rescale\ntc-grps = Protein_LIG Water_and_ions\ntau-t = 0.1 0.1\nref-t = {temp:.0f} {temp:.0f}\n"
                    "pcoupl = C-rescale\npcoupltype = isotropic\ntau-p = 2.0\nref-p = 1.0\ncompressibility = 4.5e-5\n"
                    "continuation = yes\nnstxout-compressed = 5000\n" + _MDP_COMMON),
        "md_production.mdp": (f"; {ns:g} ns production, dt = 2 fs -> nsteps = {prod_steps}\nintegrator = md\ndt = 0.002\n"
                              f"nsteps = {prod_steps}\ntcoupl = V-rescale\ntc-grps = Protein_LIG Water_and_ions\ntau-t = 0.1 0.1\n"
                              f"ref-t = {temp:.0f} {temp:.0f}\npcoupl = C-rescale\npcoupltype = isotropic\ntau-p = 2.0\nref-p = 1.0\n"
                              "compressibility = 4.5e-5\ncontinuation = yes\nnstxout-compressed = 5000      ; 10 ps\n"
                              "nstenergy = 5000\nnstlog = 5000\n" + _MDP_COMMON),
    }


_GROMACS_SH = """#!/usr/bin/env bash
# AnCore v{ver} Mode C - GROMACS TEMPLATE for {lig} ({pdb}).  NOT auto-runnable: GROMACS needs a topology.
# Stage 6 deliberately does NOT fabricate a GAFF .itp (v1.2 wrote a hand-typed one). Generate it from ligand.sdf:
#   acpype -i ligand.sdf -c bcc -a gaff2 -o gmx        (or openff-interchange -> GROMACS export)
# then build topol.top (protein ff + ligand .itp + tip3p water + 0.15 M NaCl) around complex_start.pdb.
set -euo pipefail
[ -f topol.top ] && [ -f complex_gmx.gro ] || {{ echo "Provide topol.top + complex_gmx.gro first (see header)"; exit 2; }}
gmx grompp -f em.mdp -c complex_gmx.gro -p topol.top -o em.tpr && gmx mdrun -deffnm em
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr && gmx mdrun -deffnm nvt
gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr && gmx mdrun -deffnm npt
gmx grompp -f md_production.mdp -c npt.gro -t npt.cpt -p topol.top -o md_{ns:g}ns.tpr && gmx mdrun -deffnm md_{ns:g}ns -cpt 15
"""


def export_mode_c_bundle(pdb_id: str, lig: dict, receptor: dict, cfg: dict, exp_dir: Path) -> dict:
    """Writes a reproducible explicit-solvent bundle. Does NOT run MD."""
    from openmm import app, unit
    import openmm as mm

    assert_no_labels(lig, "export_mode_c_bundle")
    lid = lig["ligand_id"]
    exp_dir.mkdir(parents=True, exist_ok=True)
    mol_h = load_ligand_mol(Path(lig["docked_pose_sdf"]))
    ff_files = PROTEIN_FF_FILES + [EXPLICIT_WATER_FILE]
    ff, off_mol, pinfo = parameterize_ligand(mol_h, ff_files, cfg["ligand_ff"], cfg["charge_method"], cfg["charge_fallback"])
    lig_top = off_mol.to_topology().to_openmm()
    xyz = np.array(mol_h.GetConformer().GetPositions(), dtype=float) * 0.1
    modeller = app.Modeller(receptor["topology"], receptor["positions"])
    modeller.add(lig_top, unit.Quantity(xyz, unit.nanometer))
    list(modeller.topology.residues())[-1].name = "LIG"
    n_before = modeller.topology.getNumAtoms()
    modeller.addSolvent(ff, model="tip3p", padding=1.0 * unit.nanometer, ionicStrength=0.15 * unit.molar,
                        neutralize=True, positiveIon="Na+", negativeIon="Cl-")
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
                             constraints=app.HBonds, rigidWater=True, removeCMMotion=True, ewaldErrorTolerance=0.0005)
    (exp_dir / "system.xml").write_text(mm.XmlSerializer.serialize(system), encoding="utf-8")
    with open(exp_dir / "complex_solvated.pdb", "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, fh, keepIds=True)
    from rdkit import Chem
    with Chem.SDWriter(str(exp_dir / "ligand.sdf")) as w:
        w.write(mol_h)
    shutil.copyfile(lig["docked_complex_pdb"], exp_dir / "complex_start_docked.pdb") if Path(lig["docked_complex_pdb"]).is_file() else None
    script = (_OPENMM_SCRIPT.replace("@@VER@@", STAGE6_VERSION).replace("@@LIG@@", lid).replace("@@PDB@@", pdb_id)
              .replace("@@LIGFF@@", pinfo["ligand_ff_used"]).replace("@@NS@@", f"{cfg['prod_ns']:g}")
              .replace("@@T@@", f"{cfg['temperature_K']:g}").replace("@@SEED@@", str(int(cfg["seed"]))))
    (exp_dir / "run_production_openmm.py").write_text(script, encoding="utf-8")
    gdir = exp_dir / "gromacs_templates"
    gdir.mkdir(exist_ok=True)
    for fn, txt in _mdp_templates(cfg["prod_ns"], cfg["temperature_K"]).items():
        (gdir / fn).write_text(txt, encoding="utf-8")
    (gdir / "run_production_gromacs.sh").write_text(
        _GROMACS_SH.format(ver=STAGE6_VERSION, lig=lid, pdb=pdb_id, ns=cfg["prod_ns"]), encoding="utf-8")
    nsteps = int(round(cfg["prod_ns"] * 500000))
    info = {"ligand_id": lid, "status": "EXPORTED", "production_md_executed": False, "param": pinfo,
            "force_field": {"protein": "amber14-all.xml", "water": "amber14/tip3p.xml (TIP3P)", "ions": "Na+/Cl- 0.15 M, neutralised",
                            "ligand": pinfo["ligand_ff_used"], "charges": pinfo["charge_method_used"]},
            "box": "padding 1.0 nm (Modeller.addSolvent)", "nonbonded": "PME, 1.0 nm cutoff, HBond constraints, rigid water",
            "ensemble": f"NPT {cfg['temperature_K']:g} K / 1 bar (MonteCarloBarostat, 25 steps)", "timestep_fs": 2.0,
            "production_ns": cfg["prod_ns"], "production_steps": nsteps,
            "n_atoms_solute": n_before, "n_atoms_total": modeller.topology.getNumAtoms(),
            "files": sorted(str(p.relative_to(exp_dir)) for p in exp_dir.rglob("*") if p.is_file()),
            "gromacs": "TEMPLATE_ONLY: .mdp + driver script written; topology/ligand .itp must be generated "
                       "(acpype / openff-interchange). No fabricated GAFF .itp is written.",
            "parameterization_clarity": "Mode B used amber14 + implicit GBn2 (no water atoms); Mode C uses amber14 + explicit TIP3P (PME). "
                                        "Mode B numbers are NOT Mode C results."}
    (exp_dir / "production_bundle_manifest.json").write_text(json.dumps(info, indent=2, default=_json_default), encoding="utf-8")
    info["files"] = sorted(str(p.relative_to(exp_dir)) for p in exp_dir.rglob("*") if p.is_file())
    return info


# ======================================================================================
# Post-hoc reporting (ONLY place `role` is consumed) + summary writing
# ======================================================================================
def posthoc_role_report(ranked_rows: List[dict], role_map: Dict[str, str]) -> dict:
    """Runs strictly AFTER ranking. Labels never feed back into any value above."""
    roles = [(r["ligand_id"], role_map.get(r["ligand_id"], "UNKNOWN"), r["s_relax_kcal_mol"]) for r in ranked_rows]
    act = [s for _, ro, s in roles if ro == "ACTIVE"]
    dec = [s for _, ro, s in roles if ro != "ACTIVE"]
    auc = None
    if act and dec:       # P(S_relax(active) < S_relax(decoy)); ties count 0.5
        auc = float(np.mean([1.0 if a < d else 0.5 if a == d else 0.0 for a in act for d in dec]))
    return {"posthoc_only": True, "n_ranked": len(roles), "n_active": len(act), "n_decoy": len(dec),
            "roles_in_rank_order": [{"rank": i + 1, "ligand_id": l, "role": ro} for i, (l, ro, _) in enumerate(roles)],
            "auc_s_relax_actives_better": auc,
            "auc_note": None if auc is not None else "not computable (need >=1 active and >=1 decoy among ranked ligands)"}


SUMMARY_FIELDS = [
    "pdb_id", "mode", "rank_s_relax", "ligand_id", "name", "status", "error", "stage4_consensus_rank", "score_vina",
    "score_vinardo", "score_ad4", "forcefield_protein", "ligand_ff_used", "charge_method_used", "net_charge",
    "solvent_model", "temperature_K", "timestep_fs", "min_max_iter", "equil_ps", "equil_steps", "prod_ps", "prod_steps",
    "n_frames", "md_total_ps", "platform", "seed", "e_int_docked_kcal_mol", "e_int_mean_kcal_mol", "e_int_std_kcal_mol",
    "rmsd_full_mean_A", "rmsd_full_end_A", "rmsd_core_mean_A", "rmsd_core_end_A", "rmsd_tail_mean_A", "n_core_atoms",
    "n_tail_atoms", "pocket_contact_retention", "n_pocket_contact_residues", "polar_contact_retention",
    "n_polar_contacts_mapped", "n_polar_contacts_total", "lambda_R_kcal_mol_per_A", "R_tol_A", "lambda_P_kcal_mol",
    "lambda_H_kcal_mol", "term_rmsd_kcal_mol", "term_pocket_kcal_mol", "term_polar_kcal_mol", "s_relax_kcal_mol",
    "s_relax_formula", "stability_tier", "trajectory_csv", "final_complex_pdb", "role_posthoc"]


def _fmt(v):
    if v is None:
        return ""
    return repr(float(v)) if isinstance(v, (float, np.floating)) else v


def _row_for(pdb_id: str, mode: str, lig: dict, res: Optional[dict], err: Optional[Tuple[str, str]], cfg: dict) -> dict:
    row = {k: "" for k in SUMMARY_FIELDS}
    row.update({"pdb_id": pdb_id, "mode": mode, "ligand_id": lig["ligand_id"], "name": lig.get("name"),
                "stage4_consensus_rank": lig["consensus_rank"], "score_vina": lig.get("score_vina"),
                "score_vinardo": lig.get("score_vinardo"), "score_ad4": lig.get("score_ad4"),
                "forcefield_protein": "amber14-all.xml", "solvent_model": "implicit GBn2 (implicit/gbn2.xml, eps_solv=78.5)",
                "temperature_K": cfg["temperature_K"], "timestep_fs": cfg["dt_fs"], "seed": cfg["seed"]})
    if err or res is None:
        row.update({"status": err[0] if err else "NOT_RUN", "error": err[1] if err else ""})
        return row
    blk = res[mode]
    p = res["param"]
    dt_ps = cfg["dt_fs"] / 1000.0
    row.update({"status": "OK", "ligand_ff_used": p.get("ligand_ff_used"), "charge_method_used": p.get("charge_method_used"),
                "net_charge": p.get("net_charge"), "platform": res["platform"], "min_max_iter": cfg["min_iter"],
                "e_int_docked_kcal_mol": res["e_int_docked_kcal_mol"], "n_core_atoms": res["n_core_atoms"],
                "n_tail_atoms": res["n_tail_atoms"], "n_pocket_contact_residues": res["n_pocket_contact_residues"],
                "n_polar_contacts_mapped": res["n_polar_mapped"], "n_polar_contacts_total": res["n_polar_total"],
                "lambda_R_kcal_mol_per_A": S_RELAX_WEIGHTS["lambda_R_kcal_mol_per_A"], "R_tol_A": S_RELAX_WEIGHTS["R_tol_A"],
                "lambda_P_kcal_mol": S_RELAX_WEIGHTS["lambda_P_kcal_mol"], "lambda_H_kcal_mol": S_RELAX_WEIGHTS["lambda_H_kcal_mol"],
                "s_relax_formula": S_RELAX_FORMULA})
    for k in ("e_int_mean_kcal_mol", "e_int_std_kcal_mol", "rmsd_full_mean_A", "rmsd_full_end_A", "rmsd_core_mean_A",
              "rmsd_core_end_A", "rmsd_tail_mean_A", "pocket_contact_retention", "polar_contact_retention",
              "term_rmsd_kcal_mol", "term_pocket_kcal_mol", "term_polar_kcal_mol", "s_relax_kcal_mol", "stability_tier"):
        row[k] = blk.get(k)
    if mode == "A":
        row.update({"md_total_ps": 0.0, "n_frames": 1})
    else:
        row.update({"equil_ps": cfg["equil_ps"], "equil_steps": blk["equil_steps"], "prod_ps": cfg["prod_ps"],
                    "prod_steps": blk["prod_steps"], "n_frames": blk["n_frames"],
                    "md_total_ps": (blk["equil_steps"] + blk["prod_steps"]) * dt_ps,
                    "trajectory_csv": blk["trajectory_csv"], "final_complex_pdb": blk["final_complex_pdb"]})
    return row


def _rank(rows: List[dict]) -> List[dict]:
    ok = [r for r in rows if r["status"] == "OK" and r["s_relax_kcal_mol"] not in ("", None)]
    ok.sort(key=lambda r: (float(r["s_relax_kcal_mol"]), r["ligand_id"]))
    for i, r in enumerate(ok, 1):
        r["rank_s_relax"] = i
    return ok


# ======================================================================================
# Target runner
# ======================================================================================
def run_stage6_for_target(pdb_id: str, workspace_dir: Path, mode: str = "B", top_n: int = 3, **kw) -> dict:
    pdb_id = pdb_id.upper().strip()
    ws = Path(workspace_dir).resolve()
    cfg = {"ligand_ff": kw.get("ligand_ff", "auto"), "charge_method": kw.get("charge_method", "am1bcc"),
           "charge_fallback": kw.get("charge_fallback", "none"), "temperature_K": float(kw.get("temperature_K", 300.0)),
           "dt_fs": 2.0, "min_iter": int(kw.get("min_iter", 2000)), "equil_ps": float(kw.get("equil_ps", 10.0)),
           "prod_ps": float(kw.get("prod_ps", 50.0)), "report_ps": float(kw.get("report_ps", 2.5)),
           "prod_ns": float(kw.get("prod_ns", 100.0)), "seed": int(kw.get("seed", 42)),
           "platform": kw.get("platform", "auto"), "run_b": mode in ("B", "all")}
    dry = bool(kw.get("dry_run", False))
    run_a, run_b, run_c = mode in ("A", "all"), mode in ("B", "all"), mode in ("C", "all")
    t0 = time.time()
    inp = load_inputs(pdb_id, ws, top_n)
    out = ws / STAGE6_DIRNAME
    summary_csv = out / "stage6_triage_summary.csv"
    plan = {"pdb_id": pdb_id, "mode": mode, "ligands": [l["ligand_id"] for l in inp["ligands"]],
            "skipped_scoring_failed": inp["skipped_scoring_failed"], "receptor": str(inp["receptor_pdb"]),
            "stage5_contact_rows": {k: len(v) for k, v in inp["contacts"].items()}, "cfg": cfg, "versions": _versions()}
    if dry:
        return {"dry_run": True, **plan}
    out.mkdir(parents=True, exist_ok=True)

    # ---------------- Modes A / B (labels already stripped from inp['ligands']) ----------------
    rows_A: List[dict] = []
    rows_B: List[dict] = []
    receptor_info: dict = {}
    per_ligand: Dict[str, dict] = {}
    if run_a or run_b:
        receptor = prepare_receptor(inp["receptor_pdb"], out / "_work")
        receptor_info = receptor["info"]
        for lig in inp["ligands"]:
            lid = lig["ligand_id"]
            res, err = None, None
            try:
                res = relax_one_ligand(pdb_id, lig, receptor, inp["contacts"].get(lid, []), cfg, out)
            except ParamError as exc:
                err = ("PARAM_FAILED", str(exc))
            except FileNotFoundError as exc:
                err = ("MISSING_POSE", str(exc))
            except Exception as exc:  # noqa: BLE001
                err = ("MD_FAILED" if "NO_INITIAL" not in str(exc) else "NO_INITIAL_CONTACTS", f"{type(exc).__name__}: {exc}")
            per_ligand[lid] = {"status": "OK" if err is None else err[0], "error": None if err is None else err[1],
                               "param": None if res is None else res["param"]}
            if run_a:
                rows_A.append(_row_for(pdb_id, "A", lig, res, err, cfg))
            if run_b:
                rows_B.append(_row_for(pdb_id, "B", lig, res, err, cfg) if (res is None or "B" in res)
                              else _row_for(pdb_id, "B", lig, None, ("MD_FAILED", "no Mode B block"), cfg))
    ranked_A, ranked_B = _rank(rows_A), _rank(rows_B)

    # ---------------- Mode C export (top-ranked) ----------------
    c_info: List[dict] = []
    c_source = None
    if run_c:
        if ranked_B:
            order, c_source = [r["ligand_id"] for r in ranked_B], "mode_B_S_relax_rank"
        elif ranked_A:
            order, c_source = [r["ligand_id"] for r in ranked_A], "mode_A_S_relax_rank"
        else:
            prev = []
            if summary_csv.is_file():
                with open(summary_csv, newline="", encoding="utf-8") as fh:
                    prev = [r for r in csv.DictReader(fh) if r["mode"] == "B" and r["status"] == "OK" and r["rank_s_relax"]]
            if prev:
                order, c_source = [r["ligand_id"] for r in sorted(prev, key=lambda r: int(r["rank_s_relax"]))], "previous_mode_B_summary_csv"
            else:
                order, c_source = [l["ligand_id"] for l in inp["ligands"]], "stage4_consensus_rank (no Mode A/B ranking available)"
        by_id = {l["ligand_id"]: l for l in inp["ligands"]}
        order = [i for i in order if i in by_id][: (top_n if top_n and top_n > 0 else len(order))]
        if not order:
            order = [l["ligand_id"] for l in inp["ligands"]]
        receptor_c = prepare_receptor(inp["receptor_pdb"], out / "_work")
        for lid in order:
            try:
                c_info.append(export_mode_c_bundle(pdb_id, by_id[lid], receptor_c, cfg, out / "production_export" / lid))
            except ParamError as exc:
                c_info.append({"ligand_id": lid, "status": "PARAM_FAILED", "error": str(exc), "production_md_executed": False})
            except Exception as exc:  # noqa: BLE001
                c_info.append({"ligand_id": lid, "status": "EXPORT_FAILED", "error": f"{type(exc).__name__}: {exc}",
                               "production_md_executed": False})

    # ---------------- post-hoc role attachment (after ranking) ----------------
    role_map = inp["role_map"]
    all_new = rows_A + rows_B
    for r in all_new:
        r["role_posthoc"] = role_map.get(r["ligand_id"], "UNKNOWN")
    posthoc = {m: posthoc_role_report(rk, role_map) for m, rk in (("A", ranked_A), ("B", ranked_B)) if rk}

    # merge with previous rows of modes not re-run
    kept: List[dict] = []
    if summary_csv.is_file():
        modes_now = {m for m, f in (("A", run_a), ("B", run_b)) if f}
        with open(summary_csv, newline="", encoding="utf-8") as fh:
            kept = [r for r in csv.DictReader(fh) if r["mode"] not in modes_now]
    ordered = []
    for m, rk, rows in (("A", ranked_A, rows_A), ("B", ranked_B, rows_B)):
        ordered += rk + [r for r in rows if r not in rk]
    with open(summary_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=SUMMARY_FIELDS, extrasaction="ignore")
        w.writeheader()
        for r in kept + ordered:
            w.writerow({k: _fmt(r.get(k)) for k in SUMMARY_FIELDS})

    # ---------------- manifest ----------------
    manifest_path = ws / "stage6_manifest.json"
    prior = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.is_file() else {}
    modes = dict(prior.get("modes", {}))
    base_phys = {"protein_force_field": "amber14-all.xml", "solvent_model": "implicit GBn2 (implicit/gbn2.xml), eps_solvent 78.5",
                 "temperature_K": cfg["temperature_K"], "timestep_fs": cfg["dt_fs"], "constraints": "HBonds",
                 "integrator": "LangevinMiddleIntegrator, friction 1/ps", "seed": cfg["seed"], "ligand_ff_requested": cfg["ligand_ff"],
                 "charge_method_requested": cfg["charge_method"], "charge_fallback_policy": cfg["charge_fallback"]}
    if run_a:
        modes["A"] = {**MODE_DEFINITIONS["A"], **base_phys, "min_max_iter": cfg["min_iter"],
                      "ranking": [{k: r[k] for k in ("rank_s_relax", "ligand_id", "s_relax_kcal_mol", "e_int_mean_kcal_mol",
                                                     "rmsd_core_mean_A", "pocket_contact_retention")} for r in ranked_A],
                      "failed": [{"ligand_id": r["ligand_id"], "status": r["status"], "error": r["error"]} for r in rows_A if r["status"] != "OK"]}
    if run_b:
        dt_ps = cfg["dt_fs"] / 1000.0
        modes["B"] = {**MODE_DEFINITIONS["B"], **base_phys, "min_max_iter": cfg["min_iter"], "equil_ps_requested": cfg["equil_ps"],
                      "production_ps_requested": cfg["prod_ps"], "report_interval_ps": cfg["report_ps"],
                      "equil_protocol": "5 stages 60->300 K, receptor backbone (N,CA,C) k=5 kcal/mol/A^2, ligand heavy atoms k=5 kcal/mol/A^2",
                      "production_protocol": "300 K Langevin, ligand RELEASED (k=0), receptor backbone k=5 kcal/mol/A^2, no bias",
                      "timescale_note": f"production = {cfg['prod_ps']:g} ps ({cfg['prod_ps'] / 1000.0:g} ns): triage filter, NOT production MD",
                      "time_axis_unit": "ps", "dt_ps": dt_ps,
                      "ranking": [{k: r[k] for k in ("rank_s_relax", "ligand_id", "s_relax_kcal_mol", "e_int_mean_kcal_mol",
                                                     "rmsd_full_mean_A", "rmsd_core_mean_A", "rmsd_tail_mean_A", "pocket_contact_retention",
                                                     "polar_contact_retention", "term_rmsd_kcal_mol", "term_pocket_kcal_mol",
                                                     "term_polar_kcal_mol", "stability_tier")} for r in ranked_B],
                      "failed": [{"ligand_id": r["ligand_id"], "status": r["status"], "error": r["error"]} for r in rows_B if r["status"] != "OK"]}
    if run_c:
        modes["C"] = {**MODE_DEFINITIONS["C"], "selection_source": c_source, "top_n": top_n, "production_ns": cfg["prod_ns"],
                      "timestep_fs": 2.0, "export_dir": str(out / "production_export"), "bundles": c_info,
                      "ligand_ff_requested": cfg["ligand_ff"], "production_md_executed": False}
    ligs = [{"ligand_id": l["ligand_id"], "name": l["name"], "stage4_consensus_rank": l["consensus_rank"],
             "pose_sdf": l["docked_pose_sdf"]} for l in inp["ligands"]]
    manifest = {
        "stage": 6, "version": STAGE6_VERSION, "pdb_id": pdb_id, "mode_requested": mode, "modes_run_now": [m for m, f in (("A", run_a), ("B", run_b), ("C", run_c)) if f],
        "status": "COMPLETED" if (ranked_A or ranked_B or any(c.get("status") == "EXPORTED" for c in c_info)) else "NO_SUCCESSFUL_LIGANDS",
        "mode_definitions": MODE_DEFINITIONS,
        "overclaim_guard": "Mode A/B outputs are short implicit-solvent triage; only Mode C bundles are intended for production MD, "
                           "and Stage 6 never executes them.",
        "s_relax": {"formula": S_RELAX_FORMULA, "weights": S_RELAX_WEIGHTS, "units": "kcal/mol", "lower_is_better": True,
                    "ranking_rule": "ascending S_relax, ties by ligand_id; tier is a label and never used for ordering",
                    "stability_tier_rules": TIER_RULES,
                    "rmsd_definition": "heavy-atom RMSD to docked pose after Kabsch alignment on receptor backbone N/CA/C; reported for "
                                       "full ligand, pharmacophoric core (ring-system atoms; all atoms if acyclic) and flexible tail separately",
                    "pocket_retention": f"residue-level: heavy atoms <= {POCKET_CONTACT_T0_A} A at t0, retained if <= {POCKET_CONTACT_KEEP_A} A",
                    "polar_retention": f"Stage-5 HBond/SaltBridge, d_now <= max({POLAR_FLOOR_A}, d0 + {POLAR_TOL_A}) A; independent of RMSD"},
        "label_leakage_audit": {"role_used_in_physics_or_score": False,
                                "fields_passed_to_physics": list(BLIND_LIGAND_KEYS),
                                "stage5_columns_read": ["ligand_id", "interaction_type", "receptor_residue", "receptor_atom", "ligand_atom", "distance_A"],
                                "role_first_read_in": ["posthoc_role_report()", "summary CSV column role_posthoc"],
                                "runtime_guard": "assert_no_labels() on every ligand record and every frame dict",
                                "hardcoded_ligand_special_cases": "none (v1.2 steroid_lock removed)"},
        "posthoc_report": posthoc,
        "inputs": {"stage1_receptor": str(inp["receptor_pdb"]), "stage4_top_n": top_n, "stage4_scored_available": inp["n_scored_available"],
                   "ligands_selected": ligs, "skipped_scoring_failed": inp["skipped_scoring_failed"],
                   "stage5_contacts_csv": str(inp["contacts_csv"])},
        "receptor_preparation": receptor_info, "per_ligand_status": per_ligand, "versions": _versions(),
        "modes": modes, "runtime_seconds": time.time() - t0,
        "files": {"summary_csv": str(summary_csv), "trajectories_dir": str(out / "trajectories"),
                  "relaxed_complexes_dir": str(out / "relaxed_complexes"), "production_export_dir": str(out / "production_export")},
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, default=_json_default), encoding="utf-8")
    return manifest


# ======================================================================================
# CLI (Jupyter-safe)
# ======================================================================================
def main() -> None:
    p = argparse.ArgumentParser(description="AnCore v2.0.0 Stage 6: MD triage (Modes A/B/C)")
    p.add_argument("--pdb-id", nargs="+", default=None)
    p.add_argument("--run-all", action="store_true")
    p.add_argument("--out-dir", default=DEFAULT_OUT_DIR)
    p.add_argument("--mode", choices=["A", "B", "C", "all"], default="B")
    p.add_argument("--top-n", type=int, default=3, help="Stage-4 consensus top-N scored ligands (0 = all)")
    p.add_argument("--ligand-ff", choices=["auto", "gaff2", "openff"], default="auto")
    p.add_argument("--charge-method", default="am1bcc")
    p.add_argument("--charge-fallback", choices=["none", "gasteiger"], default="none",
                   help="explicit opt-in: recorded in manifest as fallback_used=True")
    p.add_argument("--temperature", type=float, default=300.0)
    p.add_argument("--equil-ps", type=float, default=10.0)
    p.add_argument("--prod-ps", type=float, default=50.0, help="Mode B short-MD length (ps)")
    p.add_argument("--report-ps", type=float, default=2.5)
    p.add_argument("--min-iter", type=int, default=2000)
    p.add_argument("--prod-ns", type=float, default=100.0, help="Mode C production length in the exported bundle (50-100 ns)")
    p.add_argument("--platform", default="auto")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--dry-run", action="store_true", help="validate inputs/dependencies only; run nothing")
    a, _ = p.parse_known_args()
    if a.mode in ("C", "all") and not (50.0 <= a.prod_ns <= 100.0):
        print(f"[Stage 6] WARNING: --prod-ns {a.prod_ns} is outside the recommended 50-100 ns window.")
    pids = DEFAULT_BENCHMARK_SUITE if (a.run_all or not a.pdb_id) else [x.upper() for x in a.pdb_id]
    suite = []
    for pid in pids:
        m = run_stage6_for_target(pid, Path(a.out_dir) / pid, a.mode, a.top_n, ligand_ff=a.ligand_ff,
                                  charge_method=a.charge_method, charge_fallback=a.charge_fallback,
                                  temperature_K=a.temperature, equil_ps=a.equil_ps, prod_ps=a.prod_ps,
                                  report_ps=a.report_ps, min_iter=a.min_iter, prod_ns=a.prod_ns, platform=a.platform,
                                  seed=a.seed, dry_run=a.dry_run)
        if m.get("dry_run"):
            print(f"[Stage 6 dry-run] {pid}: ligands={m['ligands']} skipped_failed={m['skipped_scoring_failed']} versions={m['versions']}")
            continue
        suite.append({"pdb_id": pid, "status": m["status"], "modes_run": m["modes_run_now"]})
        print(f"[Stage 6] {pid}: {m['status']} | modes {m['modes_run_now']} | {m['files']['summary_csv']}")
    if suite:
        (Path(a.out_dir) / "stage6_suite_summary.json").write_text(json.dumps(suite, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
