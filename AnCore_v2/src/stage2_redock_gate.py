#!/usr/bin/env python3
"""
AnCore-Scientific-Studio v2.0.0 — Stage 2: Independent Co-Crystal Redocking Quality-Control Gate

Final frozen v2.0.0 script (JMGM revision + 10-target DEKOIS 2.0 ready):
  * Exact graph-automorphism symmetry-corrected RMSD (`spyrmsd.rmsd.symmrmsd` when installed,
    else RDKit `GetSubstructMatches(uniquify=False)` on the molecular graph).
    Element-partitioned Hungarian matching is retained ONLY as a labelled last-resort fallback.
  * Coordinate-identity mapping (`crystal_coord_identity_map`) aligns un-docked crystal PDBQT
    heavy atoms onto the reference graph cleanly across Meeko/OpenBabel ROOT/BRANCH reordering.
  * Arbitrary co-crystal ligands (e.g., DEKOIS 2.0 / DUD-E `LIG`) without a SMILES template route
    to OpenBabel 3D bond-order perception instead of saturating single-bond PDB graphs in Meeko.
  * Phase A (local BFGS diagnostic) is reported SEPARATELY; the PASS/FAIL gate (<= 2.00 A) is
    decided ONLY by the Top-1 Vina-ranked pose of Phase B (independent global Monte Carlo search).
  * Phase B poses are ranked strictly by ascending score_vina and deduplicated by pairwise 3D
    heavy-atom RMSD (< 0.35 A).
  * Control box == Stage 1 discovery box (4.0 A pad, same seed).
  * `--factorial-seeds` runs a 2x2 factorial {pad 4.0, pad 3.0} x {exh 8, exh 16} over seeds.
  * Apo targets (`stage1 is_apo == True`) are recorded as status `SKIPPED_APO`.
  * Strict v2.0 import isolation (never injects legacy v1.2 `src/` onto `sys.path`).

CLI:
  python3 AnCore_v2/src/stage2_redock_gate.py --run-all --out-dir AnCore_v2/workspaces_test
  python3 AnCore_v2/src/stage2_redock_gate.py --pdb-id 1M17 --factorial-seeds 42,43,44,45,46
"""

import argparse
import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import linear_sum_assignment

try:
    _THIS_DIR = Path(__file__).resolve().parent
except NameError:
    _THIS_DIR = Path.cwd() / "AnCore_v2" / "src"
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

STAGE2_VERSION = "2.0.0"
BENCHMARK_IDS = ["1IEP", "3ERT", "1UYG", "1M17", "1STP"]
RMSD_THRESHOLD_A = 2.0
DEDUP_RMSD_A = 0.35
N_POSES = 9

COCRYSTAL_SMILES = {
    "STI": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc4nccc(n4)c5cccnc5",
    "OHT": "CC/C(=C(\\c1ccccc1)/c2ccc(OCCN(C)C)cc2)/c3ccc(O)cc3",
    "PU2": "COc1cc(OC)c(Cl)c(c1)Cc2nc(N)nc3n(CCCC#C)cnc23",
    "AQ4": "COCCOc1cc2ncnc(Nc3cccc(c3)C#C)c2cc1OCCOC",
    "BTN": "O=C(O)CCCCC1SCC2NC(=O)NC12",
    "IRE": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN4CCOCC4",
}


# ── PDB / PDBQT helpers ──────────────────────────────────────────────────────

def format_strict_pdb_hetatm(atom_serial, atom_name, x, y, z, element,
                             res_name="LIG", chain_id="L", res_seq=1) -> str:
    el = element.strip().upper()[:2] or "C"
    name_clean = atom_name.strip()[:4]
    name_field = f" {name_clean:<3s}" if len(el) == 1 and len(name_clean) < 4 else f"{name_clean:<4s}"
    return (
        f"HETATM{atom_serial:5d} {name_field:4s} {res_name:>3s} {chain_id:1s}{res_seq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}  \n"
    )


def strip_pdbqt_model_tags(pdbqt_text: str) -> str:
    return "".join(l + "\n" for l in pdbqt_text.splitlines() if not l.startswith(("MODEL", "ENDMDL")))


def parse_pdb_heavy_atoms(pdb_text: str) -> List[dict]:
    """Heavy-atom coordinates/elements from a PDB or PDBQT block (file order)."""
    atoms = []
    for line in pdb_text.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 54:
            continue
        atom_name = line[12:16].strip()
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        tail = line[76:79].strip() if len(line) >= 77 else ""
        tu = tail.upper()
        if tu in ("HD", "H", "D"):
            continue
        if tu == "A":
            el = "C"
        elif tu.startswith(("NA", "N")):
            el = "N"
        elif tu.startswith(("OA", "O")):
            el = "O"
        elif tu.startswith(("SA", "S")):
            el = "S"
        elif tu in ("CL", "BR", "FE", "ZN", "MG", "CA"):
            el = tu
        else:
            letters = "".join(c for c in atom_name if c.isalpha()).upper()
            el = letters[:2] if letters.startswith(("CL", "BR")) else (letters[:1] if letters else "C")
        if el in ("H", "D"):
            continue
        atoms.append({"atom_name": atom_name, "x": x, "y": y, "z": z, "element": el})
    return atoms


def pdbqt_records(text: str) -> List[dict]:
    """ALL atom records (incl. polar H) of one PDBQT model, in file order."""
    recs = []
    for ln in text.splitlines():
        if not ln.startswith(("ATOM  ", "HETATM")) or len(ln) < 54:
            continue
        try:
            ad_col = ln[76:79].strip() if len(ln) >= 77 else ""
            ad = (ad_col or ln.split()[-1]).upper()
            recs.append({
                "serial": int(ln[6:11]),
                "xyz": (float(ln[30:38]), float(ln[38:46]), float(ln[46:54])),
                "ad": ad,
            })
        except (ValueError, IndexError):
            continue
    return recs


def parse_remark_smiles_idx(text: str) -> List[int]:
    vals: List[int] = []
    for ln in text.splitlines():
        if ln.startswith("REMARK SMILES IDX"):
            vals += [int(t) for t in ln.split("IDX", 1)[1].split() if t.lstrip("-").isdigit()]
    return vals


def split_pdbqt_models(pdbqt_path: Path) -> List[str]:
    text = pdbqt_path.read_text(encoding="utf-8", errors="ignore")
    if "MODEL" not in text:
        return [text] if text.strip() else []
    models, cur, in_mod = [], [], False
    for line in text.splitlines(keepends=True):
        if line.startswith("MODEL"):
            cur, in_mod = [line], True
        elif line.startswith("ENDMDL"):
            cur.append(line)
            models.append("".join(cur))
            in_mod = False
        elif in_mod:
            cur.append(line)
    return models


def parse_vina_score(text: str) -> Optional[float]:
    for ln in text.splitlines():
        if "REMARK VINA RESULT:" in ln:
            parts = ln.split("REMARK VINA RESULT:")[1].split()
            if parts:
                return float(parts[0])
    return None


# ── Symmetry-corrected RMSD (graph automorphism) ─────────────────────────────

def hungarian_fallback_rmsd(ref_xyz, ref_el, pose_xyz, pose_el) -> float:
    """FALLBACK ONLY (not graph-aware): element-partitioned Hungarian matching."""
    ref_xyz, pose_xyz = np.asarray(ref_xyz, float), np.asarray(pose_xyz, float)
    ref_el, pose_el = np.asarray(ref_el), np.asarray(pose_el)
    total, n = 0.0, 0
    for el in sorted(set(ref_el)):
        r, p = ref_xyz[ref_el == el], pose_xyz[pose_el == el]
        if len(p) == 0:
            p = pose_xyz
        cost = np.sum((r[:, None, :] - p[None, :, :]) ** 2, axis=-1)
        ri, ci = linear_sum_assignment(cost)
        total += float(cost[ri, ci].sum())
        n += len(ri)
    return float(np.sqrt(total / max(n, 1)))


def build_reference_graph(cocrystal_pdb: Path, lig_id: str, ref_atoms: List[dict]):
    """Heavy-atom RDKit connectivity graph with atom order == ref_atoms. Returns (mol, label)."""
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError:
        return None, "rdkit_unavailable"
    mol = Chem.MolFromPDBFile(str(cocrystal_pdb), removeHs=True, proximityBonding=True)
    sanitized = mol is not None
    if mol is None:
        # Fallback for sulfonamides/nitro/phosphate HETATMs whose proximity bonds fail valence sanitization
        mol = Chem.MolFromPDBFile(str(cocrystal_pdb), sanitize=False, removeHs=True, proximityBonding=True)
        if mol is not None:
            try:
                mol.UpdatePropertyCache(strict=False)
            except Exception:
                pass
    if mol is None or mol.GetNumAtoms() != len(ref_atoms):
        return None, "pdb_graph_atom_count_mismatch"
    if [a.GetSymbol().upper() for a in mol.GetAtoms()] != [a["element"].upper() for a in ref_atoms]:
        return None, "pdb_graph_element_order_mismatch"
    label = "proximity_connectivity_only_no_bond_orders" if sanitized else "proximity_connectivity_unsanitized"
    smiles = COCRYSTAL_SMILES.get(lig_id.upper())
    if smiles and sanitized:
        tmpl = Chem.MolFromSmiles(smiles)
        if tmpl is not None and tmpl.GetNumHeavyAtoms() == mol.GetNumAtoms():
            try:
                fixed = AllChem.AssignBondOrdersFromTemplate(tmpl, mol)
                Chem.SanitizeMol(fixed)
                mol, label = fixed, "bond_orders_from_SMILES_template"
            except Exception:
                pass
    return mol, label


class SymmetryRMSD:
    """No-superposition (docking-frame) RMSD minimised over graph automorphisms."""

    def __init__(self, mol, max_matches: int = 100000):
        from rdkit import Chem
        self.mol = mol
        self.n = mol.GetNumAtoms()
        self.nums = np.array([a.GetAtomicNum() for a in mol.GetAtoms()], dtype=int)
        self.adj = np.asarray(Chem.GetAdjacencyMatrix(mol), dtype=int)
        try:
            self.perms = np.array(
                mol.GetSubstructMatches(mol, uniquify=False, useChirality=False, maxMatches=max_matches),
                dtype=int,
            )
        except Exception:
            self.perms = np.arange(self.n, dtype=int)[None, :]
        self.n_automorphisms = int(len(self.perms))
        self._spy = None
        self.algorithm = "rdkit_GetSubstructMatches_uniquify_False_graph_automorphism"
        try:
            from spyrmsd import rmsd as _spy_rmsd
            probe = np.zeros((self.n, 3))
            _spy_rmsd.symmrmsd(probe, probe, self.nums, self.nums, self.adj, self.adj)
            self._spy = _spy_rmsd
            self.algorithm = "spyrmsd.rmsd.symmrmsd_graph_automorphism"
        except Exception:
            self._spy = None

    def rmsd(self, a, b) -> float:
        a, b = np.asarray(a, float), np.asarray(b, float)
        if self._spy is not None:
            try:
                return float(self._spy.symmrmsd(a, b, self.nums, self.nums, self.adj, self.adj))
            except Exception:
                self._spy = None
                self.algorithm = "rdkit_GetSubstructMatches_uniquify_False_graph_automorphism"
        if len(self.perms) == 0:
            return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))
        d = a[None, :, :] - b[self.perms]
        return float(np.sqrt(np.min(np.mean(np.sum(d * d, axis=2), axis=1))))


class PoseScorer:
    """Maps Vina PDBQT poses onto the reference graph and computes RMSDs."""

    def __init__(self, ref_atoms, cocrystal_pdb: Path, lig_id: str, input_pdbqt_text: str):
        self.ref_atoms = ref_atoms
        self.ref_xyz = np.array([[a["x"], a["y"], a["z"]] for a in ref_atoms], float)
        self.ref_el = [a["element"] for a in ref_atoms]
        self.mode = "hungarian_fallback"
        self.algorithm = "element_partitioned_hungarian_FALLBACK (not graph-aware)"
        self.graph_label = None
        self.ordering = None
        self.fallback_reason = None
        self.validation: List[dict] = []
        self.engine = None
        self.perm = None
        self.n_records = None

        mol, label = build_reference_graph(cocrystal_pdb, lig_id, ref_atoms)
        self.graph_label = label
        if mol is None:
            self.fallback_reason = f"reference_graph_failed:{label}"
            return
        try:
            self.engine = SymmetryRMSD(mol)
        except Exception as exc:  # noqa: BLE001
            self.fallback_reason = f"automorphism_engine_failed:{exc}"
            return
        if self._select_ordering(input_pdbqt_text):
            self.mode = "graph_automorphism"
            self.algorithm = self.engine.algorithm
        else:
            self.fallback_reason = "pdbqt_atom_order_could_not_be_mapped_to_reference_graph"

    def _select_ordering(self, text: str) -> bool:
        recs = pdbqt_records(text)
        self.n_records = len(recs)
        xyz = np.array([r["xyz"] for r in recs], float)
        n = len(self.ref_atoms)
        cands: List[Tuple[str, List[int]]] = []
        vals = parse_remark_smiles_idx(text)
        pos = {r["serial"]: i for i, r in enumerate(recs)}
        for name, swap in (("REMARK_SMILES_IDX(smiles,serial)", False), ("REMARK_SMILES_IDX(serial,smiles)", True)):
            perm: List[Optional[int]] = [None] * n
            for k in range(0, len(vals) - 1, 2):
                s_idx, serial = (vals[k + 1], vals[k]) if swap else (vals[k], vals[k + 1])
                if 1 <= s_idx <= n and serial in pos:
                    perm[s_idx - 1] = pos[serial]
            if vals and all(p is not None for p in perm):
                cands.append((name, perm))  # type: ignore[arg-type]
        heavy = [i for i, r in enumerate(recs) if r["ad"].upper() not in ("H", "HD", "D")]
        if len(heavy) == n:
            cands.append(("identity_heavy_atom_order", heavy))
            # Coordinate-identity mapping on the UN-DOCKED crystal input PDBQT (handles ROOT/BRANCH reordering)
            h_xyz = xyz[heavy]
            cost = np.sum((self.ref_xyz[:, None, :] - h_xyz[None, :, :]) ** 2, axis=-1)
            ri, ci = linear_sum_assignment(cost)
            if len(ri) == n and float(np.sqrt(cost[ri, ci].max())) < 0.05:
                cands.append(("crystal_coord_identity_map", [heavy[int(c)] for c in ci]))
        for name, perm in cands:
            r = self.engine.rmsd(self.ref_xyz, xyz[perm])
            self.validation.append({"ordering": name, "self_rmsd_A": round(r, 4)})
            if r < 0.05:
                self.perm, self.ordering = perm, name
                return True
        return False

    def extract(self, model_text: str) -> Optional[dict]:
        if self.mode == "graph_automorphism":
            recs = pdbqt_records(model_text)
            if len(recs) != self.n_records:
                return None
            xyz = np.array([r["xyz"] for r in recs], float)[self.perm]
            atoms = [{"atom_name": a["atom_name"], "x": float(c[0]), "y": float(c[1]), "z": float(c[2]),
                      "element": a["element"]} for a, c in zip(self.ref_atoms, xyz)]
            return {"coords": xyz, "elements": self.ref_el, "atoms": atoms}
        atoms = parse_pdb_heavy_atoms(model_text)
        if not atoms:
            return None
        return {"coords": np.array([[a["x"], a["y"], a["z"]] for a in atoms], float),
                "elements": [a["element"] for a in atoms], "atoms": atoms}

    def rmsd_to_ref(self, pose: dict) -> float:
        if self.mode == "graph_automorphism":
            return self.engine.rmsd(self.ref_xyz, pose["coords"])
        return hungarian_fallback_rmsd(self.ref_xyz, self.ref_el, pose["coords"], pose["elements"])

    def rmsd_pair(self, p1: dict, p2: dict) -> float:
        if self.mode == "graph_automorphism":
            return self.engine.rmsd(p1["coords"], p2["coords"])
        return hungarian_fallback_rmsd(p1["coords"], p1["elements"], p2["coords"], p2["elements"])

    def describe(self) -> dict:
        return {
            "rmsd_algorithm": self.algorithm,
            "mode": self.mode,
            "superposition": "none (docking-frame RMSD)",
            "reference_graph": self.graph_label,
            "n_graph_automorphisms": getattr(self.engine, "n_automorphisms", None),
            "atom_ordering_used": self.ordering,
            "atom_ordering_validation": self.validation,
            "fallback_reason": self.fallback_reason,
            "hungarian_fallback_used": self.mode != "graph_automorphism",
        }


# ── Ligand input ─────────────────────────────────────────────────────────────

def prepare_cocrystal_pdbqt(cocrystal_pdb: Path, lig_id: str, out_pdbqt: Path) -> str:
    """
    Compiles the co-crystal ligand PDB into a flexible torsion-tree PDBQT.
    Uses RDKit + Meeko ONLY when exact bond orders were restored via a SMILES template;
    otherwise uses OpenBabel 3D bond-order perception so aromatic rings are never saturated.
    """
    smiles = COCRYSTAL_SMILES.get(lig_id.upper())
    if smiles:
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
            from meeko import MoleculePreparation, PDBQTWriterLegacy

            pdb_mol = Chem.MolFromPDBFile(str(cocrystal_pdb), removeHs=True, proximityBonding=True)
            tmpl = Chem.MolFromSmiles(smiles)
            if pdb_mol is not None and tmpl is not None and tmpl.GetNumHeavyAtoms() == pdb_mol.GetNumHeavyAtoms():
                pdb_mol = AllChem.AssignBondOrdersFromTemplate(tmpl, pdb_mol)
                mol_h = Chem.AddHs(pdb_mol, addCoords=True)
                setup_list = MoleculePreparation().prepare(mol_h)
                pdbqt_str, is_ok, _ = PDBQTWriterLegacy.write_string(setup_list[0])
                if is_ok and ("ATOM" in pdbqt_str or "HETATM" in pdbqt_str):
                    out_pdbqt.write_text(strip_pdbqt_model_tags(pdbqt_str), encoding="utf-8")
                    return "RDKit Template + Meeko Flexible Torsion Tree"
        except Exception:
            pass
    obabel_bin = shutil.which("obabel")
    if obabel_bin:
        res = subprocess.run([obabel_bin, "-ipdb", str(cocrystal_pdb), "-opdbqt", "-O", str(out_pdbqt)],
                             capture_output=True, text=True)
        if res.returncode == 0 and out_pdbqt.is_file() and out_pdbqt.stat().st_size > 100:
            out_pdbqt.write_text(strip_pdbqt_model_tags(out_pdbqt.read_text(encoding="utf-8", errors="ignore")),
                                 encoding="utf-8")
            return "OpenBabel Flexible Torsion Tree"
    ref_atoms = parse_pdb_heavy_atoms(cocrystal_pdb.read_text(encoding="utf-8"))
    lines = ["ROOT\n"]
    for idx, a in enumerate(ref_atoms, start=1):
        el = a["element"]
        ad = "OA" if el == "O" else ("NA" if el == "N" else ("SA" if el == "S" else el[:2].capitalize()))
        lines.append(f"HETATM{idx:5d} {a['atom_name']:<4s} {lig_id[:3]:>3s} L   1    "
                     f"{a['x']:8.3f}{a['y']:8.3f}{a['z']:8.3f}  1.00  0.00    +0.000 {ad:<2s}\n")
    lines.append("ENDROOT\nTORSDOF 0\n")
    out_pdbqt.write_text("".join(lines), encoding="utf-8")
    return "AnCore Crystallographic ROOT PDBQT Compiler"


# ── Vina wrappers (python `vina` preferred, CLI fallback) ────────────────────

def _vina_cli() -> Optional[str]:
    return shutil.which("vina") or ("/Library/miniconda3/bin/vina" if Path("/Library/miniconda3/bin/vina").is_file() else None)


def _have_py_vina() -> bool:
    try:
        import vina  # noqa: F401
        return True
    except ImportError:
        return False


def _cli_box(center, size) -> List[str]:
    return ["--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}", "--center_z", f"{center[2]:.3f}",
            "--size_x", f"{size[0]:.1f}", "--size_y", f"{size[1]:.1f}", "--size_z", f"{size[2]:.1f}"]


def vina_dock(receptor: Path, lig: Path, center, size, exhaustiveness: int, seed: int,
              out_path: Path, n_poses: int = N_POSES) -> List[Tuple[float, str]]:
    """Independent global Monte Carlo docking. Returns [(score, model_text)] in Vina's output order."""
    if _have_py_vina():
        from vina import Vina
        v = Vina(sf_name="vina", cpu=0, seed=seed, verbosity=0)
        v.set_receptor(str(receptor))
        v.set_ligand_from_file(str(lig))
        v.compute_vina_maps(center=list(center), box_size=list(size))
        v.dock(exhaustiveness=exhaustiveness, n_poses=n_poses)
        energies = v.energies(n_poses=n_poses)
        v.write_poses(str(out_path), n_poses=n_poses, overwrite=True)
    else:
        binp = _vina_cli()
        if not binp:
            raise RuntimeError("[Stage 2] Neither python `vina` nor a `vina` binary was found.")
        subprocess.run([binp, "--receptor", str(receptor), "--ligand", str(lig), *_cli_box(center, size),
                        "--exhaustiveness", str(exhaustiveness), "--num_modes", str(n_poses),
                        "--seed", str(seed), "--out", str(out_path)],
                       capture_output=True, text=True, check=True)
        energies = []
    out = []
    for i, m in enumerate(split_pdbqt_models(out_path)):
        sc = parse_vina_score(m)
        if sc is None and i < len(energies):
            sc = float(energies[i][0])
        if sc is not None:
            out.append((float(sc), m))
    return out


def vina_local(receptor: Path, lig: Path, center, size, out_path: Path, sf: str = "vina",
               seed: int = 42) -> Tuple[float, str]:
    """Local BFGS optimisation from the input coordinates (`--local_only`)."""
    if _have_py_vina():
        from vina import Vina
        v = Vina(sf_name=sf, cpu=0, seed=seed, verbosity=0)
        v.set_receptor(str(receptor))
        v.set_ligand_from_file(str(lig))
        v.compute_vina_maps(center=list(center), box_size=list(size))
        score = float(v.optimize()[0])
        v.write_pose(str(out_path), overwrite=True)
        return score, out_path.read_text(encoding="utf-8")
    binp = _vina_cli()
    if not binp:
        raise RuntimeError("[Stage 2] Neither python `vina` nor a `vina` binary was found.")
    subprocess.run([binp, "--receptor", str(receptor), "--ligand", str(lig), *_cli_box(center, size),
                    "--scoring", sf, "--local_only", "--out", str(out_path)],
                   capture_output=True, text=True, check=True)
    txt = out_path.read_text(encoding="utf-8")
    sc = parse_vina_score(txt)
    if sc is None:
        raise RuntimeError("Could not parse Vina local-only score.")
    return sc, txt


# ── Phase A / Phase B ────────────────────────────────────────────────────────

def run_phase_a(ctx: dict, size) -> dict:
    """Phase A: local BFGS from crystal coordinates. DIAGNOSTIC ONLY — never enters the gate."""
    out = ctx["s2_dir"] / "phaseA_bfgs_local.pdbqt"
    score, txt = vina_local(ctx["receptor"], ctx["lig_pdbqt"], ctx["center"], size, out, seed=ctx["seed"])
    pose = ctx["scorer"].extract(txt)
    rmsd = ctx["scorer"].rmsd_to_ref(pose) if pose else None
    return {
        "role": "local scoring-compatibility diagnostic (excluded from gate and pass rate)",
        "method": "Vina local_only / optimize() from crystallographic coordinates",
        "box_size_A": [round(float(s), 1) for s in size],
        "score_vina": round(score, 2),
        "rmsd_A": None if rmsd is None else round(rmsd, 3),
        "crystal_compatible_le_threshold": None if rmsd is None else bool(rmsd <= RMSD_THRESHOLD_A),
        "pose_file": str(out),
    }


def run_phase_b(ctx: dict, size, exhaustiveness: int, seed: int, tag: str, keep_top: int = 5) -> dict:
    """Phase B: independent global MC docking. Rank = ascending score_vina ONLY; dedup by 3D pairwise RMSD."""
    scorer: PoseScorer = ctx["scorer"]
    out_pdbqt = ctx["s2_dir"] / f"phaseB_{tag}.pdbqt"
    raw = vina_dock(ctx["receptor"], ctx["lig_pdbqt"], ctx["center"], size, exhaustiveness, seed, out_pdbqt)
    ranked = sorted(raw, key=lambda t: t[0])  # strictly by Vina score; RMSD not computed yet
    kept: List[dict] = []
    for score, text in ranked:
        pose = scorer.extract(text)
        if pose is None:
            continue
        if any(scorer.rmsd_pair(pose, k["pose"]) < DEDUP_RMSD_A for k in kept):
            continue
        kept.append({"score": score, "text": text, "pose": pose})
    for k in kept:  # reference RMSD only after ranking + dedup
        k["rmsd"] = scorer.rmsd_to_ref(k["pose"])
    kept = kept[:max(keep_top, 1)]
    if not kept:
        raise RuntimeError(f"[Stage 2] Phase B ({tag}) produced no usable poses.")
    top = kept[0]
    return {
        "tag": tag,
        "box_size_A": [round(float(s), 1) for s in size],
        "exhaustiveness": int(exhaustiveness),
        "seed": int(seed),
        "n_raw_poses": len(raw),
        "n_poses_after_dedup": len(kept),
        "top1_score_vina": round(top["score"], 2),
        "top1_rmsd_A": round(top["rmsd"], 3),
        "top1_pass": bool(top["rmsd"] <= RMSD_THRESHOLD_A),
        "poses": [{"rank": i + 1, "score_vina": round(k["score"], 2), "rmsd_A": round(k["rmsd"], 3)}
                  for i, k in enumerate(kept)],
        "_kept": kept,
        "pdbqt_file": str(out_pdbqt),
    }


def _public(res: dict) -> dict:
    return {k: v for k, v in res.items() if not k.startswith("_")}


def box_for_pad(s1_box: dict, pad: float) -> List[float]:
    """Box for a given padding: Stage 1 discovery box exactly at its own pad, else ±2*Δpad per axis."""
    base = [float(s1_box["size_x"]), float(s1_box["size_y"]), float(s1_box["size_z"])]
    delta = 2.0 * (float(pad) - float(s1_box.get("padding_A", 4.0)))
    return base if abs(delta) < 1e-9 else [max(10.0, s + delta) for s in base]


def run_factorial(ctx: dict, s1_box: dict, seeds: Sequence[int], pads=(4.0, 3.0), exhs=(8, 16)) -> dict:
    cells, summary = [], []
    for pad in pads:
        size = box_for_pad(s1_box, pad)
        for exh in exhs:
            rows = []
            for sd in seeds:
                r = run_phase_b(ctx, size, exh, sd, f"factorial_pad{pad:g}_exh{exh}_seed{sd}", keep_top=N_POSES)
                rows.append(r)
                cells.append({"pad_A": pad, "exhaustiveness": exh, "seed": sd, "box_size_A": r["box_size_A"],
                              "top1_score_vina": r["top1_score_vina"], "top1_rmsd_A": r["top1_rmsd_A"],
                              "top1_pass": r["top1_pass"]})
            rm = [r["top1_rmsd_A"] for r in rows]
            summary.append({"pad_A": pad, "exhaustiveness": exh, "box_size_A": [round(s, 1) for s in size],
                            "n_seeds": len(rm), "n_pass": int(sum(r["top1_pass"] for r in rows)),
                            "pass_rate": round(sum(r["top1_pass"] for r in rows) / len(rm), 3),
                            "mean_top1_rmsd_A": round(float(np.mean(rm)), 3),
                            "median_top1_rmsd_A": round(float(np.median(rm)), 3)})
    return {"design": "2x2: pad {4.0, 3.0} x exhaustiveness {8, 16}; gate = Top-1 Vina-ranked Phase B pose",
            "seeds": list(seeds), "summary": summary, "cells": cells}


def write_redock_superposition_pdb(minimized_receptor_pdb: Path, ref_atoms, docked_atoms, lig_id, out_pdb) -> None:
    with open(minimized_receptor_pdb, "r", encoding="utf-8") as fr, open(out_pdb, "w", encoding="utf-8") as fw:
        serial = 1
        for line in fr:
            if line.startswith(("ATOM  ", "TER   ")):
                fw.write(line)
                serial += 1
        fw.write("TER\n")
        for a in ref_atoms:
            fw.write(format_strict_pdb_hetatm(serial, a["atom_name"], a["x"], a["y"], a["z"], a["element"],
                                              res_name=lig_id[:3], chain_id="X", res_seq=1))
            serial += 1
        fw.write("TER\n")
        for a in docked_atoms:
            fw.write(format_strict_pdb_hetatm(serial, a["atom_name"], a["x"], a["y"], a["z"], a["element"],
                                              res_name=lig_id[:3], chain_id="L", res_seq=2))
            serial += 1
        fw.write("END\n")


# ── Target runner ────────────────────────────────────────────────────────────

def run_stage2_for_target(
    pdb_id: str,
    workspace_dir: Path,
    focused_padding_A: float = 3.0,
    exhaustiveness: int = 16,
    control_exhaustiveness: int = 8,
    seed: int = 42,
    factorial_seeds: Optional[Sequence[int]] = None,
) -> dict:
    workspace_dir = Path(workspace_dir).resolve()
    s1_path = workspace_dir / "stage1_manifest.json"
    if not s1_path.is_file():
        from stage1_target_prep import run_stage1_target_prep
        run_stage1_target_prep(pdb_id=pdb_id, out_dir=workspace_dir)
    s1 = json.loads(s1_path.read_text(encoding="utf-8"))
    manifest_path = workspace_dir / "stage2_manifest.json"

    if s1.get("is_apo") is True:
        m = {"stage": 2, "version": STAGE2_VERSION, "status": "SKIPPED_APO", "pdb_id": pdb_id.upper(),
             "reason": "Stage 1 reports is_apo == True (no co-crystal ligand); redocking gate not applicable.",
             "gate_passed": None, "verdict": "SKIPPED (apo)", "validated_box": None}
        manifest_path.write_text(json.dumps(m, indent=2), encoding="utf-8")
        return m

    s2_dir = workspace_dir / "02_Stage2_Redocking_Gate"
    s2_dir.mkdir(parents=True, exist_ok=True)
    receptor = Path(s1["files"]["receptor_pdbqt"])
    min_rec = Path(s1["files"]["minimized_receptor_pdb"])
    cocrystal_pdb = Path(s1["files"]["cocrystal_ligand_pdb"])
    lig_id = s1["cocrystal_ligand_id"]
    s1_box = s1["docking_box"]
    center = [s1_box["center_x"], s1_box["center_y"], s1_box["center_z"]]

    ref_atoms = parse_pdb_heavy_atoms(cocrystal_pdb.read_text(encoding="utf-8"))
    lig_pdbqt = s2_dir / f"{lig_id}_cocrystal_input.pdbqt"
    compiler = prepare_cocrystal_pdbqt(cocrystal_pdb, lig_id, lig_pdbqt)
    scorer = PoseScorer(ref_atoms, cocrystal_pdb, lig_id, lig_pdbqt.read_text(encoding="utf-8"))

    ctx = {"receptor": receptor, "lig_pdbqt": lig_pdbqt, "center": center, "scorer": scorer,
           "s2_dir": s2_dir, "seed": seed}

    focused_size = box_for_pad(s1_box, focused_padding_A)
    control_size = box_for_pad(s1_box, s1_box.get("padding_A", 4.0))  # == Stage 1 discovery box

    phase_a = run_phase_a(ctx, focused_size)
    phase_b = run_phase_b(ctx, focused_size, exhaustiveness, seed, "focused")
    control = run_phase_b(ctx, control_size, control_exhaustiveness, seed, "stage1_box_control")

    top = phase_b["_kept"][0]
    top_file = s2_dir / "top_redocked_pose.pdbqt"
    top_file.write_text(strip_pdbqt_model_tags(top["text"]), encoding="utf-8")
    try:
        sc_vinardo, _ = vina_local(receptor, top_file, center, focused_size, s2_dir / "top_vinardo_opt.pdbqt",
                                   sf="vinardo", seed=seed)
        score_vinardo = round(sc_vinardo, 2)
    except Exception:  # noqa: BLE001
        score_vinardo = None

    superpos = s2_dir / "redock_superposition_complex.pdb"
    write_redock_superposition_pdb(min_rec, ref_atoms, top["pose"]["atoms"], lig_id, superpos)
    modes_pdbqt = s2_dir / "redocked_modes_phaseB_top5.pdbqt"
    modes_pdbqt.write_text("\n".join(k["text"] for k in phase_b["_kept"]), encoding="utf-8")

    csv_path = s2_dir / "redock_validation_metrics.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fc:
        w = csv.writer(fc)
        w.writerow(["phase", "rank", "rmsd_A", "score_vina_kcal_mol", "counts_toward_gate", "top1_pass"])
        w.writerow(["A_local_diagnostic", "-", phase_a["rmsd_A"], phase_a["score_vina"], False, ""])
        for p in phase_b["poses"]:
            w.writerow(["B_focused_global_MC", p["rank"], p["rmsd_A"], p["score_vina"], p["rank"] == 1,
                        phase_b["top1_pass"] if p["rank"] == 1 else ""])
        for p in control["poses"]:
            w.writerow(["control_stage1_box_global_MC", p["rank"], p["rmsd_A"], p["score_vina"], False, ""])

    passed = bool(phase_b["top1_pass"])
    ctrl_pass = bool(control["top1_pass"])
    validated = {
        "center_x": s1_box["center_x"], "center_y": s1_box["center_y"], "center_z": s1_box["center_z"],
        "size_x": focused_size[0], "size_y": focused_size[1], "size_z": focused_size[2],
        "padding_A": focused_padding_A,
        "volume_A3": round(float(np.prod(focused_size)), 1),
        "validated_by": "Phase B Top-1 Vina-ranked pose <= 2.00 A",
        "redocking_passed": passed,
        "stage1_box_redocking_passed": ctrl_pass,
        "propagate_to_stage4_recommended": bool(passed and not ctrl_pass),
        "exhaustiveness": exhaustiveness,
        "seed": seed,
    } if passed else None

    factorial = None
    if factorial_seeds:
        factorial = run_factorial(ctx, s1_box, factorial_seeds)
        (s2_dir / "factorial_results.json").write_text(json.dumps(factorial, indent=2), encoding="utf-8")

    manifest = {
        "stage": 2,
        "version": STAGE2_VERSION,
        "status": "COMPLETED",
        "pdb_id": pdb_id.upper(),
        "cocrystal_ligand_id": lig_id,
        "ligand_pdbqt_compiler": compiler,
        "rmsd_threshold_A": RMSD_THRESHOLD_A,
        "rmsd": scorer.describe(),
        "gate_basis": "Phase B Top-1 (lowest score_vina after 3D dedup) pose only; Phase A excluded",
        "ranking": "ascending score_vina only (RMSD not used for ranking)",
        "deduplication": f"pairwise 3D heavy-atom RMSD < {DEDUP_RMSD_A} A",
        "phase_a_local_diagnostic": phase_a,
        "phase_b_independent": _public(phase_b),
        "control_stage1_box": {**_public(control),
                               "note": "Stage 1 discovery box, same seed, exhaustiveness "
                                       f"{control_exhaustiveness}; not used for the gate"},
        "gate_passed": passed,
        "verdict": "PASS (<= 2.00 A)" if passed else "FAIL (> 2.00 A)",
        "validated_box": validated,
        "stage1_box": s1_box,
        "focused_box_size_A": [round(x, 1) for x in focused_size],
        "focused_box_volume_A3": round(float(np.prod(focused_size)), 1),
        "top_rmsd_A": phase_b["top1_rmsd_A"],
        "score_vina": phase_b["top1_score_vina"],
        "score_vinardo": score_vinardo,
        "naive_unfocused_rmsd_A": control["top1_rmsd_A"],
        "naive_unfocused_score_vina": control["top1_score_vina"],
        "factorial": factorial,
        "files": {
            "cocrystal_input_pdbqt": str(lig_pdbqt),
            "redocked_modes_pdbqt": str(modes_pdbqt),
            "superposition_complex_pdb": str(superpos),
            "validation_metrics_csv": str(csv_path),
        },
    }
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def _parse_seeds(s: Optional[str]) -> Optional[List[int]]:
    return [int(x) for x in s.replace(" ", "").split(",") if x] if s else None


def main() -> None:
    ap = argparse.ArgumentParser(description="AnCore v2.0.0 Stage 2: Independent Redocking Gate")
    ap.add_argument("--pdb-id", type=str, default=None)
    ap.add_argument("--run-all", action="store_true")
    ap.add_argument("--include-4wkq", action="store_true")
    ap.add_argument("--out-dir", type=str, default="workspaces")
    ap.add_argument("--exhaustiveness", type=int, default=16, help="Phase B exhaustiveness (default 16)")
    ap.add_argument("--control-exhaustiveness", type=int, default=8)
    ap.add_argument("--focused-padding", type=float, default=3.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--factorial-seeds", type=str, default=None, help="e.g. 42,43,44,45,46")
    ap.add_argument("--factorial-targets", type=str, default="1M17", help="targets receiving the factorial (default 1M17)")
    args, _ = ap.parse_known_args()

    base = Path(args.out_dir)
    seeds = _parse_seeds(args.factorial_seeds)
    fact_targets = {t.strip().upper() for t in args.factorial_targets.split(",")}

    def go(pid: str) -> dict:
        return run_stage2_for_target(
            pid, base / pid, focused_padding_A=args.focused_padding, exhaustiveness=args.exhaustiveness,
            control_exhaustiveness=args.control_exhaustiveness, seed=args.seed,
            factorial_seeds=seeds if pid in fact_targets else None)

    targets = [args.pdb_id.upper()] if (args.pdb_id and not args.run_all) else list(BENCHMARK_IDS)
    if args.run_all and args.include_4wkq:
        targets.append("4WKQ")
    results = []
    print("=" * 100)
    print(f"{'PDB':<6}{'Ligand':<7}{'PhaseA RMSD':<13}{'PhaseB Top1':<13}{'Ctrl(S1 box)':<14}{'Vina':<8}{'Verdict'}")
    print("-" * 100)
    for pid in targets:
        m = go(pid)
        results.append(m)
        if m["status"] != "COMPLETED":
            print(f"{pid:<6}{'-':<7}{'-':<13}{'-':<13}{'-':<14}{'-':<8}{m['status']}")
            continue
        print(f"{pid:<6}{m['cocrystal_ligand_id']:<7}{m['phase_a_local_diagnostic']['rmsd_A']!s:<13}"
              f"{m['top_rmsd_A']:<13.3f}{m['naive_unfocused_rmsd_A']:<14.3f}{m['score_vina']:<8.2f}{m['verdict']}")
    done = [r for r in results if r["status"] == "COMPLETED"]
    if done:
        n = sum(r["gate_passed"] for r in done)
        print("-" * 100)
        print(f"Phase B Top-1 gate pass rate: {n}/{len(done)}  (Phase A excluded)")
    base.mkdir(parents=True, exist_ok=True)
    (base / "stage2_suite_summary.json").write_text(json.dumps(results, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
