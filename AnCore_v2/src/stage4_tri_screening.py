#!/usr/bin/env python3
"""
AnCore-Scientific-Studio v2.0.0 - Stage 4: Tri-Scoring Consensus Rescoring of Vina-Generated Poses.

HONEST ARCHITECTURE (R1 #6)
  * ONE search engine: AutoDock Vina global Monte-Carlo + BFGS docking produces the poses.
  * THREE scoring functions are then evaluated on the SAME top-ranked Vina pose of every ligand:
        1. Vina               (energy reported by the docking run itself)
        2. Vinardo            (single-point re-scoring; optional local optimisation via --vinardo-mode optimize)
        3. AD4                (see below)
    This is rescoring inside a unified docking framework - NOT three independent docking/search engines.

  AD4 scoring function - exactly one of two labelled modes (never silently mixed):
    "autodock4_native_grid_maps"        autogrid4 on PATH + Vina `ad4` scoring on authentic AD4 affinity maps.
    "pairwise_ad4_empirical_rescorer"   autogrid4 absent/failed: Python pairwise AD4-like empirical potential
                                        (12-6 vdW, 12-10 H-bond, Mehler-Solmajer electrostatics, Gaussian
                                        desolvation, +0.2983 kcal/mol/torsion). NOT native AD4 grid maps.
  The mode used is written to stage4_manifest.json and to every CSV row (`ad4_method`).

CONSENSUS (R1 #4, #6): Z-score, Reciprocal Rank Fusion (k=60) and raw arithmetic mean, all tie-aware
  (scipy.stats.rankdata, method="average"). Failed ligands are flagged `scoring_failed` and excluded -
  never imputed as 0.0. Everything is sorted/ranked/evaluated from full-precision floats; rounding is display-only.

CLI:
  python3 AnCore_v2/src/stage4_tri_screening.py --pdb-id 1IEP 1STP --out-dir AnCore_v2/workspaces_test \
      --workers 4 --skip-existing --box-source auto
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
from scipy.stats import mannwhitneyu, rankdata

STAGE4_VERSION = "2.0.0"
AD4_NATIVE = "autodock4_native_grid_maps"
AD4_PAIRWISE = "pairwise_ad4_empirical_rescorer"
BENCHMARK_IDS = ["1IEP", "3ERT", "1UYG", "1M17", "1STP"]
BASELINE_DESCRIPTORS = ["hbd", "hba", "rot_bonds", "clogp", "mw", "tpsa_A2", "heavy_atoms", "formal_charge"]
EF_FRACTIONS = (0.01, 0.05, 0.10, 0.20)
SCORE_KEYS = ("vina", "vinardo", "ad4")

# ── AutoDock4 empirical parameters (Huey et al. 2007; Morris et al. 2009) ────────────────────────
AD4_VDW_REQ_EPS = {
    "C": (4.00, 0.150), "A": (4.00, 0.150), "N": (3.50, 0.160), "NA": (3.50, 0.160),
    "OA": (3.20, 0.200), "O": (3.20, 0.200), "S": (4.00, 0.200), "SA": (4.00, 0.200),
    "HD": (2.00, 0.020), "F": (3.09, 0.080), "CL": (4.09, 0.276), "BR": (4.33, 0.389),
    "I": (4.72, 0.550), "P": (4.20, 0.200),
}
AD4_SOLV_ASP_VOL = {
    "C": (-0.00143, 33.51), "A": (-0.00052, 33.51), "N": (-0.00162, 22.45), "NA": (-0.00162, 22.45),
    "OA": (-0.00251, 17.16), "O": (-0.00251, 17.16), "S": (-0.00214, 33.51), "SA": (-0.00214, 33.51),
    "HD": (0.00051, 0.00), "F": (-0.00110, 15.45), "CL": (-0.00110, 35.82), "BR": (-0.00110, 42.56),
    "I": (-0.00110, 55.06), "P": (-0.00110, 38.79),
}
AD4_WEIGHTS = {"w_vdw": 0.1662, "w_hbond": 0.1209, "w_elec": 0.1406, "w_desolv": 0.1322, "w_tors": 0.2983}
AD4_HBOND_ACCEPTORS = ("OA", "NA", "SA", "F")
AD4_QSOLPAR = 0.01097
AD4_DESOLV_SIGMA_A = 3.6


# ═════════════════════════════ PDBQT helpers ═════════════════════════════
def strip_model_tags(text: str) -> str:
    return "".join(l + "\n" for l in text.splitlines() if not l.startswith(("MODEL", "ENDMDL")))


def split_pdbqt_models(path: Path) -> List[str]:
    text = path.read_text(encoding="utf-8", errors="ignore")
    if "MODEL" not in text:
        return [text] if text.strip() else []
    models, cur, inside = [], [], False
    for line in text.splitlines(keepends=True):
        if line.startswith("MODEL"):
            cur, inside = [line], True
        elif line.startswith("ENDMDL"):
            cur.append(line)
            models.append("".join(cur))
            inside = False
        elif inside:
            cur.append(line)
    return models


def parse_pdbqt_atoms(text: str, include_hd: bool = True) -> List[dict]:
    atoms = []
    for line in text.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 54:
            continue
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        q = 0.0
        if len(line) >= 76:
            try:
                q = float(line[66:76])
            except ValueError:
                q = 0.0
        ad = line[76:79].strip().upper() if len(line) >= 77 else ""
        name = line[12:16].strip()
        if not ad:
            letters = "".join(c for c in name if c.isalpha()).upper()
            ad = letters[:2] if letters.startswith(("CL", "BR")) else (letters[:1] or "C")
        if ad in ("H", "D") or (ad == "HD" and not include_hd):
            continue
        el = {"A": "C"}.get(ad, ad[:1] if ad not in ("CL", "BR") else ad)
        if ad.startswith(("NA", "OA", "SA")):
            el = ad[0]
        atoms.append({"atom_name": name, "x": x, "y": y, "z": z, "q": q,
                      "ad_type": ad if ad in AD4_VDW_REQ_EPS else el, "element": el})
    return atoms


def parse_torsdof(text: str, fallback: int) -> int:
    for line in text.splitlines():
        if line.startswith("TORSDOF"):
            try:
                return int(line.split()[1])
            except (IndexError, ValueError):
                break
    return int(fallback)


def _sha1_text(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8", errors="ignore")).hexdigest()


def _sha1_file(path: Path) -> str:
    return hashlib.sha1(Path(path).read_bytes()).hexdigest()


# ═════════════════════════════ Pairwise AD4-like empirical rescorer ═════════════════════════════
def pack_atoms(atoms: List[dict]) -> dict:
    types = [a["ad_type"] for a in atoms]
    return {
        "xyz": np.array([[a["x"], a["y"], a["z"]] for a in atoms], float).reshape(-1, 3),
        "q": np.array([a["q"] for a in atoms], float),
        "req": np.array([AD4_VDW_REQ_EPS.get(t, (4.0, 0.15))[0] for t in types]),
        "eps": np.array([AD4_VDW_REQ_EPS.get(t, (4.0, 0.15))[1] for t in types]),
        "asp": np.array([AD4_SOLV_ASP_VOL.get(t, (-0.00143, 30.0))[0] for t in types]),
        "vol": np.array([AD4_SOLV_ASP_VOL.get(t, (-0.00143, 30.0))[1] for t in types]),
        "hd": np.array([t == "HD" for t in types], bool),
        "acc": np.array([t in AD4_HBOND_ACCEPTORS for t in types], bool),
    }


def ad4_pairwise_rescore(rec: dict, lig: dict, n_tors: int) -> dict:
    """Vectorised pairwise AD4-like potential; returns full-precision components (kcal/mol)."""
    tors = AD4_WEIGHTS["w_tors"] * n_tors
    out = {"vdw_hbond": 0.0, "elec": 0.0, "desolv": 0.0, "torsion": tors}
    if rec["xyz"].shape[0] == 0 or lig["xyz"].shape[0] == 0:
        out["total"] = tors
        return out
    d = np.linalg.norm(rec["xyz"][:, None, :] - lig["xyz"][None, :, :], axis=-1)
    ir, il = np.where((d > 0.8) & (d <= 8.0))
    if ir.size == 0:
        out["total"] = tors
        return out
    r = np.maximum(d[ir, il], 1.65)
    # Mehler-Solmajer distance-dependent dielectric
    A, B, rk, lam = -8.5525, 78.4 + 8.5525, 7.7839, 0.003627
    eps_r = A + B / (1.0 + rk * np.exp(-lam * B * r))
    e_elec = float(np.sum(332.0636 * rec["q"][ir] * lig["q"][il] / (r * eps_r)))
    # Gaussian desolvation
    s_r = rec["asp"][ir] + AD4_QSOLPAR * np.abs(rec["q"][ir])
    s_l = lig["asp"][il] + AD4_QSOLPAR * np.abs(lig["q"][il])
    gauss = np.exp(-(r * r) / (2.0 * AD4_DESOLV_SIGMA_A ** 2))
    e_desolv = float(np.sum((s_r * lig["vol"][il] + s_l * rec["vol"][ir]) * gauss))
    # 12-10 H-bond and 12-6 vdW (<= 6 A)
    near = r <= 6.0
    hr, hl = rec["hd"][ir], lig["hd"][il]
    hb = near & ((hr & lig["acc"][il]) | (hl & rec["acc"][ir]))
    vdw = near & ~hr & ~hl
    e_hb = 0.0
    if hb.any():
        ratio = 1.90 / np.maximum(r[hb], 1.55)
        e_hb = float(np.sum(AD4_WEIGHTS["w_hbond"] * np.minimum(2.0, 5.00 * (5.0 * ratio ** 12 - 6.0 * ratio ** 10))))
    e_vdw = 0.0
    if vdw.any():
        req = 0.5 * (rec["req"][ir][vdw] + lig["req"][il][vdw])
        eps = np.sqrt(rec["eps"][ir][vdw] * lig["eps"][il][vdw])
        ratio = req / np.maximum(r[vdw], 0.78 * req)
        e_vdw = float(np.sum(AD4_WEIGHTS["w_vdw"] * np.minimum(1.5, eps * (ratio ** 12 - 2.0 * ratio ** 6))))
    out["vdw_hbond"] = e_vdw + e_hb
    out["elec"] = AD4_WEIGHTS["w_elec"] * e_elec
    out["desolv"] = AD4_WEIGHTS["w_desolv"] * e_desolv
    out["total"] = out["vdw_hbond"] + out["elec"] + out["desolv"] + tors
    return out


# ═════════════════════════════ Native AutoDock4 maps (autogrid4) ═════════════════════════════
def build_native_ad4_maps(receptor_pdbqt: Path, ligand_pdbqts: Sequence[Path], center, size, out_dir: Path) -> dict:
    """Runs autogrid4 once per target. Returns {'ok': bool, 'prefix': str|None, 'reason': str}."""
    exe = shutil.which("autogrid4")
    if not exe:
        return {"ok": False, "prefix": None, "reason": "autogrid4 not found on PATH"}
    out_dir.mkdir(parents=True, exist_ok=True)
    rec_local = out_dir / "receptor.pdbqt"
    shutil.copyfile(receptor_pdbqt, rec_local)
    rtypes = sorted({a["ad_type"] for a in parse_pdbqt_atoms(rec_local.read_text(), True)})
    ltypes = set()
    for p in ligand_pdbqts:
        ltypes |= {a["ad_type"] for a in parse_pdbqt_atoms(Path(p).read_text(errors="ignore"), True)}
    ltypes = sorted(ltypes)
    npts = [int(math.ceil(s / 0.375)) for s in size]
    npts = [n + (n % 2) for n in npts]  # autogrid4 requires even npts
    gpf = [f"npts {npts[0]} {npts[1]} {npts[2]}", "gridfld receptor.maps.fld", "spacing 0.375",
           "receptor_types " + " ".join(rtypes), "ligand_types " + " ".join(ltypes),
           "receptor receptor.pdbqt", f"gridcenter {center[0]:.3f} {center[1]:.3f} {center[2]:.3f}",
           "smooth 0.5"]
    gpf += [f"map receptor.{t}.map" for t in ltypes]
    gpf += ["elecmap receptor.e.map", "dsolvmap receptor.d.map", "dielectric -0.1465"]
    (out_dir / "receptor.gpf").write_text("\n".join(gpf) + "\n")
    try:
        res = subprocess.run([exe, "-p", "receptor.gpf", "-l", "receptor.glg"], cwd=out_dir,
                             capture_output=True, text=True, timeout=1800)
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "prefix": None, "reason": f"autogrid4 launch error: {exc}"}
    glg = (out_dir / "receptor.glg").read_text(errors="ignore") if (out_dir / "receptor.glg").is_file() else ""
    if res.returncode != 0 or "Successful Completion" not in glg or not (out_dir / "receptor.maps.fld").is_file():
        return {"ok": False, "prefix": None, "reason": f"autogrid4 failed (rc={res.returncode}): {(res.stderr or glg)[-300:]}"}
    return {"ok": True, "prefix": str(out_dir / "receptor"), "reason": "autogrid4 completed",
            "receptor_types": rtypes, "ligand_types": ltypes, "npts": npts, "autogrid4": exe}


# ═════════════════════════════ Per-process worker ═════════════════════════════
_CTX: Dict[str, object] = {}


def _worker_ctx(cfg: dict) -> dict:
    """Per-process lazily-built, reusable scorers (Vinardo / AD4 are deterministic -> safe to reuse)."""
    key = cfg["ctx_key"]
    if _CTX.get("key") == key:
        return _CTX
    from vina import Vina
    _CTX.clear()
    _CTX["key"] = key
    vin = Vina(sf_name="vinardo", cpu=1, seed=cfg["seed"], verbosity=0)
    vin.set_receptor(cfg["receptor_pdbqt"])
    vin.compute_vina_maps(center=cfg["center"], box_size=cfg["size"])
    _CTX["vinardo"] = vin
    if cfg["ad4_mode"] == AD4_NATIVE:
        a = Vina(sf_name="ad4", cpu=1, seed=cfg["seed"], verbosity=0)
        a.load_maps(cfg["ad4_maps_prefix"])
        _CTX["ad4_native"] = a
    else:
        atoms = parse_pdbqt_atoms(Path(cfg["receptor_pdbqt"]).read_text(errors="ignore"), True)
        c = np.array(cfg["center"], float)
        radius = 0.5 * float(np.linalg.norm(cfg["size"])) + 8.0
        atoms = [a for a in atoms if np.linalg.norm([a["x"] - c[0], a["y"] - c[1], a["z"] - c[2]]) <= radius]
        _CTX["rec_pack"] = pack_atoms(atoms)
    return _CTX


def _fresh_vina_dock(cfg: dict):
    """New Vina object per ligand so the seed is identical regardless of worker assignment/order."""
    from vina import Vina
    v = Vina(sf_name="vina", cpu=cfg.get("cpu_per_worker", 1), seed=cfg["seed"], verbosity=0)
    if cfg.get("vina_maps_prefix"):
        try:
            v.load_maps(cfg["vina_maps_prefix"])
            return v
        except Exception:  # noqa: BLE001
            v = Vina(sf_name="vina", cpu=cfg.get("cpu_per_worker", 1), seed=cfg["seed"], verbosity=0)
    v.set_receptor(cfg["receptor_pdbqt"])
    v.compute_vina_maps(center=cfg["center"], box_size=cfg["size"])
    return v


def _write_complex(min_receptor_pdb: Path, pose_text: str, out_pdb: Path) -> None:
    atoms = parse_pdbqt_atoms(pose_text, include_hd=False)
    with open(min_receptor_pdb, encoding="utf-8") as fr, open(out_pdb, "w", encoding="utf-8") as fc:
        serial = 1
        for line in fr:
            if line.startswith(("ATOM  ", "TER   ")):
                fc.write(line)
                serial += 1
        fc.write("TER\n")
        for i, a in enumerate(atoms):
            el = a["element"].upper()[:2]
            nm = a["atom_name"][:4]
            nf = f" {nm:<3s}" if len(el) == 1 and len(nm) < 4 else f"{nm:<4s}"
            fc.write(f"HETATM{serial + i:5d} {nf:4s} LIG L{1:4d}    {a['x']:8.3f}{a['y']:8.3f}{a['z']:8.3f}"
                     f"  1.00  0.00          {el:>2s}  \n")
        fc.write("END\n")


def _write_pose_sdf(top_pose: Path, template_sdf: Path, out_sdf: Path, pose_text: str) -> None:
    exe = shutil.which("obabel")
    if exe:
        r = subprocess.run([exe, "-ipdbqt", str(top_pose), "-osdf", "-O", str(out_sdf)], capture_output=True, text=True)
        if r.returncode == 0 and out_sdf.is_file() and out_sdf.stat().st_size > 50:
            return
    from rdkit import Chem
    if template_sdf.is_file():
        mol = Chem.SDMolSupplier(str(template_sdf), removeHs=True)[0]
        atoms = parse_pdbqt_atoms(pose_text, include_hd=False)
        if mol is not None and mol.GetNumAtoms() == len(atoms):
            conf = mol.GetConformer()
            for i, a in enumerate(atoms):
                conf.SetAtomPosition(i, (a["x"], a["y"], a["z"]))
            with Chem.SDWriter(str(out_sdf)) as w:
                w.write(mol)


def screen_one_ligand(task: dict) -> dict:
    """Dock (Vina) -> rescore same top pose (Vinardo, AD4). Never raises; failures are flagged, not imputed."""
    cfg, lig = task["cfg"], task["lig"]
    lig_id = lig["ligand_id"]
    rec = {"ligand_id": lig_id, "name": lig.get("name"), "role": lig["role"],
           "score_vina": None, "score_vinardo": None, "score_ad4": None,
           "ad4_method": cfg["ad4_mode"], "scoring_failed": False, "failed_scores": [], "error": "",
           "from_cache": False}
    s4 = Path(cfg["s4_dir"])
    try:
        text = strip_model_tags(Path(lig["pdbqt_path"]).read_text(encoding="utf-8", errors="ignore"))
        ctx = _worker_ctx(cfg)
        # 1) Vina search + score
        try:
            v = _fresh_vina_dock(cfg)
            v.set_ligand_from_string(text)
            v.dock(exhaustiveness=cfg["exhaustiveness"], n_poses=cfg["n_poses"])
            rec["score_vina"] = float(v.energies(n_poses=cfg["n_poses"])[0][0])
            modes = s4 / "docked_poses_pdbqt" / f"{lig_id}_modes.pdbqt"
            v.write_poses(str(modes), n_poses=cfg["n_poses"], overwrite=True)
            models = split_pdbqt_models(modes)
            pose_text = strip_model_tags(models[0]) if models else None
            if not pose_text:
                raise RuntimeError("Vina returned no pose")
            top = s4 / "docked_poses_pdbqt" / f"{lig_id}_top_pose.pdbqt"
            top.write_text(pose_text, encoding="utf-8")
            rec["top_pose_pdbqt"] = str(top)
        except Exception as exc:  # noqa: BLE001
            rec["failed_scores"].append("vina")
            rec["error"] += f"vina: {exc}; "
            raise
        # 2) Vinardo on the SAME pose
        try:
            vin = ctx["vinardo"]
            vin.set_ligand_from_string(pose_text)
            e = vin.optimize() if cfg["vinardo_mode"] == "optimize" else vin.score()
            rec["score_vinardo"] = float(e[0])
        except Exception as exc:  # noqa: BLE001
            rec["failed_scores"].append("vinardo")
            rec["error"] += f"vinardo: {exc}; "
        # 3) AD4 on the SAME pose
        try:
            torsdof = parse_torsdof(pose_text, lig.get("rot_bonds", 0))
            rec["n_torsions_pdbqt"] = torsdof
            if cfg["ad4_mode"] == AD4_NATIVE:
                a = ctx["ad4_native"]
                a.set_ligand_from_string(pose_text)
                rec["score_ad4"] = float(a.score()[0])
            else:
                comp = ad4_pairwise_rescore(ctx["rec_pack"], pack_atoms(parse_pdbqt_atoms(pose_text, True)), torsdof)
                rec["score_ad4"] = float(comp["total"])
                rec.update({f"ad4_{k}": float(val) for k, val in comp.items() if k != "total"})
        except Exception as exc:  # noqa: BLE001
            rec["failed_scores"].append("ad4")
            rec["error"] += f"ad4: {exc}; "
        if rec["failed_scores"]:
            rec["scoring_failed"] = True
        if cfg["export_poses"] and not rec["scoring_failed"]:
            try:
                sdf = s4 / "docked_poses_sdf" / f"{lig_id}_docked.sdf"
                cpx = s4 / "docked_complexes_pdb" / f"{lig_id}_complex.pdb"
                _write_pose_sdf(Path(rec["top_pose_pdbqt"]), Path(lig.get("sdf_path", "")), sdf, pose_text)
                _write_complex(Path(cfg["min_receptor_pdb"]), pose_text, cpx)
                rec["docked_pose_sdf"], rec["docked_complex_pdb"] = str(sdf), str(cpx)
            except Exception as exc:  # noqa: BLE001
                rec["error"] += f"export: {exc}; "
    except Exception as exc:  # noqa: BLE001
        rec["scoring_failed"] = True
        if "vina" not in rec["failed_scores"]:
            rec["failed_scores"].append("vina")
        rec["error"] += f"{type(exc).__name__}: {exc}"
    if not rec["scoring_failed"]:  # only successes are cached -> failures are retried on resume
        cache = Path(cfg["cache_dir"]) / f"{lig_id}.json"
        tmp = cache.with_suffix(".tmp")
        tmp.write_text(json.dumps({"signature": task["signature"], "record": rec}), encoding="utf-8")
        os.replace(tmp, cache)
    return rec


# ═════════════════════════════ Metrics (full precision, tie-aware) ═════════════════════════════
def roc_auc(goodness: np.ndarray, labels: np.ndarray) -> Optional[float]:
    na, nd = int(labels.sum()), int((1 - labels).sum())
    if na == 0 or nd == 0:
        return None
    ranks = rankdata(goodness, method="average")
    return float((ranks[labels == 1].sum() - na * (na + 1) / 2.0) / (na * nd))


def pr_auc(goodness: np.ndarray, labels: np.ndarray) -> Optional[float]:
    """Average precision with tied scores grouped into a single threshold."""
    na = int(labels.sum())
    if na == 0 or na == len(labels):
        return None
    order = np.argsort(-goodness, kind="mergesort")
    g, y = goodness[order], labels[order]
    tp = fp = 0
    prev_recall, ap, i, n = 0.0, 0.0, 0, len(g)
    while i < n:
        j = i
        while j < n and g[j] == g[i]:
            j += 1
        tp += int(y[i:j].sum())
        fp += (j - i) - int(y[i:j].sum())
        recall, precision = tp / na, tp / (tp + fp)
        ap += (recall - prev_recall) * precision
        prev_recall, i = recall, j
    return float(ap)


def enrichment_factor(goodness: np.ndarray, labels: np.ndarray, frac: float) -> Optional[float]:
    """EF@frac; n_top = ceil(frac*N). Ties straddling the cutoff use the expected hit count (random tie-break)."""
    n, na = len(goodness), int(labels.sum())
    if na == 0 or na == n:
        return None
    n_top = max(1, int(math.ceil(frac * n - 1e-9)))
    thr = np.sort(goodness)[::-1][n_top - 1]
    above, tied = goodness > thr, goodness == thr
    exp_hits = float(labels[above].sum()) + (n_top - int(above.sum())) * float(labels[tied].sum()) / int(tied.sum())
    return float((exp_hits / n_top) / (na / n))


def full_metrics(goodness: Sequence[float], labels: Sequence[int]) -> dict:
    g, y = np.asarray(goodness, float), np.asarray(labels, int)
    m = {"roc_auc": roc_auc(g, y), "pr_auc": pr_auc(g, y)}
    for f in EF_FRACTIONS:
        m[f"ef{int(round(f * 100))}pct"] = enrichment_factor(g, y, f)
    na, nd = int(y.sum()), int(len(y) - y.sum())
    if na and nd:
        try:
            m["mann_whitney_p_one_sided"] = float(mannwhitneyu(g[y == 1], g[y == 0], alternative="greater").pvalue)
        except Exception:  # noqa: BLE001
            m["mann_whitney_p_one_sided"] = None
    return m


def _disp(obj, nd=3):
    if isinstance(obj, dict):
        return {k: _disp(v, nd) for k, v in obj.items()}
    return round(obj, nd) if isinstance(obj, float) else obj


# ═════════════════════════════ Box resolution (R1 #3) ═════════════════════════════
def resolve_box(workspace: Path, s1: dict, requested: str) -> dict:
    s2_path = workspace / "stage2_manifest.json"
    s2 = json.loads(s2_path.read_text(encoding="utf-8")) if s2_path.is_file() else None
    vbox = (s2 or {}).get("validated_box")
    propagate = bool(vbox and vbox.get("propagate_to_stage4_recommended") is True)
    if requested == "stage2_validated":
        if not vbox:
            raise RuntimeError("--box-source stage2_validated requested but stage2_manifest.json has no validated_box "
                               "(Stage 2 missing, skipped (apo) or gate failed)")
        resolved, reason = "stage2_validated", "explicitly requested"
    elif requested == "stage1":
        resolved, reason = "stage1", "explicitly requested"
    else:
        if propagate:
            resolved, reason = "stage2_validated", "auto: validated_box.propagate_to_stage4_recommended == True"
        else:
            resolved = "stage1"
            reason = ("auto: stage2_manifest.json missing" if s2 is None else
                      "auto: validated_box absent (gate failed or apo)" if not vbox else
                      "auto: propagate_to_stage4_recommended == False")
    box = vbox if resolved == "stage2_validated" else s1["docking_box"]
    center = [float(box[f"center_{a}"]) for a in "xyz"]
    size = [float(box[f"size_{a}"]) for a in "xyz"]
    return {"requested": requested, "resolved": resolved, "reason": reason, "center": center, "size": size,
            "volume_A3": float(np.prod(size)),
            "stage2_gate_passed": None if s2 is None else s2.get("gate_passed"),
            "stage2_propagate_recommended": propagate if s2 is not None else None,
            "stage2_manifest": str(s2_path) if s2 is not None else None,
            "stage1_box": {k: s1["docking_box"].get(k) for k in
                           ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z")}}


# ═════════════════════════════ Target runner ═════════════════════════════
def run_stage4_for_target(pdb_id: str, workspace_dir: Path, exhaustiveness: int = 8, rrf_k: int = 60,
                          seed: int = 42, box_source: str = "auto", workers: int = 0, skip_existing: bool = False,
                          vinardo_mode: str = "score", export_poses: bool = True, n_poses: int = 5,
                          force_pairwise_ad4: bool = False) -> dict:
    t0 = time.time()
    ws = Path(workspace_dir).resolve()
    s1 = json.loads((ws / "stage1_manifest.json").read_text(encoding="utf-8"))
    s3 = json.loads((ws / "stage3_manifest.json").read_text(encoding="utf-8"))
    box = resolve_box(ws, s1, box_source)
    receptor = Path(s1["files"]["receptor_pdbqt"])
    min_rec = Path(s1["files"]["minimized_receptor_pdb"])
    ligs = s3["ligands"]
    workers = workers if workers > 0 else max(1, os.cpu_count() or 1)
    workers = max(1, min(workers, len(ligs)))

    s4 = ws / "04_Stage4_Consensus_Docking"
    cache_dir = s4 / "cache"
    for d in (s4, cache_dir, s4 / "docked_poses_pdbqt", s4 / "docked_poses_sdf", s4 / "docked_complexes_pdb"):
        d.mkdir(parents=True, exist_ok=True)

    # AD4 mode: native maps or explicitly-labelled pairwise fallback (never silent)
    ad4_info = {"mode": AD4_PAIRWISE, "autogrid4_on_path": bool(shutil.which("autogrid4")), "native_attempt": None}
    ad4_maps = None
    if force_pairwise_ad4:
        ad4_info["native_attempt"] = "skipped (--force-pairwise-ad4)"
    else:
        res = build_native_ad4_maps(receptor, [l["pdbqt_path"] for l in ligs], box["center"], box["size"], s4 / "ad4_maps")
        ad4_info["native_attempt"] = res
        if res["ok"]:
            ad4_info["mode"], ad4_maps = AD4_NATIVE, res["prefix"]

    # Vina maps once per target (workers load them; docking objects stay per-ligand for seed determinism)
    vina_prefix = None
    try:
        from vina import Vina
        vv = Vina(sf_name="vina", cpu=1, seed=seed, verbosity=0)
        vv.set_receptor(str(receptor))
        vv.compute_vina_maps(center=box["center"], box_size=box["size"])
        (s4 / "vina_maps").mkdir(exist_ok=True)
        vina_prefix = str(s4 / "vina_maps" / "receptor")
        vv.write_maps(vina_prefix)
    except Exception:  # noqa: BLE001
        vina_prefix = None  # workers fall back to per-ligand compute_vina_maps

    rec_sha = _sha1_file(receptor)
    cfg = {"receptor_pdbqt": str(receptor), "min_receptor_pdb": str(min_rec), "center": box["center"],
           "size": box["size"], "exhaustiveness": int(exhaustiveness), "seed": int(seed), "n_poses": int(n_poses),
           "ad4_mode": ad4_info["mode"], "ad4_maps_prefix": ad4_maps, "vina_maps_prefix": vina_prefix,
           "vinardo_mode": vinardo_mode, "export_poses": bool(export_poses), "s4_dir": str(s4), "cpu_per_worker": (0 if workers == 1 else 1),
           "cache_dir": str(cache_dir)}
    cfg["ctx_key"] = json.dumps([cfg["receptor_pdbqt"], box["center"], box["size"], cfg["ad4_mode"], ad4_maps, seed])

    def signature(lig: dict) -> str:
        blob = json.dumps({"v": STAGE4_VERSION, "rec": rec_sha, "box": [box["center"], box["size"]],
                           "exh": exhaustiveness, "seed": seed, "np": n_poses, "ad4": ad4_info["mode"],
                           "vin": vinardo_mode, "lig": _sha1_text(Path(lig["pdbqt_path"]).read_text(errors="ignore"))},
                          sort_keys=True)
        return _sha1_text(blob)

    records: Dict[str, dict] = {}
    todo = []
    for lig in ligs:
        sig = signature(lig)
        cpath = cache_dir / f"{lig['ligand_id']}.json"
        if skip_existing and cpath.is_file():
            try:
                c = json.loads(cpath.read_text(encoding="utf-8"))
                if c.get("signature") == sig and Path(c["record"].get("top_pose_pdbqt", "")).is_file():
                    c["record"]["from_cache"] = True
                    records[lig["ligand_id"]] = c["record"]
                    continue
            except Exception:  # noqa: BLE001
                pass
        todo.append({"cfg": cfg, "lig": lig, "signature": sig})
    n_cached = len(records)

    if workers == 1 or len(todo) <= 1:
        for t in todo:
            records[t["lig"]["ligand_id"]] = screen_one_ligand(t)
    elif todo:
        with cf.ProcessPoolExecutor(max_workers=workers) as ex:
            for r in ex.map(screen_one_ligand, todo, chunksize=1):
                records[r["ligand_id"]] = r

    # merge Stage 3 descriptors (original order), then consensus
    rows = []
    for lig in ligs:
        r = records[lig["ligand_id"]]
        rows.append({**lig, **r})
    manifest = _consensus_and_report(pdb_id, ws, s4, rows, ad4_info, box, cfg, s3, rrf_k, workers, n_cached,
                                     exhaustiveness, seed, vinardo_mode, t0)
    return manifest


def _consensus_and_report(pdb_id, ws, s4, rows, ad4_info, box, cfg, s3, rrf_k, workers, n_cached,
                          exhaustiveness, seed, vinardo_mode, t0) -> dict:
    ok = [r for r in rows if not r["scoring_failed"] and all(r.get(f"score_{k}") is not None for k in SCORE_KEYS)]
    ok_ids = {id(r) for r in ok}
    for r in rows:
        if id(r) not in ok_ids:
            r["scoring_failed"] = True
    failed = [r for r in rows if r["scoring_failed"]]
    n = len(ok)
    labels = np.array([1 if r["role"] == "ACTIVE" else 0 for r in ok], int)

    z_cols, rank_cols = {}, {}
    for k in SCORE_KEYS:
        vals = np.array([r[f"score_{k}"] for r in ok], float)
        sd = float(vals.std(ddof=0)) if n else 0.0
        z = (vals - vals.mean()) / sd if sd > 1e-12 else np.zeros(n)
        rk = rankdata(vals, method="average")  # 1 = most negative (best); ties averaged
        z_cols[k], rank_cols[k] = z, rk
        for r, zi, ri in zip(ok, z, rk):
            r[f"z_{k}"], r[f"rank_{k}"] = float(zi), float(ri)
    for i, r in enumerate(ok):
        r["rrf_score"] = float(sum(1.0 / (rrf_k + rank_cols[k][i]) for k in SCORE_KEYS))
        r["mean_z_score"] = float(np.mean([z_cols[k][i] for k in SCORE_KEYS]))      # lower = better
        r["raw_mean_score"] = float(np.mean([r[f"score_{k}"] for k in SCORE_KEYS]))  # lower = better (sensitivity only)
    if n:
        for key, rkey, sign in (("rrf_score", "rank_rrf", -1.0), ("mean_z_score", "rank_zscore", 1.0),
                                ("raw_mean_score", "rank_raw_mean", 1.0)):
            rk = rankdata(sign * np.array([r[key] for r in ok]), method="average")
            for r, v in zip(ok, rk):
                r[rkey] = float(v)
    # deterministic ordinal order from full-precision floats (RRF desc, mean-Z asc, Vina asc, id)
    ok.sort(key=lambda r: (-r["rrf_score"], r["mean_z_score"], r["score_vina"], r["ligand_id"]))
    for i, r in enumerate(ok, 1):
        r["consensus_rank"] = i

    # ── metrics from the same full-precision arrays ──
    methods = {
        "vina": [-r["score_vina"] for r in ok], "vinardo": [-r["score_vinardo"] for r in ok],
        "ad4": [-r["score_ad4"] for r in ok], "zscore": [-r["mean_z_score"] for r in ok],
        "rrf": [r["rrf_score"] for r in ok], "raw_mean": [-r["raw_mean_score"] for r in ok],
    }
    lab = [1 if r["role"] == "ACTIVE" else 0 for r in ok]
    metrics = {k: full_metrics(v, lab) for k, v in methods.items()} if n else {}

    # ── ligand-only baselines (R1 #1), same ligand set as the scoring comparison ──
    baselines = {}
    for d in BASELINE_DESCRIPTORS:
        vals = np.array([float(r.get(d, np.nan)) for r in ok], float)
        if not n or np.isnan(vals).any():
            baselines[d] = {"roc_auc": None, "note": "descriptor missing in stage3_manifest"}
            continue
        a = roc_auc(vals, np.asarray(lab, int))
        baselines[d] = {"roc_auc": a, "roc_auc_orientation": "higher descriptor value => predicted active",
                        "roc_auc_best_orientation": None if a is None else max(a, 1.0 - a),
                        "best_orientation": None if a is None else ("higher=active" if a >= 0.5 else "lower=active"),
                        "n_unique_values": int(len(np.unique(vals)))}
    base_best = max((b["roc_auc_best_orientation"] for b in baselines.values()
                     if b.get("roc_auc_best_orientation") is not None), default=None)
    base_best_name = next((k for k, b in baselines.items() if b.get("roc_auc_best_orientation") == base_best), None)

    comparison = None
    if metrics and metrics["vina"]["roc_auc"] is not None:
        ind = {k: metrics[k]["roc_auc"] for k in SCORE_KEYS}
        best_ind = max(ind, key=lambda k: ind[k])
        comparison = {"strongest_individual": best_ind, "strongest_individual_roc_auc": ind[best_ind],
                      "zscore_roc_auc": metrics["zscore"]["roc_auc"], "rrf_roc_auc": metrics["rrf"]["roc_auc"],
                      "zscore_minus_best_individual": metrics["zscore"]["roc_auc"] - ind[best_ind],
                      "rrf_minus_best_individual": metrics["rrf"]["roc_auc"] - ind[best_ind],
                      "consensus_beats_best_individual": bool(max(metrics["zscore"]["roc_auc"], metrics["rrf"]["roc_auc"]) > ind[best_ind]),
                      "strongest_ligand_only_baseline": base_best_name,
                      "strongest_ligand_only_roc_auc_best_orientation": base_best,
                      "best_docking_minus_best_ligand_only": None if base_best is None else
                      max(v for v in [*ind.values(), metrics["zscore"]["roc_auc"], metrics["rrf"]["roc_auc"]]) - base_best,
                      "note": f"n={n} ligands ({int(labels.sum())} actives): differences are descriptive, not significant."}

    # ── AD4 provenance log (atom typing / charges / desolvation) ──
    rec_atoms = parse_pdbqt_atoms(Path(cfg["receptor_pdbqt"]).read_text(errors="ignore"), True)
    ligand_types: Dict[str, int] = {}
    for r in ok:
        if r.get("top_pose_pdbqt"):
            for a in parse_pdbqt_atoms(Path(r["top_pose_pdbqt"]).read_text(errors="ignore"), True):
                ligand_types[a["ad_type"]] = ligand_types.get(a["ad_type"], 0) + 1
    rtypes: Dict[str, int] = {}
    for a in rec_atoms:
        rtypes[a["ad_type"]] = rtypes.get(a["ad_type"], 0) + 1
    compilers: Dict[str, int] = {}
    for r in rows:
        compilers[str(r.get("pdbqt_compiler"))] = compilers.get(str(r.get("pdbqt_compiler")), 0) + 1
    qs = np.array([a["q"] for a in rec_atoms], float)
    ad4_log = {
        "scoring_function_label": ad4_info["mode"],
        "native_grid_maps_used": ad4_info["mode"] == AD4_NATIVE,
        "autogrid4_on_path": ad4_info["autogrid4_on_path"],
        "native_attempt": ad4_info["native_attempt"],
        "atom_typing": {"scheme": "AutoDock4 atom types as written in the PDBQT type column (not re-typed in Stage 4)",
                        "receptor_type_counts": rtypes, "ligand_pose_type_counts": ligand_types},
        "partial_charges": {"source": "read verbatim from PDBQT charge column (Stage 4 does not recompute charges)",
                            "ligand_pdbqt_compilers_from_stage3": compilers,
                            "note": "Charges are Gasteiger only if the recorded compiler assigned Gasteiger charges.",
                            "receptor_charge_sum": float(qs.sum()) if qs.size else None,
                            "receptor_charge_min_max": [float(qs.min()), float(qs.max())] if qs.size else None},
        "desolvation": None if ad4_info["mode"] == AD4_NATIVE else
        {"model": "Gaussian, sigma=3.6 A, pairwise within 8 A: (S_i*V_j + S_j*V_i)*exp(-r^2/2sigma^2)",
         "S_i": "ASP_i + 0.01097*|q_i|", "qsolpar": AD4_QSOLPAR, "ASP_and_volume_by_type": AD4_SOLV_ASP_VOL},
        "pairwise_terms": None if ad4_info["mode"] == AD4_NATIVE else
        {"weights": AD4_WEIGHTS, "vdw": "12-6 LJ (<=6 A), clamp 1.5", "hbond": "12-10, r_eq=1.90 A, eps=5.0 (<=6 A)",
         "elec": "Mehler-Solmajer eps(r), 332.0636*qi*qj/(r*eps(r))", "torsion": "0.2983 * TORSDOF (from pose PDBQT)",
         "vdw_parameters": AD4_VDW_REQ_EPS},
    }

    # ── CSV (full precision; display rounding happens only in the notebook/print layer) ──
    csv_path = s4 / "consensus_docking_ranking.csv"
    fields = ["consensus_rank", "ligand_id", "name", "role", "scoring_failed", "ad4_method", "score_vina",
              "score_vinardo", "score_ad4", "rank_vina", "rank_vinardo", "rank_ad4", "z_vina", "z_vinardo", "z_ad4",
              "mean_z_score", "rank_zscore", "rrf_score", "rank_rrf", "raw_mean_score", "rank_raw_mean",
              "ad4_vdw_hbond", "ad4_elec", "ad4_desolv", "ad4_torsion", "failed_scores", "error", "experimental_potency"]
    out_rows = ok + sorted(failed, key=lambda r: r["ligand_id"])
    with open(csv_path, "w", newline="", encoding="utf-8") as fc:
        w = csv.DictWriter(fc, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in out_rows:
            w.writerow({**{k: ("" if r.get(k) is None else (repr(r[k]) if isinstance(r.get(k), float) else r.get(k)))
                           for k in fields}, "failed_scores": ";".join(r.get("failed_scores", []))})

    top1 = ok[0] if ok else None
    manifest = {
        "stage": 4, "version": STAGE4_VERSION, "status": "COMPLETED" if ok else "FAILED_NO_SCORED_LIGANDS",
        "pdb_id": pdb_id.upper(),
        "architecture": {
            "statement": "Single Vina search engine; Vina, Vinardo and AD4 are three scoring functions evaluated "
                         "on the SAME Vina-generated top pose (rescoring in a unified framework, not three "
                         "independent docking engines).",
            "pose_generator": "AutoDock Vina (global Monte-Carlo + BFGS)", "pose_used_for_rescoring": "Vina top-1 pose",
            "vinardo_mode": vinardo_mode, "ad4_method": ad4_info["mode"],
            "ad4_native_grid_maps_used": ad4_info["mode"] == AD4_NATIVE,
        },
        "ad4_log": ad4_log,
        "box_source": box,
        "settings": {"exhaustiveness": exhaustiveness, "n_poses": cfg["n_poses"], "seed": seed, "rrf_k": rrf_k,
                     "workers": workers, "cpu_per_worker": 1, "seed_policy": "fresh Vina object per ligand, fixed seed "
                     "=> results independent of worker count/order"},
        "consensus": {"zscore": "mean of per-function Z (ddof=0); lower = better; Z=0 if SD<1e-12",
                      "rrf": f"sum 1/({rrf_k}+rank), rank=rankdata(score, method='average')",
                      "raw_mean": "arithmetic mean of raw kcal/mol (sensitivity only: mixes function scales)",
                      "ordinal_tiebreak": "RRF desc, mean-Z asc, Vina asc, ligand_id"},
        "counts": {"total_ligands": len(rows), "scored": n, "scoring_failed": len(failed),
                   "failed_ligand_ids": [r["ligand_id"] for r in failed],
                   "failed_actives": sum(1 for r in failed if r["role"] == "ACTIVE"),
                   "failed_decoys": sum(1 for r in failed if r["role"] != "ACTIVE"),
                   "actives_scored": int(labels.sum()), "decoys_scored": int(n - labels.sum()),
                   "from_cache": n_cached, "newly_computed": len(rows) - n_cached,
                   "policy": "failed ligands are excluded from ranks/metrics and flagged; never imputed as 0.0"},
        "metrics": metrics, "metrics_display_3dp": _disp(metrics),
        "ligand_only_baselines": baselines,
        "consensus_vs_best_individual": comparison,
        "top1": None if not top1 else {k: top1[k] for k in ("ligand_id", "name", "role", "score_vina",
                                                         "score_vinardo", "score_ad4", "rrf_score", "mean_z_score")},
        "runtime_seconds": time.time() - t0,
        "files": {"consensus_ranking_csv": str(csv_path), "cache_dir": str(cfg["cache_dir"]),
                  "docked_poses_sdf_dir": str(s4 / "docked_poses_sdf"),
                  "docked_complexes_pdb_dir": str(s4 / "docked_complexes_pdb")},
        "ranked_ligands": [{k: v for k, v in r.items() if isinstance(v, (str, int, float, bool, list, type(None)))}
                           for r in out_rows],
    }
    (ws / "stage4_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


# ═════════════════════════════ CLI ═════════════════════════════
def main() -> None:
    p = argparse.ArgumentParser(description="AnCore v2.0.0 Stage 4: tri-scoring rescoring of Vina poses")
    p.add_argument("--pdb-id", nargs="+", default=None)
    p.add_argument("--run-all", action="store_true")
    p.add_argument("--out-dir", default="AnCore_v2/workspaces_test")
    p.add_argument("--box-source", choices=["stage1", "stage2_validated", "auto"], default="auto")
    p.add_argument("--exhaustiveness", type=int, default=8)
    p.add_argument("--rrf-k", type=int, default=60)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--workers", type=int, default=0, help="process workers (0 = all CPU cores)")
    p.add_argument("--skip-existing", action="store_true", help="resume: reuse valid per-ligand cache")
    p.add_argument("--vinardo-mode", choices=["score", "optimize"], default="score")
    p.add_argument("--force-pairwise-ad4", action="store_true")
    p.add_argument("--no-export-poses", action="store_true")
    a, _ = p.parse_known_args()
    ids = BENCHMARK_IDS if (a.run_all or not a.pdb_id) else [i.upper() for i in a.pdb_id]
    summary = []
    for pid in ids:
        m = run_stage4_for_target(pid, Path(a.out_dir) / pid, a.exhaustiveness, a.rrf_k, a.seed, a.box_source,
                                  a.workers, a.skip_existing, a.vinardo_mode, not a.no_export_poses,
                                  force_pairwise_ad4=a.force_pairwise_ad4)
        summary.append({"pdb_id": pid, "ad4_method": m["architecture"]["ad4_method"],
                        "box": m["box_source"]["resolved"], "metrics": m["metrics_display_3dp"]})
        print(f"[{pid}] box={m['box_source']['resolved']} ad4={m['architecture']['ad4_method']} "
              f"scored={m['counts']['scored']}/{m['counts']['total_ligands']} "
              f"rrf_auc={m['metrics_display_3dp'].get('rrf', {}).get('roc_auc')}")
    (Path(a.out_dir) / "stage4_suite_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
