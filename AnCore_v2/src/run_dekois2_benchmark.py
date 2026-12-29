"""
AnCore v2.0.0 — 10-Target DEKOIS 2.0 External Benchmark & Ablation Runner (Stages 1-5)
Frozen parameters across all targets (zero re-tuning). Fully resumable per stage.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski
from rdkit.ML.Scoring import Scoring
from sklearn.metrics import average_precision_score, roc_auc_score

PANEL = [
    ("cdk2",      "Kinase (Ser/Thr)"),
    ("p38-alpha", "Kinase (MAPK)"),
    ("thrombin",  "Serine protease"),
    ("hiv1pr",    "Aspartic protease"),
    ("pparg",     "Nuclear receptor"),
    ("ar",        "Nuclear receptor"),
    ("hdac8",     "Metalloenzyme (Zn)"),
    ("pde5",      "Metalloenzyme (Zn/Mg)"),
    ("parp-1",    "Transferase"),
    ("dhfr",      "Oxidoreductase"),
]


def _mol2_to_hetatm_lines(mol2_path: Path, resname: str = "LIG", chain: str = "Z", resseq: int = 999) -> List[str]:
    """Convert DEKOIS 2.0 co-crystal ligand .mol2 to PDB HETATM records (obabel -> RDKit -> TRIPOS parser)."""
    pdb_block = ""
    proc = subprocess.run(
        ["obabel", "-imol2", str(mol2_path), "-opdb"],
        capture_output=True, text=True, check=False,
    )
    if proc.returncode == 0 and proc.stdout.strip():
        pdb_block = proc.stdout

    if not pdb_block.strip():
        try:
            mol = Chem.MolFromMol2File(str(mol2_path), sanitize=False, removeHs=False)
            if mol is not None and mol.GetNumAtoms() > 0:
                pdb_block = Chem.MolToPDBBlock(mol, flavor=4)
        except Exception:
            pdb_block = ""

    out: List[str] = []
    for ln in pdb_block.splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            ln = ln.ljust(80)
            rec = f"HETATM{ln[6:17]}{resname:>3s} {chain:1s}{resseq:4d}    {ln[30:]}"
            out.append(rec.rstrip())

    if not out:
        in_atoms = False
        serial = 1
        for ln in mol2_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = ln.strip()
            if s.startswith("@<TRIPOS>ATOM"):
                in_atoms = True
                continue
            if s.startswith("@<TRIPOS>"):
                in_atoms = False
                continue
            if in_atoms and s:
                parts = s.split()
                if len(parts) >= 6:
                    aname = parts[1][:4]
                    x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
                    el = parts[5].split(".")[0].upper()[:2]
                    nf = f" {aname:<3s}" if len(el) == 1 and len(aname) < 4 else f"{aname:<4s}"
                    out.append(f"HETATM{serial:5d} {nf:4s} {resname:>3s} {chain:1s}{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}")
                    serial += 1

    if not out:
        raise RuntimeError(f"No atom records extracted from {mol2_path}")
    return out


def prepare_dekois_inputs(target_dir: Path, work_input_dir: Path) -> Tuple[Path, Path, Dict[str, str]]:
    """Build merged protein+LIG PDB and 3-column ACTIVE/DECOY SMILES file."""
    work_input_dir.mkdir(parents=True, exist_ok=True)
    prot_pdb = next((target_dir / "protein").glob("*_protein.pdb"))
    lig_mol2 = next((target_dir / "protein").glob("*_ligand.mol2"))
    raw_smi = target_dir / "active_decoys.smi"

    merged_pdb = work_input_dir / f"{target_dir.name}_complex.pdb"
    if not merged_pdb.is_file():
        prot_lines = [
            ln for ln in prot_pdb.read_text(encoding="utf-8", errors="ignore").splitlines()
            if not ln.startswith("END")
        ]
        lig_lines = _mol2_to_hetatm_lines(lig_mol2, resname="LIG", chain="Z", resseq=999)
        merged_pdb.write_text("\n".join(prot_lines + ["TER"] + lig_lines + ["END"]) + "\n", encoding="utf-8")

    labeled_smi = work_input_dir / "active_decoys_labeled.smi"
    smiles_map: Dict[str, str] = {}
    out_lines: List[str] = []
    for ln in raw_smi.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = ln.strip().split()
        if len(parts) < 2:
            continue
        smi, lid = parts[0], parts[1]
        role = "DECOY" if lid.upper().startswith("ZINC") else "ACTIVE"
        out_lines.append(f"{smi} {lid} {role}")
        smiles_map[lid] = smi
    labeled_smi.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return merged_pdb, labeled_smi, smiles_map


def _calc_metrics(y_true: np.ndarray, y_score: np.ndarray, n_boot: int = 1000) -> Dict[str, float]:
    """Compute ROC-AUC (+95% bootstrap CI), PR-AUC, EF1%, EF5%, BEDROC(alpha=20)."""
    mask = np.isfinite(y_score)
    y = y_true[mask].astype(int)
    s = y_score[mask].astype(float)
    n_tot = len(y)
    n_act = int(y.sum())
    if n_tot == 0 or n_act == 0 or n_act == n_tot:
        return {k: float("nan") for k in ("n", "n_act", "roc_auc", "roc_ci_lo", "roc_ci_hi", "pr_auc", "ef1", "ef5", "bedroc20")}

    roc = float(roc_auc_score(y, s))
    pr = float(average_precision_score(y, s))

    order = np.argsort(-s, kind="mergesort")
    y_ord = y[order]
    base_rate = n_act / n_tot
    ef1 = float((y_ord[:max(1, int(round(0.01 * n_tot)))].mean()) / base_rate)
    ef5 = float((y_ord[:max(1, int(round(0.05 * n_tot)))].mean()) / base_rate)
    bedroc = float(Scoring.CalcBEDROC([[int(v)] for v in y_ord], 0, 20.0))

    # Stratified bootstrap 95% CI for ROC-AUC
    rng = np.random.default_rng(42)
    pos_s = s[y == 1]
    neg_s = s[y == 0]
    boots = []
    for _ in range(n_boot):
        bp = rng.choice(pos_s, size=len(pos_s), replace=True)
        bn = rng.choice(neg_s, size=len(neg_s), replace=True)
        by = np.concatenate([np.ones(len(bp)), np.zeros(len(bn))])
        bs = np.concatenate([bp, bn])
        boots.append(roc_auc_score(by, bs))
    ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
    return {
        "n": int(n_tot), "n_act": n_act,
        "roc_auc": roc, "roc_ci_lo": float(ci_lo), "roc_ci_hi": float(ci_hi),
        "pr_auc": pr, "ef1": ef1, "ef5": ef5, "bedroc20": bedroc,
    }


def evaluate_target(target_name: str, family: str, ws: Path, smiles_map: Dict[str, str]) -> List[dict]:
    """Evaluate all Stage 4/5 scorers + ligand-only property baselines for one target."""
    s4_csv = ws / "04_Stage4_Tri_Screening" / "consensus_docking_ranking.csv"
    if not s4_csv.is_file():
        s4_csv = next(ws.glob("04_*/consensus_docking_ranking.csv"))
    df = pd.read_csv(s4_csv)

    s5_files = list(ws.glob("05_*/interaction_fingerprints.csv"))
    if s5_files:
        df5 = pd.read_csv(s5_files[0])[["ligand_id", "ifp_tanimoto_to_cocrystal"]]
        df = df.merge(df5, on="ligand_id", how="left")
    else:
        df["ifp_tanimoto_to_cocrystal"] = np.nan

    y = (df["role"].astype(str).str.upper() == "ACTIVE").astype(int).to_numpy()

    # Structure-based scorer ablation (higher = better active prediction)
    scorers: Dict[str, np.ndarray] = {
        "Vina":         -pd.to_numeric(df["score_vina"], errors="coerce").to_numpy(),
        "Vinardo":      -pd.to_numeric(df["score_vinardo"], errors="coerce").to_numpy(),
        "AD4":          -pd.to_numeric(df["score_ad4"], errors="coerce").to_numpy(),
        "RawMean":      -pd.to_numeric(df["raw_mean_score"], errors="coerce").to_numpy(),
        "ZScore":       -pd.to_numeric(df["mean_z_score"], errors="coerce").to_numpy(),
        "RRF":           pd.to_numeric(df["rrf_score"], errors="coerce").to_numpy(),
        "IFP_Tanimoto":  pd.to_numeric(df["ifp_tanimoto_to_cocrystal"], errors="coerce").to_numpy(),
    }
    # Rank-normalized RRF + IFP blend
    r_rrf = pd.Series(scorers["RRF"]).rank(pct=True).to_numpy()
    r_ifp = pd.Series(scorers["IFP_Tanimoto"]).rank(pct=True).fillna(0.5).to_numpy()
    scorers["RRF_plus_IFP"] = 0.7 * r_rrf + 0.3 * r_ifp

    # Ligand-only property baselines (Reviewer 1 & 2 decoy-bias control)
    props = {"Baseline_MW": [], "Baseline_LogP": [], "Baseline_TPSA": [], "Baseline_HeavyAtoms": [], "Baseline_RotBonds": []}
    for lid in df["ligand_id"].astype(str):
        smi = smiles_map.get(lid, "")
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            for k in props:
                props[k].append(np.nan)
        else:
            props["Baseline_MW"].append(Descriptors.MolWt(mol))
            props["Baseline_LogP"].append(Descriptors.MolLogP(mol))
            props["Baseline_TPSA"].append(Descriptors.TPSA(mol))
            props["Baseline_HeavyAtoms"].append(float(mol.GetNumHeavyAtoms()))
            props["Baseline_RotBonds"].append(float(Lipinski.NumRotatableBonds(mol)))
    for k, vals in props.items():
        scorers[k] = np.asarray(vals, dtype=float)

    rows = []
    for method, scores in scorers.items():
        m = _calc_metrics(y, scores)
        rows.append({"target": target_name, "family": family, "method": method, **m})
    return rows


def run_dekois2_panel(
    targets: Optional[List[str]] = None,
    exhaustiveness: int = 8,
    workers: int = 0,
    run_stage2: bool = True,
) -> pd.DataFrame:
    """Run frozen Stages 1-5 on selected DEKOIS 2.0 targets and save metrics CSVs."""
    root = Path.cwd()
    v2_src = root / "AnCore_v2" / "src"
    if str(v2_src) not in sys.path:
        sys.path.insert(0, str(v2_src))

    import stage1_target_prep as s1
    import stage2_redock_gate as s2
    import stage3_ligand_prep as s3
    import stage4_tri_screening as s4
    import stage5_interaction_fingerprints as s5

    extract_dir = root / "AnCore_v2" / "dekois2_data" / "extracted"
    bench_root = root / "AnCore_v2" / "benchmarks_dekois2"
    bench_root.mkdir(parents=True, exist_ok=True)

    selected = [(t, fam) for t, fam in PANEL if (targets is None or t in targets)]
    all_rows: List[dict] = []

    for idx, (tname, family) in enumerate(selected, start=1):
        t0 = time.time()
        tag = tname.upper().replace("-", "_")
        ws = bench_root / tag
        tdir = next(p.parent for p in extract_dir.rglob("protein") if p.parent.name.lower() == tname)

        print(f"\n[{idx}/{len(selected)}] === {tag} ({family}) ===")
        merged_pdb, labeled_smi, smiles_map = prepare_dekois_inputs(tdir, ws / "00_Inputs")

        # Stage 1 (skip if manifest already exists)
        if not (ws / "stage1_manifest.json").is_file() and not list(ws.glob("01_*/stage1_manifest.json")):
            print("  -> Stage 1: Target Prep (keep_metals=True)...")
            s1.run_stage1_for_target(
                pdb_id=tag, workspace_dir=ws, local_pdb=merged_pdb,
                preferred_ligand="LIG", keep_metals=True, keep_interface_chains=True, ph=7.4,
            )
        else:
            print("  -> Stage 1: cached (skipped)")

        # Stage 2 (Redock Gate — non-fatal if crystal ligand has unusual atom types)
        if run_stage2 and not (ws / "stage2_manifest.json").is_file() and not list(ws.glob("02_*/stage2_manifest.json")):
            print("  -> Stage 2: Redock Gate...")
            try:
                fn2 = getattr(s2, "run_stage2_for_target", None) or getattr(s2, "run_stage2_redock_gate")
                m2 = fn2(pdb_id=tag, workspace_dir=ws)
                print(f"     Stage 2 RMSD/status: {m2.get('top_rmsd_A', 'N/A')} | {m2.get('status', 'OK')}")
            except Exception as exc:
                print(f"     Stage 2 note (continuing): {exc}")
        elif run_stage2:
            print("  -> Stage 2: cached (skipped)")

        # Stage 3 (Ligand Prep from SMILES at pH 7.4)
        if not (ws / "stage3_manifest.json").is_file() and not list(ws.glob("03_*/stage3_manifest.json")):
            print("  -> Stage 3: Ligand Prep (pH 7.4, seed=42)...")
            s3.run_stage3_for_target(
                pdb_id=tag, workspace_dir=ws, smiles_file=labeled_smi, seed=42, ph=7.4, workers=workers,
            )
        else:
            print("  -> Stage 3: cached (skipped)")

        # Stage 4 (Tri-Scoring Consensus Docking — skip_existing=True resumes cleanly)
        if not list(ws.glob("04_*/consensus_docking_ranking.csv")):
            print(f"  -> Stage 4: Tri-Scoring Consensus Docking (exhaustiveness={exhaustiveness})...")
            s4.run_stage4_for_target(
                pdb_id=tag, workspace_dir=ws,
                exhaustiveness=exhaustiveness, rrf_k=60, seed=42,
                workers=workers, skip_existing=True, export_poses=True, n_poses=5,
            )
        else:
            print("  -> Stage 4: cached (skipped)")

        # Stage 5 (Interaction Fingerprints)
        if not list(ws.glob("05_*/interaction_fingerprints.csv")):
            print("  -> Stage 5: Interaction Fingerprints...")
            s5.run_stage5_for_target(pdb_id=tag, workspace_dir=ws, top_n=0)
        else:
            print("  -> Stage 5: cached (skipped)")

        rows = evaluate_target(tag, family, ws, smiles_map)
        all_rows.extend(rows)

        # Save incremental results after every target so nothing is ever lost
        df_all = pd.DataFrame(all_rows)
        df_all.to_csv(bench_root / "dekois2_metrics_per_target.csv", index=False)

        sub = df_all[(df_all["target"] == tag) & (df_all["method"].isin(["Vina", "Vinardo", "AD4", "ZScore", "RRF", "IFP_Tanimoto", "Baseline_MW"]))]
        print(f"  Completed {tag} in {(time.time() - t0) / 60:.1f} min:")
        print(sub[["method", "roc_auc", "ef1", "ef5", "bedroc20"]].to_string(index=False))

    df_all = pd.DataFrame(all_rows)
    summary = (
        df_all.groupby("method", as_index=False)[["roc_auc", "pr_auc", "ef1", "ef5", "bedroc20"]]
        .agg(["mean", "std"])
    )
    summary.columns = ["_".join(c).strip("_") for c in summary.columns]
    summary.to_csv(bench_root / "dekois2_ablation_summary.csv", index=False)
    print(f"\nSaved per-target & ablation summaries to: {bench_root}")
    return df_all
