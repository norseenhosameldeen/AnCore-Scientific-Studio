#!/usr/bin/env python3
"""
======================================================================================
ANCORE SCIENTIFIC STUDIO v2.0.0 - STAGE 5: ANGLE-RESOLVED 3D INTERACTION FINGERPRINTS
======================================================================================
Changes vs v1.2 (see stage5_manifest.json -> "cutoff_table" for the machine-readable table):

  Interaction              Geometric criterion (all logged in the manifest)
  -----------------------  ---------------------------------------------------------------
  Hydrogen bond            heavy-atom D...A <= 3.5 A AND D-H...A >= 120 deg when polar H are
                           present (ligand PDBQT HD / receptor PDBQT HD). If the donor molecule
                           carries no polar H the contact is kept distance-only and FLAGGED
                           (geometry_mode = distance_only_fallback).
  Salt bridge / ionic      oppositely charged heavy atoms <= 4.0 A (pH 7.4 formal charges:
                           ligand from the Stage 4 docked SDF = Stage 3 protonated template;
                           receptor ASP/GLU(-), LYS/ARG/HIP(+)).
  Hydrophobic              non-polar C...C <= 4.0 A (C with no N/O/S/P neighbour <= 1.75 A).
  Pi-pi stacking           ring centroids <= 5.5 A; plane angle <= 30 deg = parallel,
                           60-90 deg = T-shaped (30-60 deg = intermediate, not counted).
  Pi-cation                cation...ring centroid <= 5.0 A, cation within 30 deg of ring normal.
  Halogen bond             C-X...O/N/S (X = Cl/Br/I) <= 3.5 A, C-X...A angle >= 120 deg.
  Metal coordination       ligand N/O/S ... retained metal <= 2.8 A (ZN, MG, FE, CA, ...).
  Water bridge             retained HOH (Stage 1) within 3.5 A of a ligand N/O AND a receptor
                           N/O (distance-only: crystallographic waters carry no H).

Multi-chain labels are always `Chain:ResNameResSeq` (e.g. `C:Trp120`) so inter-subunit
contacts of the 1STP tetramer never collide. IFP bits are residue-level
`Chain:ResNameResSeq:InteractionType`; T_IFP is the exact binary Tanimoto |A&B| / |A|B|.

Apo targets (stage1_manifest is_apo == True): reference Tanimoto is skipped cleanly
(ifp_tanimoto_to_cocrystal = None). `--top-n N` limits to the N best consensus-ranked
scored ligands (0 = all); `scoring_failed` ligands from Stage 4 are always skipped.

Outputs (per target, in <out-dir>/<PDB>/05_Stage5_Interaction_Fingerprints/):
  interaction_fingerprints.csv, interaction_contacts.csv, residue_contact_frequency.csv
and <out-dir>/<PDB>/stage5_manifest.json.

Usage:
  python3 AnCore_v2/src/stage5_interaction_fingerprints.py --run-all
  python3 AnCore_v2/src/stage5_interaction_fingerprints.py --pdb-id 1STP --top-n 50
======================================================================================
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
from scipy.spatial import cKDTree

STAGE5_VERSION = "2.0.0"
DEFAULT_BENCHMARK_SUITE = ["1IEP", "3ERT", "1UYG", "1M17", "1STP"]

CUTOFFS = {
    "hydrogen_bond": {"donor_acceptor_heavy_atom_A_max": 3.5, "d_h_a_angle_deg_min": 120.0,
                      "donor_acceptor_A_min": 2.2,
                      "fallback": "distance-only (flagged geometry_mode=distance_only_fallback) when donor molecule has no polar H"},
    "salt_bridge": {"charged_heavy_atoms_A_max": 4.0, "charge_model": "pH 7.4 formal charges"},
    "hydrophobic": {"nonpolar_C_C_A_max": 4.0, "nonpolar_C_definition": "no N/O/S/P neighbour within 1.75 A"},
    "pi_pi_stacking": {"centroid_A_max": 5.5, "parallel_plane_angle_deg_max": 30.0,
                       "t_shaped_plane_angle_deg_range": [60.0, 90.0],
                       "intermediate_30_60_deg": "not counted"},
    "pi_cation": {"cation_ring_centroid_A_max": 5.0, "cation_to_ring_normal_angle_deg_max": 30.0},
    "halogen_bond": {"C_X_to_acceptor_A_max": 3.5, "C_X_A_angle_deg_min": 120.0,
                     "halogens": ["CL", "BR", "I"], "acceptors": ["O", "N", "S"]},
    "metal_coordination": {"ligand_N_O_S_to_metal_A_max": 2.8, "A_min": 1.6},
    "water_bridge": {"water_O_to_ligand_N_O_A_max": 3.5, "water_O_to_receptor_N_O_A_max": 3.5, "A_min": 2.3,
                     "geometry_mode": "distance_only (waters have no H coordinates)"},
    "ring_detection": {"ring_sizes": [5, 6], "planarity_rms_A_max": 0.15,
                       "bond_perception": "covalent radii sum + 0.40 A"},
}

INTERACTION_TYPES = ["HBond", "SaltBridge", "Hydrophobic", "PiStacking", "PiCation", "Halogen",
                     "MetalCoord", "WaterBridge"]

METAL_RESNAMES = {"ZN", "MG", "MN", "FE", "FE2", "CA", "CU", "CU1", "CO", "NI", "CD", "K", "HG", "NA+"}
METAL_ELEMENTS = {"ZN", "MG", "MN", "FE", "CA", "CU", "CO", "NI", "CD", "K", "HG"}
WATER_RESNAMES = {"HOH", "WAT", "H2O", "TIP3", "SOL"}
COV_RADII = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57, "CL": 1.02, "BR": 1.20, "I": 1.39}

AROMATIC_RINGS = {
    "PHE": [("CG", "CD1", "CE1", "CZ", "CE2", "CD2")],
    "TYR": [("CG", "CD1", "CE1", "CZ", "CE2", "CD2")],
    "TRP": [("CG", "CD1", "NE1", "CE2", "CD2"), ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3")],
    "HIS": [("CG", "ND1", "CE1", "NE2", "CD2")], "HID": [("CG", "ND1", "CE1", "NE2", "CD2")],
    "HIE": [("CG", "ND1", "CE1", "NE2", "CD2")], "HIP": [("CG", "ND1", "CE1", "NE2", "CD2")],
}
NEG_ATOMS = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}
POS_ATOMS = {"LYS": {"NZ"}, "ARG": {"NH1", "NH2", "NE"}, "HIP": {"ND1", "NE2"}}
PICATION_ATOMS = {"LYS": {"NZ"}, "ARG": {"CZ"}, "HIP": {"ND1", "NE2"}}

_AD_EL = {"A": "C", "C": "C", "N": "N", "NA": "N", "OA": "O", "O": "O", "SA": "S", "S": "S", "HD": "H",
          "H": "H", "HS": "H", "P": "P", "F": "F", "I": "I", "CL": "CL", "BR": "BR"}


# --------------------------------------------------------------------------------------
# Parsing
# --------------------------------------------------------------------------------------
def _element(ad_type: str, atom_name: str, pdbqt: bool, el_col: str) -> str:
    if pdbqt and ad_type:
        u = ad_type.upper()
        if u in _AD_EL:
            return _AD_EL[u]
        if u in METAL_ELEMENTS:
            return u
    el = el_col.upper() if el_col else ""
    if not el:
        letters = "".join(c for c in atom_name if c.isalpha()).upper()
        el = letters[:2] if letters.startswith(("CL", "BR", "FE", "ZN", "MG", "MN")) else (letters[:1] or "C")
    return "H" if el == "D" else el


def parse_atoms(path: Path, pdbqt: bool) -> List[dict]:
    atoms: List[dict] = []
    if path is None or not Path(path).is_file():
        return atoms
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                res_seq = int(line[22:26])
            except ValueError:
                continue
            ad = line[76:79].strip() if pdbqt else ""
            q = 0.0
            if pdbqt:
                try:
                    q = float(line[66:76])
                except ValueError:
                    q = 0.0
            name = line[12:16].strip()
            atoms.append({
                "record": line[:6].strip(), "name": name, "res_name": line[17:20].strip().upper(),
                "chain": line[21:22].strip() or "A", "res_seq": res_seq, "icode": line[26:27].strip(),
                "xyz": xyz, "ad_type": ad, "q": q,
                "element": _element(ad, name, pdbqt, "" if pdbqt else (line[76:78].strip() if len(line) >= 78 else "")),
            })
    return atoms


def res_label(chain: str, res_name: str, res_seq: int, icode: str = "") -> str:
    """Chain:ResNameResSeq, e.g. C:Trp120 (chain always present)."""
    return f"{chain}:{res_name.capitalize()}{res_seq}{icode}"


def read_sdf_charges(sdf_path: Optional[Path]) -> Optional[List[Tuple[np.ndarray, str, int]]]:
    """Heavy-atom (xyz, element, formal charge) from a V2000 SDF; None if unreadable."""
    if not sdf_path or not Path(sdf_path).is_file():
        return None
    try:
        lines = Path(sdf_path).read_text(encoding="utf-8", errors="ignore").splitlines()
        if "V3000" in lines[3]:
            return None
        n_at = int(lines[3][0:3])
        code = {1: 3, 2: 2, 3: 1, 5: -1, 6: -2, 7: -3}
        recs = []
        for k in range(n_at):
            l = lines[4 + k]
            recs.append([np.array([float(l[0:10]), float(l[10:20]), float(l[20:30])]), l[31:34].strip().upper(),
                         code.get(int(l[36:39] or 0), 0)])
        chg_lines = [l for l in lines if l.startswith("M  CHG")]
        if chg_lines:
            for r in recs:
                r[2] = 0
            for l in chg_lines:
                tok = l.split()
                for a, c in zip(tok[3::2], tok[4::2]):
                    recs[int(a) - 1][2] = int(c)
        return [(r[0], r[1], r[2]) for r in recs if r[1] not in ("H", "D")]
    except Exception:  # noqa: BLE001
        return None


# --------------------------------------------------------------------------------------
# Molecule model (receptor or ligand)
# --------------------------------------------------------------------------------------
class Mol:
    def __init__(self, atoms: List[dict], is_receptor: bool = False):
        heavy = [a for a in atoms if a["element"] != "H"]
        hyd = [a for a in atoms if a["element"] == "H"]
        self.atoms = heavy
        self.n = len(heavy)
        self.xyz = np.array([a["xyz"] for a in heavy], float).reshape(-1, 3)
        self.el = [a["element"] for a in heavy]
        self.ad = [a["ad_type"].upper() for a in heavy]
        self.name = [a["name"] for a in heavy]
        self.is_receptor = is_receptor
        self.tree = cKDTree(self.xyz) if self.n else None
        self.labels = [res_label(a["chain"], a["res_name"], a["res_seq"], a["icode"]) for a in heavy] if is_receptor else None
        # polar hydrogens -> donor heavy atom
        self.h_of: Dict[int, List[np.ndarray]] = {}
        if self.n and hyd:
            hx = np.array([a["xyz"] for a in hyd], float)
            d, idx = self.tree.query(hx, k=1, distance_upper_bound=1.30)
            for h, di, ii in zip(hx, d, idx):
                if np.isfinite(di) and self.el[ii] in ("N", "O", "S"):
                    self.h_of.setdefault(int(ii), []).append(h)
        self.has_polar_h = bool(self.h_of)
        # covalent neighbours
        self.nbrs: List[List[int]] = [[] for _ in range(self.n)]
        if self.n:
            for i, j in self.tree.query_pairs(2.6):
                ri, rj = COV_RADII.get(self.el[i], 0.8), COV_RADII.get(self.el[j], 0.8)
                if 0.4 < np.linalg.norm(self.xyz[i] - self.xyz[j]) <= ri + rj + 0.40:
                    self.nbrs[i].append(j)
                    self.nbrs[j].append(i)
        self.nonpolar_c = []
        for i in range(self.n):
            ok = self.el[i] == "C"
            if ok and self.tree is not None:
                for j in self.tree.query_ball_point(self.xyz[i], 1.75):
                    if j != i and self.el[j] in ("N", "O", "S", "P"):
                        ok = False
                        break
            self.nonpolar_c.append(ok)
        self.charge: Dict[int, int] = {}
        self.rings: List[dict] = []
        self.charge_source = "none"

    # H-bond capabilities -------------------------------------------------------------
    def acceptor_cap(self, i: int) -> bool:
        if self.ad[i]:
            return self.ad[i] in ("OA", "NA", "SA")
        if self.el[i] == "O":
            return True
        return self.el[i] in ("N", "S") and i not in self.h_of

    def donor_cap_fallback(self, i: int) -> bool:
        return self.el[i] in ("N", "O")


def _plane(xyz: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
    c = xyz.mean(axis=0)
    _, s, vt = np.linalg.svd(xyz - c)
    n = vt[-1]
    rms = float(np.sqrt(np.mean(((xyz - c) @ n) ** 2)))
    return c, n / np.linalg.norm(n), rms


def attach_receptor_features(rec: Mol) -> None:
    """Rings (PHE/TYR/TRP/HIS), pH 7.4 charges and pi-cation centres from residue topology."""
    res_idx: Dict[tuple, Dict[str, int]] = {}
    for i, a in enumerate(rec.atoms):
        res_idx.setdefault((a["chain"], a["res_seq"], a["icode"], a["res_name"]), {})[a["name"]] = i
    rec.picat: List[int] = []
    for (ch, seq, ic, rn), names in res_idx.items():
        lab = res_label(ch, rn, seq, ic)
        for nm in NEG_ATOMS.get(rn, ()):
            if nm in names:
                rec.charge[names[nm]] = -1
        for nm in POS_ATOMS.get(rn, ()):
            if nm in names:
                rec.charge[names[nm]] = +1
        for nm in PICATION_ATOMS.get(rn, ()):
            if nm in names:
                rec.picat.append(names[nm])
        for ring in AROMATIC_RINGS.get(rn, ()):
            if all(r in names for r in ring):
                ids = [names[r] for r in ring]
                c, n, _ = _plane(rec.xyz[ids])
                rec.rings.append({"atoms": ids, "centroid": c, "normal": n, "label": lab})
    rec.charge_source = "receptor ionizable residues at pH 7.4 (ASP/GLU -, LYS/ARG/HIP +)"


def heuristic_charges(m: Mol) -> Dict[int, int]:
    """Fallback pH 7.4 ligand charges: carboxylate O-, ammonium/amidinium N+ (flagged in manifest)."""
    chg: Dict[int, int] = {}
    for i in range(m.n):
        if m.el[i] == "C":
            os_ = [j for j in m.nbrs[i] if m.el[j] == "O" and len(m.nbrs[j]) == 1 and j not in m.h_of]
            if len(m.nbrs[i]) == 3 and len(os_) == 2:
                for j in os_:
                    chg[j] = -1
            ns = [j for j in m.nbrs[i] if m.el[j] == "N"]
            if len(ns) == 3 and not any(m.el[j] == "O" for j in m.nbrs[i]):
                for j in ns:
                    if j in m.h_of:
                        chg[j] = +1
        if m.el[i] == "N" and len(m.nbrs[i]) + len(m.h_of.get(i, [])) >= 4:
            chg[i] = +1
    return chg


def attach_ligand_features(lig: Mol, sdf_path: Optional[Path]) -> None:
    sdf = read_sdf_charges(sdf_path)
    matched = None
    if sdf and lig.n:
        stree = cKDTree(np.array([s[0] for s in sdf]))
        d, idx = stree.query(lig.xyz, k=1, distance_upper_bound=0.30)
        chg, ok = {}, 0
        for i in range(lig.n):
            if np.isfinite(d[i]) and sdf[idx[i]][1] == lig.el[i]:
                ok += 1
                if sdf[idx[i]][2] != 0:
                    chg[i] = int(sdf[idx[i]][2])
        if ok >= 0.9 * lig.n:
            matched = chg
    if matched is not None:
        lig.charge, lig.charge_source = matched, "stage4_docked_pose_sdf formal charges (Stage 3 pH 7.4 template)"
    else:
        lig.charge, lig.charge_source = heuristic_charges(lig), "heuristic_fallback (no matching SDF)"
    # aromatic rings from geometry (5/6-membered, planar, no aliphatic-typed C)
    seen: Set[frozenset] = set()
    for s in range(lig.n):
        stack = [(s, [s])]
        while stack:
            cur, path = stack.pop()
            for nb in lig.nbrs[cur]:
                if nb == s and len(path) >= 5:
                    seen.add(frozenset(path))
                elif nb > s and nb not in path and len(path) < 6:
                    stack.append((nb, path + [nb]))
    for ring in seen:
        ids = sorted(ring)
        if any(lig.ad[i] == "C" for i in ids) or any(lig.el[i] not in ("C", "N", "O", "S") for i in ids):
            continue
        if lig.ad[ids[0]] and any(lig.ad[i] not in ("A", "NA", "OA", "SA", "N") for i in ids):
            continue
        c, n, rms = _plane(lig.xyz[ids])
        if rms <= CUTOFFS["ring_detection"]["planarity_rms_A_max"]:
            lig.rings.append({"atoms": ids, "centroid": c, "normal": n, "label": "LIG-ring"})


# --------------------------------------------------------------------------------------
# Geometry helpers & interaction detection
# --------------------------------------------------------------------------------------
def angle_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1, v2 = a - b, c - b
    cosv = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosv))))


def _hb_direction(dm: Mol, di: int, am: Mol, ai: int) -> Tuple[str, Optional[float]]:
    """Returns (status, angle); status in accept_angle / accept_fallback / reject_angle / reject."""
    if not am.acceptor_cap(ai):
        return "reject", None
    if dm.has_polar_h:
        hs = dm.h_of.get(di)
        if not hs:
            return "reject", None
        ang = max(angle_deg(dm.xyz[di], h, am.xyz[ai]) for h in hs)
        return ("accept_angle", ang) if ang >= CUTOFFS["hydrogen_bond"]["d_h_a_angle_deg_min"] else ("reject_angle", ang)
    return ("accept_fallback", None) if dm.donor_cap_fallback(di) else ("reject", None)


def analyze_complex(rec: Mol, lig: Mol, waters: List[dict], metals: List[dict]) -> Tuple[List[dict], dict]:
    """All interactions between one ligand pose and the (multi-chain) receptor."""
    best: Dict[Tuple[str, str], dict] = {}
    hb: List[dict] = []
    stats = {"hbond_rejected_by_angle": 0}

    def keep(c: dict) -> None:
        k = (c["receptor_residue"], c["interaction_type"])
        if k not in best or c["distance_A"] < best[k]["distance_A"]:
            best[k] = c

    def mk(t, rl, ra, la, d, ang=None, mode="", detail=""):
        return {"interaction_type": t, "receptor_residue": rl, "receptor_atom": ra, "ligand_atom": la,
                "distance_A": round(float(d), 3), "angle_deg": None if ang is None else round(float(ang), 1),
                "geometry_mode": mode, "detail": detail}

    hbc, sbc, hyc = CUTOFFS["hydrogen_bond"], CUTOFFS["salt_bridge"], CUTOFFS["hydrophobic"]
    if rec.n and lig.n:
        for li, rlist in enumerate(lig.tree.query_ball_tree(rec.tree, 4.0)):
            for ri in rlist:
                d = float(np.linalg.norm(lig.xyz[li] - rec.xyz[ri]))
                rl, ra, la = rec.labels[ri], rec.name[ri], lig.name[li]
                le, re_ = lig.el[li], rec.el[ri]
                if hbc["donor_acceptor_A_min"] <= d <= hbc["donor_acceptor_heavy_atom_A_max"] \
                        and le in ("N", "O", "S") and re_ in ("N", "O", "S"):
                    for role, dm, di, am, ai in (("receptor_donor", rec, ri, lig, li), ("ligand_donor", lig, li, rec, ri)):
                        st, ang = _hb_direction(dm, di, am, ai)
                        if st == "reject_angle":
                            stats["hbond_rejected_by_angle"] += 1
                        elif st.startswith("accept"):
                            hb.append(mk("HBond", rl, ra, la, d, ang,
                                         "angle_filtered" if st == "accept_angle" else "distance_only_fallback", role))
                if d <= sbc["charged_heavy_atoms_A_max"] and rec.charge.get(ri, 0) * lig.charge.get(li, 0) < 0:
                    keep(mk("SaltBridge", rl, ra, la, d, None, "charge_pH7.4", lig.charge_source[:24]))
                if d <= hyc["nonpolar_C_C_A_max"] and rec.nonpolar_c[ri] and lig.nonpolar_c[li]:
                    keep(mk("Hydrophobic", rl, ra, la, d))

        # halogen bonds: ligand C-X ... O/N/S
        xb = CUTOFFS["halogen_bond"]
        for li in range(lig.n):
            if lig.el[li] not in xb["halogens"]:
                continue
            cs = [j for j in lig.nbrs[li] if lig.el[j] == "C"]
            if not cs:
                continue
            for ri in rec.tree.query_ball_point(lig.xyz[li], xb["C_X_to_acceptor_A_max"]):
                if rec.el[ri] in ("O", "N", "S") and rec.acceptor_cap(ri):
                    ang = angle_deg(lig.xyz[cs[0]], lig.xyz[li], rec.xyz[ri])
                    if ang >= xb["C_X_A_angle_deg_min"]:
                        keep(mk("Halogen", rec.labels[ri], rec.name[ri], lig.name[li],
                                np.linalg.norm(lig.xyz[li] - rec.xyz[ri]), ang, "angle_filtered"))

        # pi-pi and pi-cation
        pp, pc = CUTOFFS["pi_pi_stacking"], CUTOFFS["pi_cation"]
        for lr in lig.rings:
            for rr in rec.rings:
                d = float(np.linalg.norm(lr["centroid"] - rr["centroid"]))
                if d <= pp["centroid_A_max"]:
                    pl = math.degrees(math.acos(min(1.0, abs(float(np.dot(lr["normal"], rr["normal"]))))))
                    if pl <= pp["parallel_plane_angle_deg_max"] or pl >= pp["t_shaped_plane_angle_deg_range"][0]:
                        keep(mk("PiStacking", rr["label"], "ring", "ring", d, pl,
                                "parallel" if pl <= 30.0 else "T-shaped"))
            for ri in rec.picat:
                v = rec.xyz[ri] - lr["centroid"]
                d = float(np.linalg.norm(v))
                if d <= pc["cation_ring_centroid_A_max"]:
                    ang = math.degrees(math.acos(min(1.0, abs(float(np.dot(v / d, lr["normal"]))))))
                    if ang <= pc["cation_to_ring_normal_angle_deg_max"]:
                        keep(mk("PiCation", rec.labels[ri], rec.name[ri], "ring", d, ang, "receptor_cation->ligand_ring"))
        for li, q in lig.charge.items():
            if q <= 0:
                continue
            for rr in rec.rings:
                v = lig.xyz[li] - rr["centroid"]
                d = float(np.linalg.norm(v))
                if d <= pc["cation_ring_centroid_A_max"]:
                    ang = math.degrees(math.acos(min(1.0, abs(float(np.dot(v / d, rr["normal"]))))))
                    if ang <= pc["cation_to_ring_normal_angle_deg_max"]:
                        keep(mk("PiCation", rr["label"], "ring", lig.name[li], d, ang, "ligand_cation->receptor_ring"))

        # metal coordination
        mc = CUTOFFS["metal_coordination"]
        for m in metals:
            for li in lig.tree.query_ball_point(m["xyz"], mc["ligand_N_O_S_to_metal_A_max"]):
                d = float(np.linalg.norm(lig.xyz[li] - m["xyz"]))
                if lig.el[li] in ("N", "O", "S") and d >= mc["A_min"]:
                    keep(mk("MetalCoord", m["label"], m["res_name"], lig.name[li], d, None, "distance"))

        # bridging waters
        wb = CUTOFFS["water_bridge"]
        for w in waters:
            l_near = [(float(np.linalg.norm(lig.xyz[i] - w["xyz"])), i)
                      for i in lig.tree.query_ball_point(w["xyz"], wb["water_O_to_ligand_N_O_A_max"])
                      if lig.el[i] in ("N", "O")]
            l_near = [x for x in l_near if x[0] >= wb["A_min"]]
            if not l_near:
                continue
            r_near = [(float(np.linalg.norm(rec.xyz[i] - w["xyz"])), i)
                      for i in rec.tree.query_ball_point(w["xyz"], wb["water_O_to_receptor_N_O_A_max"])
                      if rec.el[i] in ("N", "O")]
            r_near = [x for x in r_near if x[0] >= wb["A_min"]]
            if r_near:
                dl, il = min(l_near)
                partners = sorted({f"{rec.labels[i]}.{rec.name[i]}" for _, i in r_near})
                keep(mk("WaterBridge", w["label"], "O", lig.name[il], dl, None, "distance_only", "via " + ";".join(partners)))

    # per-(residue, ligand atom, receptor atom, role) H-bonds are kept individually
    contacts = hb + list(best.values())
    prio = {t: k for k, t in enumerate(INTERACTION_TYPES)}
    contacts.sort(key=lambda c: (prio[c["interaction_type"]], c["distance_A"]))
    return contacts, stats


def ifp_bits(contacts: List[dict]) -> Set[str]:
    return {f"{c['receptor_residue']}:{c['interaction_type']}" for c in contacts}


def tanimoto(a: Set[str], b: Set[str]) -> Optional[float]:
    u = a | b
    return None if not u else len(a & b) / len(u)


# --------------------------------------------------------------------------------------
# Stage inputs
# --------------------------------------------------------------------------------------
def load_receptor(s1: dict) -> Tuple[Mol, List[dict], List[dict], dict]:
    files = s1.get("files", {})
    min_pdb = Path(files.get("minimized_receptor_pdb", ""))
    pdbqt = Path(files.get("receptor_pdbqt", ""))
    pdb_atoms = parse_atoms(min_pdb, False)
    if pdbqt.is_file():
        atoms, src, fmt = parse_atoms(pdbqt, True), "receptor_pdbqt (polar HD hydrogens)", "pdbqt"
    else:
        atoms, src, fmt = pdb_atoms, "minimized_receptor_pdb", "pdb"
    atoms = [a for a in atoms if a["res_name"] not in WATER_RESNAMES and a["res_name"] not in METAL_RESNAMES]
    rec = Mol(atoms, is_receptor=True)
    attach_receptor_features(rec)

    waters = [{"xyz": np.array(a["xyz"]), "label": res_label(a["chain"], a["res_name"], a["res_seq"], a["icode"])}
              for a in pdb_atoms if a["res_name"] in WATER_RESNAMES and a["element"] == "O"]
    metals = [{"xyz": np.array(a["xyz"]), "res_name": a["res_name"],
               "label": res_label(a["chain"], a["res_name"], a["res_seq"], a["icode"])}
              for a in pdb_atoms if a["res_name"] in METAL_RESNAMES]
    for m in s1.get("retained_metals", []) or []:
        try:
            xyz = np.array([m["x"], m["y"], m["z"]], float)
        except KeyError:
            continue
        if not any(np.linalg.norm(xyz - e["xyz"]) < 0.5 for e in metals):
            metals.append({"xyz": xyz, "res_name": m.get("res_name", "MET"),
                           "label": res_label(m.get("chain_id", "A"), m.get("res_name", "MET"), int(m.get("res_seq", 0)))})
    info = {"receptor_source": src, "receptor_format": fmt, "receptor_heavy_atoms": rec.n,
            "receptor_polar_hydrogens_present": rec.has_polar_h, "receptor_aromatic_rings": len(rec.rings),
            "retained_waters_loaded": len(waters), "retained_metals_loaded": len(metals),
            "chains": sorted({a["chain"] for a in atoms}),
            "hbond_mode_receptor_donors": "angle_filtered" if rec.has_polar_h else "distance_only_fallback"}
    return rec, waters, metals, info


def load_reference(ws: Path, s1: dict) -> Tuple[Optional[Mol], dict]:
    if s1.get("is_apo"):
        return None, {"status": "SKIPPED_APO", "source": None}
    lig_id = s1.get("cocrystal_ligand_id") or "LIG"
    cands = [ws / "02_Stage2_Redocking_Gate" / f"{lig_id}_cocrystal_input.pdbqt"]
    cands += [Path(p) for p in sorted(glob.glob(str(ws / "02_Stage2_Redocking_Gate" / "*cocrystal*.pdbqt")))]
    for p in cands:
        if p.is_file():
            atoms = parse_atoms(p, True)
            if atoms:
                m = Mol(atoms)
                attach_ligand_features(m, None)
                return m, {"status": "OK", "source": str(p), "ligand_id": lig_id, "has_polar_h": m.has_polar_h}
    pdb = s1.get("files", {}).get("cocrystal_ligand_pdb")
    if pdb and Path(pdb).is_file():
        atoms = parse_atoms(Path(pdb), False)
        if atoms:
            m = Mol(atoms)
            attach_ligand_features(m, None)
            return m, {"status": "OK_PDB_FALLBACK", "source": str(pdb), "ligand_id": lig_id, "has_polar_h": m.has_polar_h,
                       "warning": "reference has no polar H -> reference H-bonds are distance-only"}
    return None, {"status": "REFERENCE_MISSING", "source": None, "ligand_id": lig_id}


def load_ranked_ligands(ws: Path, s4: dict) -> Tuple[List[dict], List[str]]:
    rows = list(s4.get("ranked_ligands") or [])
    if not rows:
        csv_path = ws / "04_Stage4_Consensus_Docking" / "consensus_docking_ranking.csv"
        if csv_path.is_file():
            with open(csv_path, newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
    failed_ids = set((s4.get("counts") or {}).get("failed_ligand_ids") or [])
    ok, skipped = [], sorted(failed_ids)
    for r in rows:
        failed = r.get("scoring_failed")
        if isinstance(failed, str):
            failed = failed.strip().lower() == "true"
        if failed or r["ligand_id"] in failed_ids:
            if r["ligand_id"] not in skipped:
                skipped.append(r["ligand_id"])
            continue
        if not r.get("top_pose_pdbqt"):
            r["top_pose_pdbqt"] = str(ws / "04_Stage4_Consensus_Docking" / "docked_poses_pdbqt" / f"{r['ligand_id']}_top_pose.pdbqt")
        if not r.get("docked_pose_sdf"):
            r["docked_pose_sdf"] = str(ws / "04_Stage4_Consensus_Docking" / "docked_poses_sdf" / f"{r['ligand_id']}_docked.sdf")
        try:
            r["consensus_rank"] = int(float(r.get("consensus_rank") or 10 ** 9))
        except ValueError:
            r["consensus_rank"] = 10 ** 9
        ok.append(r)
    ok.sort(key=lambda r: (r["consensus_rank"], r["ligand_id"]))
    return ok, skipped


# --------------------------------------------------------------------------------------
# Runner
# --------------------------------------------------------------------------------------
def _num(v):
    if v in (None, ""):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _json_default(o):
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.ndarray,)):
        return o.tolist()
    if isinstance(o, (set, frozenset)):
        return sorted(o)
    raise TypeError(type(o))


def _summarize(contacts: List[dict], stats: dict) -> dict:
    cnt = {t: len({c["receptor_residue"] for c in contacts if c["interaction_type"] == t}) for t in INTERACTION_TYPES}
    hbs = [c for c in contacts if c["interaction_type"] == "HBond"]
    angs = [c["angle_deg"] for c in hbs if c["angle_deg"] is not None]
    chains = sorted({c["receptor_residue"].split(":")[0] for c in contacts})
    return {
        "counts": cnt,
        "n_contacts": len(contacts),
        "hbond_mean_angle_deg": round(float(np.mean(angs)), 1) if angs else None,
        "hbond_angle_filtered_n": sum(1 for c in hbs if c["geometry_mode"] == "angle_filtered"),
        "hbond_distance_only_n": sum(1 for c in hbs if c["geometry_mode"] == "distance_only_fallback"),
        "hbond_rejected_by_angle_n": stats["hbond_rejected_by_angle"],
        "chains_contacted": ";".join(chains),
    }


def run_stage5_for_target(pdb_id: str, workspace_dir: Path, top_n: int = 0) -> dict:
    pdb_id = pdb_id.upper().strip()
    ws = Path(workspace_dir).resolve()
    s1_path, s4_path = ws / "stage1_manifest.json", ws / "stage4_manifest.json"
    if not s1_path.is_file():
        raise FileNotFoundError(f"Stage 1 manifest missing for {pdb_id}: {s1_path}")
    if not s4_path.is_file():
        raise FileNotFoundError(f"Stage 4 manifest missing for {pdb_id}: {s4_path}")
    s1 = json.loads(s1_path.read_text(encoding="utf-8"))
    s4 = json.loads(s4_path.read_text(encoding="utf-8"))
    is_apo = bool(s1.get("is_apo", False))

    out = ws / "05_Stage5_Interaction_Fingerprints"
    out.mkdir(parents=True, exist_ok=True)

    rec, waters, metals, rec_info = load_receptor(s1)
    ref_mol, ref_info = load_reference(ws, s1)
    ranked, skipped_failed = load_ranked_ligands(ws, s4)
    n_scored_available = len(ranked)
    if top_n and top_n > 0:
        ranked = ranked[:top_n]

    rows: List[dict] = []
    all_contacts: List[dict] = []
    contact_residues: Dict[str, dict] = {}
    skipped_missing_pose: List[str] = []
    ref_bits: Optional[Set[str]] = None
    ref_contacts: List[dict] = []

    def record(lig_id, rank, name, role, scores, mol, bits_ref, contacts, stats, tani):
        s = _summarize(contacts, stats)
        bits = ifp_bits(contacts)
        key_res = sorted({c["receptor_residue"] for c in contacts
                          if c["interaction_type"] in ("HBond", "SaltBridge", "MetalCoord", "WaterBridge")})
        row = {"pdb_id": pdb_id, "consensus_rank": rank, "ligand_id": lig_id, "name": name, "role": role,
               **scores, "n_contacts": s["n_contacts"], "n_bits": len(bits),
               **{f"n_{t}": s["counts"][t] for t in INTERACTION_TYPES},
               "hbond_mean_angle_deg": s["hbond_mean_angle_deg"], "hbond_angle_filtered_n": s["hbond_angle_filtered_n"],
               "hbond_distance_only_n": s["hbond_distance_only_n"],
               "hbond_rejected_by_angle_n": s["hbond_rejected_by_angle_n"],
               "chains_contacted": s["chains_contacted"], "formal_charge_source": mol.charge_source,
               "ifp_tanimoto_to_cocrystal": tani, "key_polar_metal_water_residues": ";".join(key_res),
               "interacting_residues": ";".join(sorted({c["receptor_residue"] for c in contacts})),
               "ifp_bits": ";".join(sorted(bits))}
        for c in contacts:
            all_contacts.append({"pdb_id": pdb_id, "ligand_id": lig_id, "role": role, **c})
        return row, bits

    # ---- co-crystal reference (holo only) ----
    if ref_mol is not None:
        ref_contacts, ref_stats = analyze_complex(rec, ref_mol, waters, metals)
        row, ref_bits = record(f"{ref_info.get('ligand_id', 'LIG')}_REF", 0,
                               f"Co-Crystal Reference ({ref_info.get('ligand_id', 'LIG')})", "COCRYSTAL_REF",
                               {}, ref_mol, None, ref_contacts, ref_stats, 1.0)
        rows.append(row)

    # ---- docked ligands ----
    for r in ranked:
        pose = Path(r["top_pose_pdbqt"])
        atoms = parse_atoms(pose, True)
        if not atoms:
            skipped_missing_pose.append(r["ligand_id"])
            continue
        lig = Mol(atoms)
        attach_ligand_features(lig, Path(r["docked_pose_sdf"]))
        contacts, stats = analyze_complex(rec, lig, waters, metals)
        bits = ifp_bits(contacts)
        tani = None if (is_apo or ref_bits is None) else tanimoto(bits, ref_bits)
        scores = {k: _num(r.get(k)) for k in ("score_vina", "score_vinardo", "score_ad4", "rrf_score")}
        row, bits = record(r["ligand_id"], r["consensus_rank"], r.get("name"), r.get("role"), scores, lig,
                           ref_bits, contacts, stats, tani)
        rows.append(row)
        for lab in {c["receptor_residue"] for c in contacts}:
            e = contact_residues.setdefault(lab, {"n": 0, "ACTIVE": 0, "DECOY": 0,
                                                  **{t: 0 for t in INTERACTION_TYPES}})
            e["n"] += 1
            e[r.get("role") if r.get("role") in ("ACTIVE", "DECOY") else "DECOY"] += 1
            for t in {c["interaction_type"] for c in contacts if c["receptor_residue"] == lab}:
                e[t] += 1

    docked_rows = [x for x in rows if x["role"] != "COCRYSTAL_REF"]

    # ---- CSV outputs ----
    fields = ["pdb_id", "consensus_rank", "ligand_id", "name", "role", "score_vina", "score_vinardo", "score_ad4",
              "rrf_score", "n_contacts", "n_bits"] + [f"n_{t}" for t in INTERACTION_TYPES] + [
        "hbond_mean_angle_deg", "hbond_angle_filtered_n", "hbond_distance_only_n", "hbond_rejected_by_angle_n",
        "chains_contacted", "formal_charge_source", "ifp_tanimoto_to_cocrystal", "key_polar_metal_water_residues",
        "interacting_residues", "ifp_bits"]
    ifp_csv = out / "interaction_fingerprints.csv"
    with open(ifp_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for x in rows:
            w.writerow({k: ("" if x.get(k) is None else x.get(k)) for k in fields})

    cfields = ["pdb_id", "ligand_id", "role", "interaction_type", "receptor_residue", "receptor_atom", "ligand_atom",
               "distance_A", "angle_deg", "geometry_mode", "detail"]
    contacts_csv = out / "interaction_contacts.csv"
    with open(contacts_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cfields, extrasaction="ignore")
        w.writeheader()
        for c in all_contacts:
            w.writerow({k: ("" if c.get(k) is None else c.get(k)) for k in cfields})

    n_docked = max(1, len(docked_rows))
    n_act = max(1, sum(1 for x in docked_rows if x["role"] == "ACTIVE"))
    n_dec = max(1, sum(1 for x in docked_rows if x["role"] != "ACTIVE"))
    ref_res = {}
    for c in ref_contacts:
        ref_res.setdefault(c["receptor_residue"], set()).add(c["interaction_type"])
    freq_csv = out / "residue_contact_frequency.csv"
    ffields = ["receptor_residue", "chain", "n_ligands_contacting", "frequency", "frequency_actives",
               "frequency_decoys", "in_cocrystal_reference", "cocrystal_interaction_types"] + [f"freq_{t}" for t in INTERACTION_TYPES]
    with open(freq_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=ffields)
        w.writeheader()
        labs = set(contact_residues) | set(ref_res)
        for lab in sorted(labs, key=lambda l: (-contact_residues.get(l, {"n": 0})["n"], l)):
            e = contact_residues.get(lab, {"n": 0, "ACTIVE": 0, "DECOY": 0, **{t: 0 for t in INTERACTION_TYPES}})
            w.writerow({"receptor_residue": lab, "chain": lab.split(":")[0], "n_ligands_contacting": e["n"],
                        "frequency": round(e["n"] / n_docked, 4), "frequency_actives": round(e["ACTIVE"] / n_act, 4),
                        "frequency_decoys": round(e["DECOY"] / n_dec, 4), "in_cocrystal_reference": lab in ref_res,
                        "cocrystal_interaction_types": ";".join(sorted(ref_res.get(lab, []))),
                        **{f"freq_{t}": round(e[t] / n_docked, 4) for t in INTERACTION_TYPES}})

    # ---- manifest ----
    def mean(role_actives: bool):
        v = [x["ifp_tanimoto_to_cocrystal"] for x in docked_rows
             if (x["role"] == "ACTIVE") == role_actives and x["ifp_tanimoto_to_cocrystal"] is not None]
        return float(np.mean(v)) if v else None

    multi_chain = sum(1 for x in docked_rows if ";" in (x["chains_contacted"] or ""))
    top1 = docked_rows[0] if docked_rows else None
    manifest = {
        "stage": 5, "version": STAGE5_VERSION, "status": "COMPLETED" if docked_rows else "NO_LIGANDS_ANALYZED",
        "pdb_id": pdb_id, "is_apo": is_apo,
        "cutoff_table": CUTOFFS,
        "ifp_definition": "binary residue-level bits 'Chain:ResNameResSeq:InteractionType'; Tanimoto=|A&B|/|A|B|",
        "receptor": rec_info,
        "selected_chains": s1.get("selected_chains"),
        "biological_assembly_expanded": s1.get("biological_assembly_expanded"),
        "cocrystal_reference": {**ref_info,
                                "n_contacts": len(ref_contacts),
                                "interaction_residues": {k: sorted(v) for k, v in sorted(ref_res.items())},
                                "tanimoto_status": "skipped_apo (ifp_tanimoto_to_cocrystal=None)" if is_apo else
                                ("computed" if ref_bits is not None else "unavailable (ifp_tanimoto_to_cocrystal=None)")},
        "top_n": int(top_n), "scored_ligands_available": n_scored_available, "ligands_analyzed": len(docked_rows),
        "skipped_scoring_failed": skipped_failed, "skipped_missing_pose": skipped_missing_pose,
        "ligands_contacting_multiple_chains": multi_chain,
        "hbond_geometry_summary": {
            "angle_filtered_contacts": sum(x["hbond_angle_filtered_n"] for x in rows),
            "distance_only_fallback_contacts": sum(x["hbond_distance_only_n"] for x in rows),
            "rejected_by_angle": sum(x["hbond_rejected_by_angle_n"] for x in rows)},
        "mean_tanimoto_actives": mean(True), "mean_tanimoto_decoys": mean(False),
        "top1_docked": None if not top1 else {k: top1[k] for k in ("ligand_id", "name", "role", "ifp_tanimoto_to_cocrystal", "n_bits")},
        "rows": rows,
        "files": {"interaction_fingerprints_csv": str(ifp_csv), "interaction_contacts_csv": str(contacts_csv),
                  "residue_contact_frequency_csv": str(freq_csv)},
    }
    (ws / "stage5_manifest.json").write_text(json.dumps(manifest, indent=2, default=_json_default), encoding="utf-8")
    return manifest


def main() -> None:
    p = argparse.ArgumentParser(description="AnCore v2.0.0 Stage 5: angle-resolved interaction fingerprints")
    p.add_argument("--pdb-id", nargs="+", default=None)
    p.add_argument("--run-all", action="store_true")
    p.add_argument("--out-dir", default="AnCore_v2/workspaces_test")
    p.add_argument("--top-n", type=int, default=0, help="analyse the N best consensus-ranked scored ligands (0 = all)")
    a, _ = p.parse_known_args()
    pids = DEFAULT_BENCHMARK_SUITE if (a.run_all or not a.pdb_id) else [x.upper() for x in a.pdb_id]
    summary = []
    for pid in pids:
        m = run_stage5_for_target(pid, Path(a.out_dir) / pid, a.top_n)
        summary.append({"pdb_id": pid, "ligands_analyzed": m["ligands_analyzed"],
                        "mean_tanimoto_actives": m["mean_tanimoto_actives"],
                        "mean_tanimoto_decoys": m["mean_tanimoto_decoys"], "hbond": m["hbond_geometry_summary"]})
        print(f"[Stage 5] {pid}: {m['ligands_analyzed']} ligands | {m['files']['interaction_fingerprints_csv']}")
    (Path(a.out_dir) / "stage5_suite_summary.json").write_text(json.dumps(summary, indent=2, default=_json_default), encoding="utf-8")


if __name__ == "__main__":
    main()
