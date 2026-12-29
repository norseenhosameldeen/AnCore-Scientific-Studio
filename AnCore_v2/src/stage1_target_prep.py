#!/usr/bin/env python3
"""
AnCore-Scientific-Studio v2.0 — Stage 1: Target Receptor Curation, Biological Assembly
Expansion, Cofactor/Water Retention, PDBFixer + OpenMM AMBER14/GBn2 Sidechain Relaxation,
True Non-Bonded Steric Clash Gate (Eq. 2), and Holo/Apo 5.0 Å Pocket Box Mapping.

Save location in project:
    AnCore_v2/src/stage1_target_prep.py

Key v2.0 Upgrades (JMGM-D-26-03343):
  1. True intra-receptor non-bonded heavy-atom clash gate excluding 1-2 and 1-3 bonded pairs
     via OpenMM's topology bond graph (Manuscript Eq. 2, >= 2.10 Å) with dative metal-donor
     coordination handling, honest `receptor_ligand_clearance_A` reporting (preserving
     `post_minimization_closest_heavy_atom_A` alias), and exact 1-to-1 pre- vs. post-minimization
     `binding_site_heavy_atom_rmsd_A` & `receptor_heavy_atom_rmsd_A`.
  2. Configurable `--strict-gate` quality-control enforcement and explicit audit verdicts
     (`intra_receptor_clash_gate`, `receptor_ligand_clearance_gate`, `clash_gate_verdict`).
  3. Crystallographic biological assembly expansion (`REMARK 350` `BIOMT1/2/3` matrices + RCSB
     `.pdb1.gz` assembly fallback) supporting `--chain ALL`, `--chain A,B`, and
     `--keep-interface-chains` (retaining oligomeric pocket caps such as intersubunit Trp120
     in streptavidin `1STP`), plus `--keep-metals` and `--keep-waters` with implicit-solvent
     GBn2 restraint/template protection.
  4. Full Apo / Ligand-Free target support (`--apo` and auto-detection) across 3 box modes:
     (a) explicit `--center x y z --size sx sy sz`,
     (b) `--pocket-residues` (e.g. `"A:315,A:318,A:381"`),
     (c) automated cavity detection (`fpocket` wrapper or pure-Python 3D LIGSITE multi-ray
         protein-solvent-protein buried cleft detector), without fake 1-atom `C1` dummy files.
  5. Configurable `--backbone-restraint-kcal` (default 10.0 kcal/mol/Å²) on `(N, CA, C)` atoms
     and `run_stage1_for_target(pdb_id, out_dir, **kwargs)` runner compatibility alias.
  6. Arbitrary RCSB PDB ID and `--local-pdb` support (deriving ID from filename stem when
     `--pdb-id` is omitted) with zero hardcoded benchmark dependency.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import shutil
import subprocess
import tempfile
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple, Union

import numpy as np

STAGE1_VERSION = "2.0.0"

# ── Built-In Multi-Target Benchmark Suite (Diverse Conformational & Family States) ──
BENCHMARK_SUITE = [
    {
        "pdb_id": "1IEP",
        "target_name": "ABL1 tyrosine kinase (DFG-out inactive tunnel)",
        "preferred_chain": "A",
        "preferred_ligand": "STI",
    },
    {
        "pdb_id": "3ERT",
        "target_name": "Estrogen receptor alpha (antagonist nuclear receptor LBD)",
        "preferred_chain": "A",
        "preferred_ligand": "OHT",
    },
    {
        "pdb_id": "1UYG",
        "target_name": "HSP90-alpha ATPase domain (polar Bergerat fold)",
        "preferred_chain": "A",
        "preferred_ligand": "PU2",
    },
    {
        "pdb_id": "1M17",
        "target_name": "EGFR tyrosine kinase (DFG-in active hinge cleft)",
        "preferred_chain": "A",
        "preferred_ligand": "AQ4",
    },
    {
        "pdb_id": "1STP",
        "target_name": "Streptavidin biological tetramer (intersubunit Trp120 biotin cage)",
        "preferred_chain": "ALL",
        "preferred_ligand": "BTN",
    },
]

CUSTOM_4WKQ_TARGET = {
    "pdb_id": "4WKQ",
    "target_name": "EGFR kinase domain bound to gefitinib (de novo custom case)",
    "preferred_chain": "A",
    "preferred_ligand": "IRE",
}

BENCHMARK_DEFAULTS: Dict[str, dict] = {
    t["pdb_id"]: t for t in (*BENCHMARK_SUITE, CUSTOM_4WKQ_TARGET)
}

# ── Standard Amino Acids, Modified Polymeric Residues, Metals, Waters & Exclusions ──
STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HID", "HIE", "HIP", "CYX", "ASH", "GLH", "LYN",
}

# Polymeric modified amino acids kept in protein chains so PDBFixer mutates them to standard AA
MODIFIED_POLYMER_AA = {
    "MSE", "SEC", "PYL", "SEP", "TPO", "PTR", "CSO", "CME", "CSD",
    "MLY", "MLZ", "M3L", "KCX", "HYP", "PCA",
}

# Fallback standard-AA mapping for modified polymeric residues absent from PDBFixer.substitutions
NONSTANDARD_AA_FALLBACK_MAP: Dict[str, str] = {
    "MSE": "MET",
    "SEC": "CYS",
    "PYL": "LYS",
    "SEP": "SER",
    "TPO": "THR",
    "PTR": "TYR",
    "CSO": "CYS",
    "CME": "CYS",
    "CSD": "CYS",
    "MLY": "LYS",
    "MLZ": "LYS",
    "M3L": "LYS",
    "KCX": "LYS",
    "HYP": "PRO",
    "PCA": "GLU",
}

WATER_RESNAMES = {"HOH", "WAT", "TIP", "TIP3", "SOL", "DOD", "H2O"}

CATALYTIC_METALS: Dict[str, dict] = {
    "ZN":  {"element": "ZN", "ad_type": "Zn", "charge": +2.000},
    "MG":  {"element": "MG", "ad_type": "Mg", "charge": +2.000},
    "MN":  {"element": "MN", "ad_type": "Mn", "charge": +2.000},
    "FE":  {"element": "FE", "ad_type": "Fe", "charge": +3.000},
    "FE2": {"element": "FE", "ad_type": "Fe", "charge": +2.000},
    "CA":  {"element": "CA", "ad_type": "Ca", "charge": +2.000},
    "CU":  {"element": "CU", "ad_type": "Cu", "charge": +2.000},
    "CU1": {"element": "CU", "ad_type": "Cu", "charge": +1.000},
    "CO":  {"element": "CO", "ad_type": "Co", "charge": +2.000},
    "NI":  {"element": "NI", "ad_type": "Ni", "charge": +2.000},
}

EXCLUDED_HETATM = {
    # Solvents & crystallographic waters
    "HOH", "WAT", "TIP", "TIP3", "SOL", "DOD", "H2O",
    # Cryoprotectants, alcohols, PEGs & polyols
    "GOL", "EDO", "PGO", "PDO", "1PE", "2PE", "P6G", "PEG", "PGE", "PG4",
    "PG0", "PE4", "PE8", "EOH", "MOH", "IPA", "MPD", "MRD", "XYL", "SOR",
    # Glycosylation & crystallization sugars
    "NAG", "NDG", "BMA", "MAN", "GAL", "FUC", "GLC", "SUC", "BGC", "GLA",
    # Crystallization buffers & organic acids
    "TRS", "MES", "EPE", "HEPES", "PIP", "MOPS", "ADA", "BES", "BCN",
    "TAPS", "CHES", "CAPS", "BIS", "BTB", "CIT", "FLC", "TAR", "TLA",
    "ACT", "ACY", "FMT", "CAC", "MLI", "MAL", "SIN", "LMR", "OAA", "PYR",
    # Salts, oxyanions, halides & metal ions
    "SO4", "SUL", "PO4", "HPO", "PI", "DPO", "NO3", "CO3", "BCT", "SCN",
    "AZI", "CN", "NA", "CL", "K", "LI", "RB", "CS", "MG", "CA", "ZN",
    "FE", "FE2", "MN", "CU", "CU1", "CO", "NI", "CD", "HG", "PB", "PT",
    "AU", "AG", "SR", "BA", "IOD", "BR", "F",
    # Detergents, denaturants & cosolvents
    "DMS", "DMSO", "URE", "GAI", "BOG", "LMT", "OLC", "PLM", "STE", "MYR",
    "SDS", "CHD", "CPS", "LDA", "HTO", "DET",
    # Terminal caps, modified polymeric residues & unknown/dummy tokens
    "ACE", "NME", "NH2", "FOR", "UNX", "UNL", "DUM",
    *MODIFIED_POLYMER_AA,
}

RESIDUE_CLASS_MAP = {
    "PHE": "Aromatic", "TYR": "Aromatic", "TRP": "Aromatic", "HIS": "Aromatic",
    "HID": "Aromatic", "HIE": "Aromatic", "HIP": "Aromatic",
    "ASP": "Charged/Salt-Bridge", "GLU": "Charged/Salt-Bridge",
    "ARG": "Charged/Salt-Bridge", "LYS": "Charged/Salt-Bridge",
    "MLY": "Charged/Salt-Bridge", "MLZ": "Charged/Salt-Bridge", "M3L": "Charged/Salt-Bridge",
    "PYL": "Charged/Salt-Bridge", "KCX": "Charged/Salt-Bridge",
    "ASH": "Polar H-Bonding", "GLH": "Polar H-Bonding", "LYN": "Polar H-Bonding",
    "SER": "Polar H-Bonding", "THR": "Polar H-Bonding", "SEP": "Polar H-Bonding", "TPO": "Polar H-Bonding",
    "ASN": "Polar H-Bonding", "GLN": "Polar H-Bonding",
    "CYS": "Polar H-Bonding", "CYX": "Polar H-Bonding", "SEC": "Polar H-Bonding",
    "ALA": "Hydrophobic", "VAL": "Hydrophobic", "LEU": "Hydrophobic",
    "ILE": "Hydrophobic", "MET": "Hydrophobic", "MSE": "Hydrophobic",
    "PRO": "Hydrophobic", "GLY": "Hydrophobic",
}

CHAIN_ID_POOL = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz"


# ── Low-Level Formatting & Checksum Utilities ────────────────────────────────

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def derive_pdb_id(pdb_id: Optional[str], local_pdb: Optional[Path]) -> str:
    """Derives a clean target identifier from `--pdb-id` or `--local-pdb` filename stem."""
    if pdb_id and str(pdb_id).strip():
        return str(pdb_id).strip().upper()
    if local_pdb is not None:
        stem = Path(local_pdb).stem
        if stem.lower().endswith(".pdb"):
            stem = Path(stem).stem
        stem = re.sub(r"_raw$", "", stem, flags=re.IGNORECASE).strip()
        if stem:
            return stem.upper()
    raise ValueError("Either `pdb_id` or `local_pdb` must be provided.")


def _infer_element_from_pdb_line(line: str, atom_name: str, res_name: str = "") -> str:
    """Infers chemical element symbol from PDB columns 77-78 with safe atom/residue fallback."""
    el = line[76:78].strip().upper() if len(line) >= 78 else ""
    el = "".join(c for c in el if c.isalpha())
    if el:
        return el[:2]

    r_up = res_name.strip().upper()
    if r_up in CATALYTIC_METALS and atom_name.strip().upper().startswith(CATALYTIC_METALS[r_up]["element"]):
        return CATALYTIC_METALS[r_up]["element"]

    stripped = "".join(c for c in atom_name if c.isalpha()).upper()
    if not stripped:
        return "C"
    # Distinguish 2-letter elements (CL, BR, ZN, MG, FE, MN, CU, CO, NI, SE) from CA (alpha carbon)
    if stripped in ("ZN", "MG", "FE", "MN", "CU", "CO", "NI", "SE", "CL", "BR"):
        return stripped
    if r_up == "CA" and stripped == "CA":
        return "CA"
    if stripped.startswith(("CL", "BR", "SE")) and r_up not in STANDARD_AA:
        return stripped[:2]
    return stripped[:1]


def format_strict_pdb_atom_or_hetatm(
    record_type: str,
    atom_serial: int,
    atom_name: str,
    res_name: str,
    chain_id: str,
    res_seq: int,
    x: float,
    y: float,
    z: float,
    element: str,
    occupancy: float = 1.00,
    bfactor: float = 0.00,
    i_code: str = "",
) -> str:
    """Writes a strictly compliant 80-column PDB ATOM or HETATM line (preserving col-27 iCode)."""
    rec = "ATOM  " if record_type.strip().upper() == "ATOM" else "HETATM"
    serial = ((int(atom_serial) - 1) % 99999) + 1
    el = ("".join(c for c in element.strip().upper() if c.isalpha())[:2]) or "C"
    name_clean = atom_name.strip()[:4] or el
    if len(el) == 2 or len(name_clean) == 4:
        name_field = f"{name_clean:<4s}"
    else:
        name_field = f" {name_clean:<3s}"
    ch = (chain_id.strip()[:1] if chain_id and chain_id.strip() else "A")
    rname = res_name.strip().upper()[:3]
    rseq = max(-999, min(9999, int(res_seq)))
    ic = (i_code.strip()[:1] if i_code and i_code.strip() else " ")
    return (
        f"{rec}{serial:5d} {name_field:4s} {rname:>3s} {ch:1s}{rseq:4d}{ic:1s}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{bfactor:6.2f}          {el:>2s}  \n"
    )


def format_strict_pdb_hetatm(
    atom_serial: int,
    atom_name: str,
    x: float,
    y: float,
    z: float,
    element: str,
    res_name: str = "LIG",
    chain_id: str = "L",
    res_seq: int = 1,
) -> str:
    """Writes a strictly compliant 80-column PDB HETATM record (backward-compatible helper)."""
    return format_strict_pdb_atom_or_hetatm(
        record_type="HETATM",
        atom_serial=atom_serial,
        atom_name=atom_name,
        res_name=res_name,
        chain_id=chain_id,
        res_seq=res_seq,
        x=x,
        y=y,
        z=z,
        element=element,
    )


# ── Raw PDB & Biological Assembly Acquisition / REMARK 350 BIOMT Expansion ───

def fetch_or_locate_raw_pdb(
    pdb_id: str,
    local_pdb: Optional[Path],
    out_dir: Path,
    search_dirs: Optional[List[Path]] = None,
) -> Path:
    """Locates a local .pdb file (or read-only benchmark copy) or downloads live from RCSB PDB."""
    out_dir.mkdir(parents=True, exist_ok=True)
    pid = pdb_id.strip().upper()
    target_raw = out_dir / f"{pid}_raw.pdb"

    if local_pdb is not None:
        local_pdb = Path(local_pdb)
        if not local_pdb.is_file():
            raise FileNotFoundError(f"Specified --local-pdb file does not exist: {local_pdb}")
        if local_pdb.resolve() != target_raw.resolve():
            if local_pdb.suffix.lower() == ".gz":
                with gzip.open(local_pdb, "rb") as gz_in:
                    target_raw.write_bytes(gz_in.read())
            else:
                target_raw.write_bytes(local_pdb.read_bytes())
        return target_raw

    candidates = [target_raw]
    effective_search = list(search_dirs) if search_dirs is not None else [
        Path.cwd() / "benchmarks",
        Path.cwd().parent / "benchmarks",
    ]
    for sdir in effective_search:
        sdir_p = Path(sdir)
        candidates.extend([
            sdir_p / f"{pid}.pdb",
            sdir_p / f"{pid.lower()}.pdb",
            sdir_p / pid / f"{pid}_raw.pdb",
            sdir_p / pid / "receptor_raw.pdb",
            sdir_p / pid / f"{pid}.pdb",
        ])

    for cand in candidates:
        if cand.is_file() and cand.stat().st_size > 100:
            if cand.resolve() != target_raw.resolve():
                target_raw.write_bytes(cand.read_bytes())
            return target_raw

    url = f"https://files.rcsb.org/download/{pid}.pdb"
    print(f"  [RCSB Fetch] Downloading {pid} from {url} ...")
    req = urllib.request.Request(url, headers={"User-Agent": f"AnCore-Scientific-Studio/{STAGE1_VERSION}"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = resp.read()
    except urllib.error.HTTPError as exc:
        gz_url = f"https://files.rcsb.org/download/{pid}.pdb.gz"
        try:
            req_gz = urllib.request.Request(gz_url, headers={"User-Agent": f"AnCore-Scientific-Studio/{STAGE1_VERSION}"})
            with urllib.request.urlopen(req_gz, timeout=30) as resp_gz:
                data = gzip.decompress(resp_gz.read())
        except Exception:
            raise RuntimeError(
                f"Unable to fetch PDB '{pid}' from RCSB ({url}): HTTP {exc.code}. "
                f"Provide a local structure via --local-pdb."
            ) from exc
    target_raw.write_bytes(data)
    return target_raw


def parse_remark350_biomt(lines: List[str]) -> List[dict]:
    """
    Parses crystallographic biological assembly symmetry operators (`REMARK 350` `BIOMOLECULE: 1`
    `APPLY THE FOLLOWING TO CHAINS:` + `BIOMT1/2/3` 3x4 transformation matrices).

    Returns a list of blocks:
      `[{"chains": ["A", ...], "operators": [(op_id, R_3x3, t_3), ...]}, ...]`
    """
    in_biomol_1 = False
    seen_any_biomol = False
    blocks: List[dict] = []
    current_chains: List[str] = []
    op_rows: Dict[int, Dict[int, Tuple[float, float, float, float]]] = {}
    op_order: List[int] = []

    def _flush_block() -> None:
        nonlocal current_chains, op_rows, op_order
        if current_chains and op_rows:
            ops = []
            for oid in op_order:
                rows = op_rows.get(oid, {})
                if 1 in rows and 2 in rows and 3 in rows:
                    r1, r2, r3 = rows[1], rows[2], rows[3]
                    rot = np.array([r1[:3], r2[:3], r3[:3]], dtype=float)
                    trans = np.array([r1[3], r2[3], r3[3]], dtype=float)
                    ops.append((oid, rot, trans))
            if ops:
                blocks.append({"chains": list(current_chains), "operators": ops})
        current_chains = []
        op_rows = {}
        op_order = []

    for line in lines:
        if not line.startswith("REMARK 350"):
            continue
        body = line[10:].strip()

        m_bio = re.match(r"^BIOMOLECULE:\s*(\d+)", body, flags=re.IGNORECASE)
        if m_bio:
            seen_any_biomol = True
            b_num = int(m_bio.group(1))
            if b_num == 1:
                in_biomol_1 = True
                continue
            else:
                if in_biomol_1:
                    _flush_block()
                    break
                in_biomol_1 = False
                continue

        if seen_any_biomol and not in_biomol_1:
            continue

        if "APPLY THE FOLLOWING TO CHAINS:" in body.upper():
            _flush_block()
            after = body.split(":", 1)[1]
            current_chains = [
                c.strip()[:1] for c in after.replace(";", ",").split(",") if c.strip()
            ]
            continue

        if "AND CHAINS:" in body.upper() and current_chains:
            after = body.split(":", 1)[1]
            more = [c.strip()[:1] for c in after.replace(";", ",").split(",") if c.strip()]
            for mc in more:
                if mc not in current_chains:
                    current_chains.append(mc)
            continue

        m_biomt = re.search(r"BIOMT([123])\s+(\d+)", line)
        if m_biomt:
            row_idx = int(m_biomt.group(1))
            op_id = int(m_biomt.group(2))
            vals: Optional[Tuple[float, float, float, float]] = None
            if len(line) >= 62:
                try:
                    vals = (
                        float(line[23:33].strip()),
                        float(line[33:43].strip()),
                        float(line[43:53].strip()),
                        float(line[53:68].strip()),
                    )
                except ValueError:
                    vals = None
            if vals is None:
                toks = line[10:].split()
                # Expected tokens: ['BIOMT1', '1', r1, r2, r3, t]
                for ti, tok in enumerate(toks):
                    if tok.upper() in ("BIOMT1", "BIOMT2", "BIOMT3") and ti + 5 < len(toks):
                        try:
                            vals = (
                                float(toks[ti + 2]),
                                float(toks[ti + 3]),
                                float(toks[ti + 4]),
                                float(toks[ti + 5]),
                            )
                        except ValueError:
                            vals = None
                        break
            if vals is not None:
                if not current_chains:
                    current_chains = ["*"]
                if op_id not in op_rows:
                    op_rows[op_id] = {}
                    op_order.append(op_id)
                op_rows[op_id][row_idx] = vals

    _flush_block()
    return blocks


def _fetch_rcsb_pdb1_assembly_lines(pdb_id: str, out_dir: Path) -> Optional[List[str]]:
    """
    Fallback downloader for RCSB biological assembly 1 (`.pdb1.gz`) when `REMARK 350` is absent.
    Reassigns distinct chain IDs across `MODEL 1`, `MODEL 2`, ... symmetry-mate blocks so
    oligomeric subunits never collide on identical `(chain_id, res_seq)`.
    """
    pid = pdb_id.strip().upper()
    if len(pid) != 4 or not pid.isalnum():
        return None
    cache_pdb1 = out_dir / f"{pid}_bio1.pdb"
    if not cache_pdb1.is_file():
        url = f"https://files.rcsb.org/download/{pid}.pdb1.gz"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": f"AnCore-Scientific-Studio/{STAGE1_VERSION}"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                raw_bytes = gzip.decompress(resp.read())
            cache_pdb1.write_bytes(raw_bytes)
        except Exception:
            return None

    raw_lines = cache_pdb1.read_text(encoding="utf-8", errors="ignore").splitlines()
    models: List[List[str]] = []
    cur: List[str] = []
    saw_model = False
    for ln in raw_lines:
        if ln.startswith("MODEL"):
            saw_model = True
            cur = []
        elif ln.startswith("ENDMDL"):
            if cur:
                models.append(cur)
            cur = []
        elif ln.startswith(("ATOM  ", "HETATM", "TER")):
            cur.append(ln)
    if not saw_model:
        return raw_lines
    if cur:
        models.append(cur)
    if len(models) <= 1:
        return raw_lines

    used_chains: Set[str] = set()
    for ln in models[0]:
        if ln.startswith(("ATOM  ", "HETATM")) and len(ln) >= 22:
            used_chains.add(ln[21:22].strip() or "A")

    pool_iter = [c for c in CHAIN_ID_POOL if c not in used_chains]
    expanded: List[str] = list(models[0])
    for m_idx, mod_lines in enumerate(models[1:], start=2):
        chain_remap: Dict[str, str] = {}
        for ln in mod_lines:
            if not ln.startswith(("ATOM  ", "HETATM")) or len(ln) < 54:
                continue
            orig_c = ln[21:22].strip() or "A"
            if orig_c not in chain_remap:
                new_c = pool_iter.pop(0) if pool_iter else orig_c
                chain_remap[orig_c] = new_c
            nc = chain_remap[orig_c]
            # Tag symmetry mate lines via a marker dictionary downstream or standard PDB columns
            expanded.append(ln[:21] + nc + ln[22:])
    return expanded


def _parse_raw_pdb_atoms(lines: List[str]) -> List[dict]:
    """Parses heavy-atom records (and polar/all coordinates) from raw PDB lines."""
    parsed = []
    in_first_NMR_model = True
    saw_model = False
    for line in lines:
        rec = line[:6].strip()
        if rec == "MODEL":
            if saw_model:
                in_first_NMR_model = False
            saw_model = True
            continue
        if rec == "ENDMDL" and saw_model:
            in_first_NMR_model = False
            continue
        if not in_first_NMR_model:
            continue
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue

        alt_loc = line[16:17].strip()
        if alt_loc not in ("", "A", "1"):
            continue

        atom_name = line[12:16].strip()
        res_name = line[17:20].strip().upper()
        chain_id = line[21:22].strip() or "A"
        i_code = line[26:27].strip()[:1] if len(line) >= 27 else ""
        try:
            res_seq = int(line[22:26].strip())
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
        except ValueError:
            continue

        element = _infer_element_from_pdb_line(line, atom_name, res_name)
        if element in ("H", "D") or (
            element not in ("HG", "HE", "HF", "HO")
            and atom_name.upper().startswith(("H", "1H", "2H", "3H", "D", "1D", "2D", "3D"))
            and res_name not in ("HG",)
        ):
            continue

        occ = 1.00
        bfac = 0.00
        if len(line) >= 60:
            try:
                occ = float(line[54:60].strip())
            except ValueError:
                occ = 1.00
        if len(line) >= 66:
            try:
                bfac = float(line[60:66].strip())
            except ValueError:
                bfac = 0.00

        parsed.append({
            "record_type": rec,
            "atom_name": atom_name,
            "res_name": res_name,
            "chain_id": chain_id,
            "orig_chain_id": chain_id,
            "res_seq": res_seq,
            "i_code": i_code,
            "x": x,
            "y": y,
            "z": z,
            "element": element,
            "occupancy": occ,
            "bfactor": bfac,
            "is_symmetry_mate": False,
        })
    return parsed


def expand_biological_assembly_atoms(
    atoms: List[dict],
    biomt_blocks: List[dict],
) -> Tuple[List[dict], bool]:
    """
    Applies `REMARK 350` `BIOMT` 3x4 symmetry operators to expand asymmetric-unit atoms into the
    complete biological assembly, assigning unique single-character chain IDs (`A, B, C, D...`)
    to non-identity symmetry mates (critical for oligomeric pockets like streptavidin `1STP` Trp120).
    """
    if not biomt_blocks or not atoms:
        return atoms, False

    existing_chains = sorted({a["chain_id"] for a in atoms})
    used_chains: Set[str] = set()
    expanded_atoms: List[dict] = []
    did_expand = False

    by_chain: Dict[str, List[dict]] = {}
    for a in atoms:
        by_chain.setdefault(a["chain_id"], []).append(a)

    for block in biomt_blocks:
        target_chains = existing_chains if "*" in block["chains"] else [
            c for c in block["chains"] if c in by_chain
        ]
        operators = block["operators"]
        for orig_c in target_chains:
            c_atoms = by_chain.get(orig_c, [])
            if not c_atoms:
                continue
            coords = np.array([[a["x"], a["y"], a["z"]] for a in c_atoms], dtype=float)
            for op_idx, (_op_id, rot, trans) in enumerate(operators):
                is_identity = (
                    np.allclose(rot, np.eye(3), atol=1e-4)
                    and float(np.linalg.norm(trans)) < 1e-3
                )
                if is_identity and orig_c not in used_chains:
                    new_c = orig_c
                    is_sym = False
                else:
                    avail = [ch for ch in CHAIN_ID_POOL if ch not in used_chains and (ch not in existing_chains or is_identity)]
                    if not avail:
                        avail = [ch for ch in CHAIN_ID_POOL if ch not in used_chains]
                    if not avail:
                        continue
                    new_c = avail[0]
                    is_sym = not is_identity
                    if is_sym:
                        did_expand = True
                used_chains.add(new_c)

                new_coords = (coords @ rot.T) + trans[None, :]
                for idx_a, base_a in enumerate(c_atoms):
                    na = dict(base_a)
                    na["chain_id"] = new_c
                    na["orig_chain_id"] = orig_c
                    na["x"] = float(new_coords[idx_a, 0])
                    na["y"] = float(new_coords[idx_a, 1])
                    na["z"] = float(new_coords[idx_a, 2])
                    na["is_symmetry_mate"] = is_sym
                    expanded_atoms.append(na)

    if not expanded_atoms or not did_expand:
        return atoms, False
    return expanded_atoms, True


# ── Apo Pocket Detection (fpocket Wrapper + Pure-Python 3D LIGSITE Cleft Detector) ──

def _try_fpocket_cavity(raw_protein_pdb: Path, work_dir: Path) -> Optional[np.ndarray]:
    """Runs `fpocket` if available on PATH and extracts Pocket #1 alpha-sphere / cavity coordinates."""
    fpocket_bin = shutil.which("fpocket")
    if not fpocket_bin:
        return None
    with tempfile.TemporaryDirectory(dir=str(work_dir)) as tmp_d:
        tmp_pdb = Path(tmp_d) / "apo_input.pdb"
        shutil.copyfile(raw_protein_pdb, tmp_pdb)
        res = subprocess.run([fpocket_bin, "-f", str(tmp_pdb)], capture_output=True, text=True)
        out_folder = Path(tmp_d) / "apo_input_out"
        if res.returncode != 0 or not out_folder.is_dir():
            return None

        cand_files = [
            out_folder / "pockets" / "pocket1_vert.pqr",
            out_folder / "pockets" / "pocket1_atm.pdb",
            out_folder / "apo_input_pockets.pqr",
        ]
        for cf in cand_files:
            if not cf.is_file():
                continue
            pts = []
            for ln in cf.read_text(encoding="utf-8", errors="ignore").splitlines():
                if not ln.startswith(("ATOM  ", "HETATM")) or len(ln) < 54:
                    continue
                if cf.name.endswith("_pockets.pqr"):
                    # Keep only pocket 1 vertices (resSeq == 1)
                    try:
                        if int(ln[22:26].strip()) != 1:
                            continue
                    except ValueError:
                        pass
                try:
                    pts.append([
                        float(ln[30:38].strip()),
                        float(ln[38:46].strip()),
                        float(ln[46:54].strip()),
                    ])
                except ValueError:
                    continue
            if len(pts) >= 3:
                return np.array(pts, dtype=float)
    return None


def detect_druggable_cavity_pure_python(rec_coords: np.ndarray) -> np.ndarray:
    """
    Pure-Python 3D buried grid-cavity & 7-axis (14-direction) LIGSITE protein-solvent-protein
    (PSP) enclosure detector. Identifies the top druggable buried receptor cleft rather than
    defaulting to the blind whole-protein centroid.
    """
    if len(rec_coords) == 0:
        return np.zeros((1, 3), dtype=float)

    min_xyz = rec_coords.min(axis=0) - 1.5
    max_xyz = rec_coords.max(axis=0) + 1.5
    spans = np.maximum(max_xyz - min_xyz, 6.0)

    # Adapt grid spacing (1.5 - 2.2 Å) so total lattice stays <= ~65,000 points (< 0.15 s)
    spacing = 1.5
    approx_pts = float(np.prod(np.ceil(spans / spacing)))
    if approx_pts > 65000.0:
        spacing = max(1.6, float((np.prod(spans) / 55000.0) ** (1.0 / 3.0)))

    xs = np.arange(min_xyz[0], max_xyz[0] + 0.5 * spacing, spacing)
    ys = np.arange(min_xyz[1], max_xyz[1] + 0.5 * spacing, spacing)
    zs = np.arange(min_xyz[2], max_xyz[2] + 0.5 * spacing, spacing)
    nx, ny, nz = len(xs), len(ys), len(zs)

    # Build 3D boolean protein-occupancy mask (radius ~2.7 Å) for vectorized LIGSITE ray scans
    occ = np.zeros((nx, ny, nz), dtype=bool)
    idx_atoms = np.rint((rec_coords - min_xyz[None, :]) / spacing).astype(int)
    rad_steps = max(1, int(round(2.7 / spacing)))
    offsets = [
        (dx, dy, dz)
        for dx in range(-rad_steps, rad_steps + 1)
        for dy in range(-rad_steps, rad_steps + 1)
        for dz in range(-rad_steps, rad_steps + 1)
        if (dx * dx + dy * dy + dz * dz) * (spacing * spacing) <= 2.85 ** 2
    ]
    valid_a = (
        (idx_atoms[:, 0] >= 0) & (idx_atoms[:, 0] < nx)
        & (idx_atoms[:, 1] >= 0) & (idx_atoms[:, 1] < ny)
        & (idx_atoms[:, 2] >= 0) & (idx_atoms[:, 2] < nz)
    )
    base_ix = idx_atoms[valid_a]
    for dx, dy, dz in offsets:
        sx = np.clip(base_ix[:, 0] + dx, 0, nx - 1)
        sy = np.clip(base_ix[:, 1] + dy, 0, ny - 1)
        sz = np.clip(base_ix[:, 2] + dz, 0, nz - 1)
        occ[sx, sy, sz] = True

    # 7 LIGSITE axes (3 Cartesian + 4 body diagonals): count bidirectional protein enclosure
    psp = np.zeros((nx, ny, nz), dtype=np.int16)
    axes_7 = [
        (1, 0, 0), (0, 1, 0), (0, 0, 1),
        (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1),
    ]
    max_ray_steps = max(3, int(round(13.5 / spacing)))

    def _shift_mask(arr: np.ndarray, sx: int, sy: int, sz: int) -> np.ndarray:
        out = np.zeros_like(arr)
        x_src = slice(max(0, -sx), nx - max(0, sx))
        x_dst = slice(max(0, sx), nx - max(0, -sx))
        y_src = slice(max(0, -sy), ny - max(0, sy))
        y_dst = slice(max(0, sy), ny - max(0, -sy))
        z_src = slice(max(0, -sz), nz - max(0, sz))
        z_dst = slice(max(0, sz), nz - max(0, -sz))
        if (x_src.stop > x_src.start) and (y_src.stop > y_src.start) and (z_src.stop > z_src.start):
            out[x_dst, y_dst, z_dst] = arr[x_src, y_src, z_src]
        return out

    for ax_x, ax_y, ax_z in axes_7:
        norm_len = math.sqrt(ax_x * ax_x + ax_y * ax_y + ax_z * ax_z)
        steps_axis = max(2, int(round(max_ray_steps / norm_len)))
        hit_pos = np.zeros((nx, ny, nz), dtype=bool)
        hit_neg = np.zeros((nx, ny, nz), dtype=bool)
        for st in range(1, steps_axis + 1):
            hit_pos |= _shift_mask(occ, ax_x * st, ax_y * st, ax_z * st)
            hit_neg |= _shift_mask(occ, -ax_x * st, -ax_y * st, -ax_z * st)
        psp += (hit_pos & hit_neg).astype(np.int16)

    # Candidate solvent-accessible cleft voxels: unoccupied & enclosed along >= 3 axes
    for min_psp in (4, 3, 2):
        cand_mask = (~occ) & (psp >= min_psp)
        if int(cand_mask.sum()) >= 6:
            break
    else:
        return rec_coords.mean(axis=0, keepdims=True)

    cand_ijk = np.argwhere(cand_mask)
    cand_xyz = min_xyz[None, :] + cand_ijk.astype(float) * spacing

    # Exact distance filter: 2.65 Å <= d_nearest <= 6.2 Å + local 8.0 Å burial contact count
    keep_indices = []
    contact_counts = []
    min_dists = []
    for i0 in range(0, len(cand_xyz), 256):
        chunk = cand_xyz[i0:i0 + 256]
        d2 = np.sum((chunk[:, None, :] - rec_coords[None, :, :]) ** 2, axis=-1)
        d_min = np.sqrt(d2.min(axis=1))
        n_c8 = (d2 <= 64.0).sum(axis=1)
        for local_i in range(len(chunk)):
            if 2.65 <= float(d_min[local_i]) <= 6.20 and int(n_c8[local_i]) >= 12:
                keep_indices.append(i0 + local_i)
                contact_counts.append(int(n_c8[local_i]))
                min_dists.append(float(d_min[local_i]))

    if not keep_indices:
        return cand_xyz[:min(25, len(cand_xyz))]

    filt_ijk = cand_ijk[keep_indices]
    filt_xyz = cand_xyz[keep_indices]
    filt_psp = np.array([int(psp[tuple(ijk)]) for ijk in filt_ijk], dtype=float)
    filt_c8 = np.array(contact_counts, dtype=float)
    voxel_weights = (filt_psp ** 2) * (1.0 + 0.05 * filt_c8)

    # 26-connected BFS clustering over buried cleft voxels
    ijk_to_pos: Dict[Tuple[int, int, int], int] = {
        (int(ijk[0]), int(ijk[1]), int(ijk[2])): pos for pos, ijk in enumerate(filt_ijk)
    }
    visited = set()
    best_cluster: List[int] = []
    best_score = -1.0
    nbr_26 = [
        (dx, dy, dz)
        for dx in (-1, 0, 1)
        for dy in (-1, 0, 1)
        for dz in (-1, 0, 1)
        if (dx, dy, dz) != (0, 0, 0)
    ]

    for start_idx in range(len(filt_ijk)):
        if start_idx in visited:
            continue
        queue = [start_idx]
        visited.add(start_idx)
        comp = []
        while queue:
            curr = queue.pop()
            comp.append(curr)
            cx_i, cy_i, cz_i = int(filt_ijk[curr][0]), int(filt_ijk[curr][1]), int(filt_ijk[curr][2])
            for dx, dy, dz in nbr_26:
                nb = ijk_to_pos.get((cx_i + dx, cy_i + dy, cz_i + dz))
                if nb is not None and nb not in visited:
                    visited.add(nb)
                    queue.append(nb)
        if len(comp) < 2 and len(filt_ijk) >= 6:
            continue
        c_score = float(voxel_weights[comp].sum())
        if c_score > best_score:
            best_score = c_score
            best_cluster = comp

    if not best_cluster:
        best_cluster = list(range(len(filt_ijk)))

    cluster_xyz = filt_xyz[best_cluster]
    cluster_w = voxel_weights[best_cluster]

    # Focus huge multi-lobe surface grooves onto the highest-enclosure core (~14 Å radius)
    if len(cluster_xyz) > 40:
        peak_idx = int(np.argmax(cluster_w))
        core_anchor = cluster_xyz[peak_idx]
        dists_to_peak = np.linalg.norm(cluster_xyz - core_anchor[None, :], axis=1)
        in_core = dists_to_peak <= 9.0
        if int(in_core.sum()) >= 6:
            cluster_xyz = cluster_xyz[in_core]
            cluster_w = cluster_w[in_core]

    return cluster_xyz


def _extract_chains_from_pocket_spec(
    spec: Optional[Union[str, Sequence[str]]],
) -> List[str]:
    """Extracts explicit single-character chain prefixes from `--pocket-residues` (e.g. `'A:45,B:120'`)."""
    if spec is None:
        return []
    if isinstance(spec, str):
        tokens = [t.strip() for t in re.split(r"[,;\s]+", spec) if t.strip()]
    else:
        tokens = [str(t).strip() for t in spec if str(t).strip()]
    chains_found: List[str] = []
    for tok in tokens:
        if ":" in tok:
            ch = tok.split(":", 1)[0].strip()[:1]
            if ch and ch not in chains_found:
                chains_found.append(ch)
    return chains_found


def parse_pocket_residues_spec(
    spec: Union[str, Sequence[str]],
    rec_atoms: List[dict],
) -> Tuple[List[Tuple[str, int, str]], np.ndarray]:
    """
    Parses `--pocket-residues` specifications such as `"A:315,A:318,A:381"`, `"315,318,381"`,
    `"B:Trp120"`, insertion codes `"A:100A"`, or ranges `"A:315-318"`, returning matched
    `(chain_id, res_seq, i_code)` keys and their heavy-atom coordinates.
    """
    if isinstance(spec, str):
        tokens = [t.strip() for t in re.split(r"[,;\s]+", spec) if t.strip()]
    else:
        tokens = [str(t).strip() for t in spec if str(t).strip()]

    if not tokens:
        raise ValueError("Empty --pocket-residues specification provided.")

    # Tuple format: (optional_chain, res_seq, optional_icode_or_None_for_any_in_range)
    requested: List[Tuple[Optional[str], int, Optional[str]]] = []
    for tok in tokens:
        if ":" in tok:
            ch_part, res_part = tok.split(":", 1)
            ch_opt: Optional[str] = ch_part.strip()[:1] or None
        else:
            ch_opt = None
            res_part = tok.strip()

        m_range = re.match(r"^[A-Za-z]*(\d+)\s*-\s*[A-Za-z]*(\d+)$", res_part)
        if m_range:
            r_start, r_end = int(m_range.group(1)), int(m_range.group(2))
            for r_num in range(min(r_start, r_end), max(r_start, r_end) + 1):
                requested.append((ch_opt, r_num, None))
            continue

        m_num = re.search(r"(-?\d+)([A-Za-z]?)$", res_part)
        if not m_num:
            m_num = re.search(r"(-?\d+)", res_part)
            if not m_num:
                raise ValueError(f"Could not parse residue number from --pocket-residues token '{tok}'.")
            req_ic = ""
        else:
            req_ic = m_num.group(2) or ""
        requested.append((ch_opt, int(m_num.group(1)), req_ic))

    matched_keys: Set[Tuple[str, int, str]] = set()
    matched_pts = []
    for a in rec_atoms:
        a_ic = a.get("i_code", "")
        for ch_opt, r_num, req_ic in requested:
            if a["res_seq"] != r_num:
                continue
            if ch_opt is not None and a["chain_id"] != ch_opt and a["chain_id"].upper() != ch_opt.upper():
                continue
            if req_ic is not None and a_ic.upper() != req_ic.upper():
                continue
            matched_keys.add((a["chain_id"], a["res_seq"], a_ic))
            matched_pts.append([a["x"], a["y"], a["z"]])
            break

    if not matched_pts:
        avail_chains = sorted({a["chain_id"] for a in rec_atoms})
        raise ValueError(
            f"None of the requested --pocket-residues ({spec}) matched receptor chains {avail_chains}."
        )

    return sorted(matched_keys), np.array(matched_pts, dtype=float)


# ── Receptor Chain, Biological Assembly, Ligand, Metal & Water Isolation ─────

def isolate_receptor_components(
    raw_pdb: Path,
    out_dir: Path,
    pdb_id: str,
    preferred_chain: Optional[str] = None,
    preferred_ligand: Optional[str] = None,
    keep_interface_chains: bool = False,
    interface_cutoff_A: float = 10.0,
    keep_metals: bool = False,
    metal_cutoff_A: float = 6.0,
    keep_waters: bool = False,
    water_cutoff_A: float = 5.0,
    apo: bool = False,
    box_center: Optional[Sequence[float]] = None,
    box_size: Optional[Sequence[float]] = None,
    pocket_residues_spec: Optional[Union[str, Sequence[str]]] = None,
    allow_pdb1_fetch: bool = True,
) -> dict:
    """
    Parses the raw PDB, expands crystallographic biological assembly symmetry operators when
    multi-chain / interface mode is active, selects receptor chain(s), detects holo co-crystal
    ligand (or resolves apo pocket coordinates), and extracts retained catalytic metals and
    bridging crystallographic waters within cutoff of the pocket.
    """
    raw_lines = raw_pdb.read_text(encoding="utf-8", errors="ignore").splitlines()
    asu_atoms = _parse_raw_pdb_atoms(raw_lines)

    asu_protein_chains = sorted({
        a["chain_id"]
        for a in asu_atoms
        if (a["record_type"] == "ATOM" and a["res_name"] in STANDARD_AA)
        or a["res_name"] in MODIFIED_POLYMER_AA
    })
    if not asu_protein_chains:
        raise RuntimeError(f"No standard protein ATOM records found in {raw_pdb}")

    req_chain_raw = preferred_chain.strip() if preferred_chain and preferred_chain.strip() else None
    req_all_chains = bool(req_chain_raw and req_chain_raw.upper() == "ALL")
    req_chain_list: Optional[List[str]] = None
    if req_chain_raw and not req_all_chains:
        req_chain_list = [c.strip()[:1] for c in req_chain_raw.split(",") if c.strip()]

    pocket_spec_chains = _extract_chains_from_pocket_spec(pocket_residues_spec)

    needs_bio_assembly = (
        req_all_chains
        or keep_interface_chains
        or (req_chain_list is not None and any(c not in asu_protein_chains for c in req_chain_list))
        or any(
            c not in asu_protein_chains and c.upper() not in {ac.upper() for ac in asu_protein_chains}
            for c in pocket_spec_chains
        )
    )

    all_atoms = asu_atoms
    bio_expanded = False
    if needs_bio_assembly:
        biomt_blocks = parse_remark350_biomt(raw_lines)
        if biomt_blocks:
            all_atoms, bio_expanded = expand_biological_assembly_atoms(asu_atoms, biomt_blocks)
        elif len(asu_protein_chains) == 1 and allow_pdb1_fetch:
            pdb1_lines = _fetch_rcsb_pdb1_assembly_lines(pdb_id, out_dir)
            if pdb1_lines:
                cand_atoms = _parse_raw_pdb_atoms(pdb1_lines)
                cand_chains = {
                    a["chain_id"] for a in cand_atoms
                    if a["record_type"] == "ATOM" and a["res_name"] in STANDARD_AA
                }
                if len(cand_chains) > 1:
                    first_c = asu_protein_chains[0]
                    for ca in cand_atoms:
                        ca["is_symmetry_mate"] = (ca["chain_id"] != first_c)
                    all_atoms = cand_atoms
                    bio_expanded = True

    chain_protein_atoms: Dict[str, List[dict]] = {}
    raw_het_groups: Dict[Tuple[str, str, int, str, bool], List[dict]] = {}
    het_groups: Dict[Tuple[str, str, int, str, bool], List[dict]] = {}
    metal_candidates: List[dict] = []
    water_candidates: List[dict] = []

    for a in all_atoms:
        rec = a["record_type"]
        rname = a["res_name"]
        el = a["element"]

        if (rec == "ATOM" and rname in STANDARD_AA) or rname in MODIFIED_POLYMER_AA:
            chain_protein_atoms.setdefault(a["chain_id"], []).append(a)
        elif rname in WATER_RESNAMES:
            if el == "O":
                water_candidates.append(a)
        elif rec == "HETATM" and rname not in STANDARD_AA:
            gkey = (
                rname,
                a["chain_id"],
                a["res_seq"],
                a.get("i_code", ""),
                bool(a.get("is_symmetry_mate", False)),
            )
            raw_het_groups.setdefault(gkey, []).append(a)

    # Classify grouped HETATM residues: only monoatomic/free catalytic metal ions go to metal_candidates;
    # multi-atom cofactors/metalloligands (e.g., HEM, SF4, B12, metallodrugs) stay intact in het_groups.
    for gkey, g_atoms in raw_het_groups.items():
        rname = gkey[0]
        is_free_metal = (
            (rname in CATALYTIC_METALS and len(g_atoms) == 1)
            or (len(g_atoms) == 1 and g_atoms[0]["element"] in CATALYTIC_METALS)
        )
        if is_free_metal:
            a0 = g_atoms[0]
            m_meta = CATALYTIC_METALS.get(rname) or CATALYTIC_METALS.get(a0["element"])
            if m_meta is not None:
                ma = dict(a0)
                if rname not in CATALYTIC_METALS:
                    ma["res_name"] = m_meta["element"]
                ma["metal_ad_type"] = m_meta["ad_type"]
                ma["metal_charge"] = m_meta["charge"]
                ma["element"] = m_meta["element"]
                metal_candidates.append(ma)
        elif rname not in EXCLUDED_HETATM:
            het_groups[gkey] = g_atoms

    if not chain_protein_atoms:
        raise RuntimeError(f"No standard protein chains isolated from {raw_pdb}")

    # Determine primary anchor chain
    if req_chain_list:
        valid_req = [c for c in req_chain_list if c in chain_protein_atoms]
        primary_chain = valid_req[0] if valid_req else max(
            chain_protein_atoms.keys(), key=lambda c: len(chain_protein_atoms[c])
        )
    else:
        asu_avail = [c for c in asu_protein_chains if c in chain_protein_atoms]
        pool_for_primary = asu_avail if asu_avail else list(chain_protein_atoms.keys())
        primary_chain = max(pool_for_primary, key=lambda c: len(chain_protein_atoms[c]))

    # Candidate chains before interface pruning
    if req_all_chains:
        candidate_chains = list(chain_protein_atoms.keys())
    elif req_chain_list:
        valid_req = [c for c in req_chain_list if c in chain_protein_atoms]
        candidate_chains = valid_req if valid_req else [primary_chain]
        if keep_interface_chains:
            for c in chain_protein_atoms:
                if c not in candidate_chains:
                    candidate_chains.append(c)
    elif keep_interface_chains:
        candidate_chains = list(chain_protein_atoms.keys())
    else:
        candidate_chains = [primary_chain]
        for pch in pocket_spec_chains:
            for avail_c in chain_protein_atoms:
                if (avail_c == pch or avail_c.upper() == pch.upper()) and avail_c not in candidate_chains:
                    candidate_chains.append(avail_c)

    primary_rec_coords = np.array(
        [[a["x"], a["y"], a["z"]] for a in chain_protein_atoms[primary_chain]], dtype=float
    )

    # Identify primary co-crystal ligand unless --apo was explicitly requested
    lig_res_name: Optional[str] = None
    lig_atoms: List[dict] = []
    if not apo:
        best_lig_key = None
        best_score = -1e9
        all_cand_rec_coords = np.array(
            [[a["x"], a["y"], a["z"]] for c in candidate_chains for a in chain_protein_atoms[c]],
            dtype=float,
        )
        for gkey, l_atoms in het_groups.items():
            rname, l_chain, _rseq, _icode, is_sym = gkey
            n_heavy = len(l_atoms)
            if n_heavy < 5:
                continue
            if preferred_ligand and preferred_ligand.upper() not in ("AUTO", "NONE", "APO"):
                if rname != preferred_ligand.upper():
                    continue
            l_coords = np.array([[a["x"], a["y"], a["z"]] for a in l_atoms], dtype=float)
            min_d = float(np.linalg.norm(all_cand_rec_coords[:, None, :] - l_coords[None, :, :], axis=-1).min())
            if min_d > 6.5:
                continue
            d_primary = float(np.linalg.norm(primary_rec_coords[:, None, :] - l_coords[None, :, :], axis=-1).min())
            chain_bonus = 60.0 if l_chain == primary_chain else (25.0 if l_chain in candidate_chains else 0.0)
            asu_bonus = 100.0 if not is_sym else 0.0
            score = float(n_heavy) + chain_bonus + asu_bonus - d_primary
            if score > best_score:
                best_score = score
                best_lig_key = gkey

        if best_lig_key is not None:
            lig_res_name = best_lig_key[0]
            lig_atoms = het_groups[best_lig_key]

    is_apo = bool(apo or len(lig_atoms) == 0)

    # Resolve preliminary pocket reference coordinates (for interface chain, metal & water filtering)
    prelim_cand_atoms = [a for c in candidate_chains for a in chain_protein_atoms[c]]
    box_definition_mode = "cocrystal_ligand"
    seed_pocket_keys: Optional[List[Tuple[str, int, str]]] = None
    apo_cavity_pts: Optional[np.ndarray] = None

    if box_center is not None:
        box_definition_mode = "explicit_box"
        c_pt = np.array([float(box_center[0]), float(box_center[1]), float(box_center[2])], dtype=float)
        ref_pocket_coords = c_pt[None, :]
    elif pocket_residues_spec is not None:
        box_definition_mode = "pocket_residues"
        seed_pocket_keys, ref_pocket_coords = parse_pocket_residues_spec(pocket_residues_spec, prelim_cand_atoms)
    elif not is_apo:
        box_definition_mode = "cocrystal_ligand"
        ref_pocket_coords = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=float)
    else:
        # Automated apo cavity detection (fpocket wrapper -> pure-Python 3D LIGSITE cleft detector)
        tmp_s1 = out_dir / "01_Stage1_Target_and_Pocket"
        tmp_s1.mkdir(parents=True, exist_ok=True)
        prelim_pdb = tmp_s1 / "_prelim_apo_protein.pdb"
        _write_protein_chains_pdb(prelim_cand_atoms, prelim_pdb)
        fp_pts = _try_fpocket_cavity(prelim_pdb, tmp_s1)
        if prelim_pdb.is_file():
            prelim_pdb.unlink()
        if fp_pts is not None and len(fp_pts) >= 3:
            box_definition_mode = "fpocket_cavity"
            apo_cavity_pts = fp_pts
        else:
            box_definition_mode = "geometric_grid_cavity"
            rec_xyz = np.array([[a["x"], a["y"], a["z"]] for a in prelim_cand_atoms], dtype=float)
            apo_cavity_pts = detect_druggable_cavity_pure_python(rec_xyz)
        ref_pocket_coords = apo_cavity_pts

    # Prune distant non-interface chains when `keep_interface_chains` is active (unless --chain ALL)
    if keep_interface_chains and not req_all_chains and len(candidate_chains) > 1:
        kept_chains = []
        always_keep = set(req_chain_list) if req_chain_list else {primary_chain}
        if seed_pocket_keys:
            always_keep.update(ch for ch, _, _ in seed_pocket_keys)
        for ch in candidate_chains:
            if ch in always_keep:
                kept_chains.append(ch)
                continue
            ch_xyz = np.array([[a["x"], a["y"], a["z"]] for a in chain_protein_atoms[ch]], dtype=float)
            d_min_ch = float(np.linalg.norm(ch_xyz[:, None, :] - ref_pocket_coords[None, :, :], axis=-1).min())
            if d_min_ch <= interface_cutoff_A:
                kept_chains.append(ch)
        selected_chains = kept_chains if kept_chains else [primary_chain]
    else:
        selected_chains = candidate_chains

    selected_rec_atoms = [a for ch in selected_chains for a in chain_protein_atoms[ch]]

    # Retain catalytic/structural metals within `metal_cutoff_A` of pocket/ligand (deduplicating special positions)
    retained_metals: List[dict] = []
    if keep_metals and metal_candidates:
        for mc in metal_candidates:
            m_pt = np.array([mc["x"], mc["y"], mc["z"]], dtype=float)
            d_pkt = float(np.linalg.norm(ref_pocket_coords - m_pt[None, :], axis=1).min())
            if d_pkt <= metal_cutoff_A:
                if any(
                    math.dist((mc["x"], mc["y"], mc["z"]), (em["x"], em["y"], em["z"])) < 0.50
                    for em in retained_metals
                ):
                    continue
                mc_copy = dict(mc)
                mc_copy["min_dist_to_pocket_A"] = round(d_pkt, 3)
                retained_metals.append(mc_copy)

    # Retain bridging crystallographic waters within `water_cutoff_A` of pocket/ligand
    retained_waters: List[dict] = []
    if keep_waters and water_candidates:
        rec_xyz_sel = np.array([[a["x"], a["y"], a["z"]] for a in selected_rec_atoms], dtype=float)
        used_water_ids: Set[Tuple[str, int, str]] = {
            (a["chain_id"], a["res_seq"], a.get("i_code", "")) for a in selected_rec_atoms
        }
        next_w_seq = 9001
        for wc in water_candidates:
            w_pt = np.array([wc["x"], wc["y"], wc["z"]], dtype=float)
            d_pkt = float(np.linalg.norm(ref_pocket_coords - w_pt[None, :], axis=1).min())
            if d_pkt > water_cutoff_A:
                continue
            # Bridging check: water should also be near the receptor (<= 4.5 Å), not floating in empty space
            d_rec = float(np.linalg.norm(rec_xyz_sel - w_pt[None, :], axis=1).min())
            if d_rec > 4.5:
                continue
            if any(
                math.dist((wc["x"], wc["y"], wc["z"]), (ew["x"], ew["y"], ew["z"])) < 0.80
                for ew in retained_waters
            ):
                continue
            wc_copy = dict(wc)
            wc_copy["res_name"] = "HOH"
            wc_copy["atom_name"] = "O"
            wc_copy["element"] = "O"
            w_ic = wc_copy.get("i_code", "")
            if (wc_copy["chain_id"], wc_copy["res_seq"], w_ic) in used_water_ids:
                wc_copy["res_seq"] = next_w_seq
                wc_copy["i_code"] = ""
                w_ic = ""
                next_w_seq += 1
            used_water_ids.add((wc_copy["chain_id"], wc_copy["res_seq"], w_ic))
            wc_copy["min_dist_to_pocket_A"] = round(d_pkt, 3)
            retained_waters.append(wc_copy)

    return {
        "selected_chains": selected_chains,
        "selected_chain_str": ",".join(selected_chains),
        "biological_assembly_expanded": bio_expanded,
        "is_apo": is_apo,
        "box_definition_mode": box_definition_mode,
        "cocrystal_ligand_id": lig_res_name,
        "lig_atoms": lig_atoms,
        "rec_atoms": selected_rec_atoms,
        "retained_metals": retained_metals,
        "retained_waters": retained_waters,
        "ref_pocket_coords": ref_pocket_coords,
        "seed_pocket_keys": seed_pocket_keys,
        "apo_cavity_pts": apo_cavity_pts,
    }


def _write_protein_chains_pdb(
    rec_atoms: List[dict],
    out_pdb: Path,
    extra_waters: Optional[List[dict]] = None,
) -> None:
    """Writes clean multi-chain protein `ATOM` records separated by `TER` (plus optional `HOH`)."""
    lines_out: List[str] = []
    serial = 1
    prev_chain: Optional[str] = None
    for a in rec_atoms:
        if prev_chain is not None and a["chain_id"] != prev_chain:
            lines_out.append("TER\n")
        prev_chain = a["chain_id"]
        rec_tag = "HETATM" if a["res_name"] in MODIFIED_POLYMER_AA else "ATOM"
        lines_out.append(
            format_strict_pdb_atom_or_hetatm(
                record_type=rec_tag,
                atom_serial=serial,
                atom_name=a["atom_name"],
                res_name=a["res_name"],
                chain_id=a["chain_id"],
                res_seq=a["res_seq"],
                x=a["x"],
                y=a["y"],
                z=a["z"],
                element=a["element"],
                occupancy=a.get("occupancy", 1.0),
                bfactor=a.get("bfactor", 0.0),
                i_code=a.get("i_code", ""),
            )
        )
        serial += 1
    if rec_atoms:
        lines_out.append("TER\n")

    if extra_waters:
        for w in extra_waters:
            lines_out.append(
                format_strict_pdb_atom_or_hetatm(
                    record_type="HETATM",
                    atom_serial=serial,
                    atom_name="O",
                    res_name="HOH",
                    chain_id=w["chain_id"],
                    res_seq=w["res_seq"],
                    x=w["x"],
                    y=w["y"],
                    z=w["z"],
                    element="O",
                    i_code=w.get("i_code", ""),
                )
            )
            serial += 1
        lines_out.append("TER\n")

    lines_out.append("END\n")
    out_pdb.write_text("".join(lines_out), encoding="utf-8")


# ── PDBFixer + OpenMM AMBER14/GBn2 Minimization & Topology Bond-Graph Extraction ──

def _place_water_hydrogens_geometrically(
    w_xyz: np.ndarray,
    nearby_polar_acceptors: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Places TIP3P-geometry water hydrogens (`r_OH = 0.9572 Å, theta = 104.52 deg`) around oxygen."""
    r_oh = 0.9572
    half_ang = math.radians(104.52 * 0.5)
    if len(nearby_polar_acceptors) >= 1:
        vecs = nearby_polar_acceptors - w_xyz[None, :]
        dists = np.linalg.norm(vecs, axis=1)
        order = np.argsort(dists)
        u1 = vecs[order[0]] / max(float(dists[order[0]]), 1e-6)
        if len(order) >= 2:
            v2 = vecs[order[1]] / max(float(dists[order[1]]), 1e-6)
            bis = u1 + v2
            if float(np.linalg.norm(bis)) > 1e-4:
                axis = bis / float(np.linalg.norm(bis))
            else:
                axis = u1
            perp = np.cross(u1, v2)
            if float(np.linalg.norm(perp)) < 1e-4:
                perp = np.cross(axis, np.array([1.0, 0.0, 0.0]) if abs(axis[0]) < 0.8 else np.array([0.0, 1.0, 0.0]))
            in_plane = np.cross(perp / float(np.linalg.norm(perp)), axis)
            in_plane /= max(float(np.linalg.norm(in_plane)), 1e-6)
        else:
            axis = u1
            ref = np.array([1.0, 0.0, 0.0]) if abs(axis[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            in_plane = np.cross(axis, ref)
            in_plane /= max(float(np.linalg.norm(in_plane)), 1e-6)
    else:
        axis = np.array([1.0, 0.0, 0.0], dtype=float)
        in_plane = np.array([0.0, 1.0, 0.0], dtype=float)

    h1 = w_xyz + r_oh * (math.cos(half_ang) * axis + math.sin(half_ang) * in_plane)
    h2 = w_xyz + r_oh * (math.cos(half_ang) * axis - math.sin(half_ang) * in_plane)
    return h1, h2


def repair_and_minimize_receptor(
    raw_chain_pdb: Path,
    minimized_pdb: Path,
    ph: float = 7.4,
    max_iters: int = 200,
    backbone_restraint_kcal: float = 10.0,
    retained_metals: Optional[List[dict]] = None,
    retained_waters: Optional[List[dict]] = None,
    water_restraint_kcal: float = 25.0,
) -> Tuple[dict, List[dict], Set[Tuple[int, int]]]:
    """
    Runs PDBFixer + OpenMM AMBER14 (`amber14-all.xml` + `implicit/gbn2.xml`) sidechain
    minimization with configurable backbone `(N, CA, C)` harmonic restraints.

    Safely handles retained catalytic metals and bridging crystallographic waters without
    crashing `PDBFixer.removeHeterogens` or implicit-solvent `gbn2.xml` template creation:
      - Attempts native OpenMM `amber14/tip3p.xml` + `implicit/gbn2.xml` parameterization for
        retained waters with oxygen harmonic restraints (`25.0 kcal/mol/Å²`), automatically
        falling back to WCA steric-site protection + post-minimization merge if `gbn2.xml`
        rejects explicit `HOH` templates.
      - Protects retained catalytic metal coordination spheres via smooth `CustomExternalForce`
        donor restraints + repulsive steric exclusion during minimization, then merges strict
        80-column metal `HETATM` records into `minimized_pdb`.

    Returns:
      `(minimization_info, heavy_atom_records, excluded_1_2_and_1_3_pairs)`
    """
    retained_metals = list(retained_metals or [])
    retained_waters = list(retained_waters or [])
    info = {
        "pdbfixer_applied": False,
        "openmm_minimized": False,
        "forcefield": "amber14-all.xml + implicit/gbn2.xml",
        "ph": ph,
        "max_iterations": max_iters,
        "backbone_restraint_kcal_mol_A2": round(float(backbone_restraint_kcal), 3),
        "retained_metals_count": len(retained_metals),
        "retained_waters_count": len(retained_waters),
        "water_parameterization_mode": "none",
    }

    try:
        from pdbfixer import PDBFixer
        import openmm as mm
        import openmm.app as app
        import openmm.unit as unit

        def _prepare_fixer(pdb_in: Path, keep_water: bool) -> "PDBFixer":
            # Insert TER after any residue carrying an OXT terminus if another ATOM follows in the same chain
            raw_lines = pdb_in.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
            oxt_res = {
                (ln[21:22], ln[22:27]) for ln in raw_lines
                if ln.startswith("ATOM  ") and ln[12:16].strip() == "OXT"
            }
            tmp_fix = None
            if oxt_res:
                fixed_lines = []
                prev_key = None
                for ln in raw_lines:
                    if ln.startswith("ATOM  "):
                        cur_key = (ln[21:22], ln[22:27])
                        if prev_key in oxt_res and cur_key != prev_key and cur_key[0] == prev_key[0]:
                            fixed_lines.append("TER\n")
                        prev_key = cur_key
                    elif ln.startswith("TER"):
                        prev_key = None
                    fixed_lines.append(ln)
                tmp_fix = pdb_in.with_name(f"_oxt_ter_{pdb_in.name}")
                tmp_fix.write_text("".join(fixed_lines), encoding="utf-8")
            try:
                fx = PDBFixer(filename=str(tmp_fix or pdb_in))
            finally:
                if tmp_fix is not None and tmp_fix.is_file():
                    tmp_fix.unlink()
            fx.findMissingResidues()
            chains = list(fx.topology.chains())
            keys_to_remove = []
            for key, res_list in fx.missingResidues.items():
                chain_idx, res_idx = key
                if (
                    res_idx == 0
                    or (chain_idx < len(chains) and res_idx >= len(list(chains[chain_idx].residues())))
                    or len(res_list) > 4
                ):
                    keys_to_remove.append(key)
            for k in keys_to_remove:
                del fx.missingResidues[k]

            fx.findNonstandardResidues()
            existing_ns = {res for res, _std in fx.nonstandardResidues}
            for res in fx.topology.residues():
                r_up = res.name.strip().upper()
                if r_up in NONSTANDARD_AA_FALLBACK_MAP and res not in existing_ns:
                    fx.nonstandardResidues.append((res, NONSTANDARD_AA_FALLBACK_MAP[r_up]))
                    existing_ns.add(res)
            fx.replaceNonstandardResidues()
            fx.removeHeterogens(keepWater=keep_water)
            fx.findMissingAtoms()
            fx.addMissingAtoms()
            fx.addMissingHydrogens(ph)
            return fx

        waters_in_openmm = False
        fixer = None
        system = None

        if retained_waters:
            # Write a temp PDB containing protein chains + ONLY the pre-filtered bridging waters
            tmp_water_pdb = minimized_pdb.parent / "_tmp_receptor_with_bridging_waters.pdb"
            raw_txt = raw_chain_pdb.read_text(encoding="utf-8", errors="ignore").splitlines()
            body_lines = [ln + "\n" for ln in raw_txt if not ln.startswith("END")]
            ser_w = len(body_lines) + 1
            for w in retained_waters:
                body_lines.append(
                    format_strict_pdb_atom_or_hetatm(
                        "HETATM", ser_w, "O", "HOH", w["chain_id"], w["res_seq"],
                        w["x"], w["y"], w["z"], "O", i_code=w.get("i_code", ""),
                    )
                )
                ser_w += 1
            body_lines.append("END\n")
            tmp_water_pdb.write_text("".join(body_lines), encoding="utf-8")
            try:
                fx_try = _prepare_fixer(tmp_water_pdb, keep_water=True)
                ff_try = app.ForceField("amber14-all.xml", "amber14/tip3p.xml", "implicit/gbn2.xml")
                sys_try = ff_try.createSystem(
                    fx_try.topology,
                    nonbondedMethod=app.CutoffNonPeriodic,
                    nonbondedCutoff=1.2 * unit.nanometer,
                    constraints=app.HBonds,
                    rigidWater=False,
                )
                fixer = fx_try
                system = sys_try
                waters_in_openmm = True
                info["forcefield"] = "amber14-all.xml + amber14/tip3p.xml + implicit/gbn2.xml"
                info["water_parameterization_mode"] = "openmm_tip3p_restrained_oxygen"
            except Exception:
                fixer = None
                system = None
                waters_in_openmm = False
            finally:
                if tmp_water_pdb.is_file():
                    tmp_water_pdb.unlink()

        if fixer is None or system is None:
            fixer = _prepare_fixer(raw_chain_pdb, keep_water=False)
            forcefield = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
            system = forcefield.createSystem(
                fixer.topology,
                nonbondedMethod=app.CutoffNonPeriodic,
                nonbondedCutoff=1.2 * unit.nanometer,
                constraints=app.HBonds,
            )
            if retained_waters:
                info["water_parameterization_mode"] = "wca_steric_protected_crystallographic_merge"

        info["pdbfixer_applied"] = True

        pos_nm = fixer.positions.value_in_unit(unit.nanometer)
        pos_pre_A = np.array(
            [[float(p[0]) * 10.0, float(p[1]) * 10.0, float(p[2]) * 10.0] for p in pos_nm],
            dtype=float,
        )

        # 1. Harmonic position restraints: backbone (N, CA, C), OpenMM water oxygens, and metal-coordinating donors
        pos_restraint = mm.CustomExternalForce("0.5 * k_pos * ((x - x0)^2 + (y - y0)^2 + (z - z0)^2)")
        pos_restraint.addPerParticleParameter("k_pos")
        pos_restraint.addPerParticleParameter("x0")
        pos_restraint.addPerParticleParameter("y0")
        pos_restraint.addPerParticleParameter("z0")

        k_bb_kj_nm2 = max(0.0, float(backbone_restraint_kcal)) * 418.4
        k_wat_kj_nm2 = max(0.0, float(water_restraint_kcal)) * 418.4
        k_coord_kj_nm2 = 15.0 * 418.4

        metal_pts_A = (
            np.array([[m["x"], m["y"], m["z"]] for m in retained_metals], dtype=float)
            if retained_metals
            else np.zeros((0, 3), dtype=float)
        )

        restrained_count = 0
        for atom in fixer.topology.atoms():
            idx = atom.index
            px, py, pz = float(pos_nm[idx][0]), float(pos_nm[idx][1]), float(pos_nm[idx][2])
            rname = atom.residue.name.strip().upper()
            el_sym = atom.element.symbol.upper() if atom.element is not None else ""

            if rname in WATER_RESNAMES:
                if el_sym == "O" and k_wat_kj_nm2 > 0.0:
                    pos_restraint.addParticle(idx, [k_wat_kj_nm2, px, py, pz])
                    restrained_count += 1
            elif atom.name in ("CA", "N", "C") and k_bb_kj_nm2 > 0.0:
                pos_restraint.addParticle(idx, [k_bb_kj_nm2, px, py, pz])
                restrained_count += 1
            elif len(metal_pts_A) > 0 and el_sym in ("O", "N", "S"):
                d_to_m = float(np.linalg.norm(metal_pts_A - pos_pre_A[idx][None, :], axis=1).min())
                if d_to_m <= 2.65:
                    pos_restraint.addParticle(idx, [k_coord_kj_nm2, px, py, pz])
                    restrained_count += 1

        if restrained_count > 0:
            system.addForce(pos_restraint)

        # 2. Smooth steric exclusion barriers around external fixed sites (metals + fallback waters)
        external_sites: List[Tuple[float, float, float, bool]] = [
            (m["x"] * 0.1, m["y"] * 0.1, m["z"] * 0.1, True) for m in retained_metals
        ]
        if retained_waters and not waters_in_openmm:
            external_sites.extend(
                (w["x"] * 0.1, w["y"] * 0.1, w["z"] * 0.1, False) for w in retained_waters
            )

        for sx_nm, sy_nm, sz_nm, is_metal_site in external_sites:
            site_force = mm.CustomExternalForce(
                "0.5 * k_rep * step(r_min - r) * (r_min - r)^2; "
                "r = sqrt((x - sx)^2 + (y - sy)^2 + (z - sz)^2 + 1.0e-8)"
            )
            site_force.addGlobalParameter("k_rep", 150.0 * 418.4)
            site_force.addPerParticleParameter("sx")
            site_force.addPerParticleParameter("sy")
            site_force.addPerParticleParameter("sz")
            site_force.addPerParticleParameter("r_min")
            added_site_p = 0
            for atom in fixer.topology.atoms():
                idx = atom.index
                dx = float(pos_nm[idx][0]) - sx_nm
                dy = float(pos_nm[idx][1]) - sy_nm
                dz = float(pos_nm[idx][2]) - sz_nm
                d0_nm = math.sqrt(dx * dx + dy * dy + dz * dz)
                if d0_nm > 0.85:
                    continue
                el_sym = atom.element.symbol.upper() if atom.element is not None else "C"
                if el_sym in ("H", "D"):
                    r_min = 0.185 if is_metal_site else 0.170
                elif is_metal_site and el_sym in ("O", "N", "S") and d0_nm <= 0.265:
                    r_min = max(0.175, d0_nm - 0.015)
                else:
                    r_min = 0.215 if is_metal_site else 0.245
                site_force.addParticle(idx, [sx_nm, sy_nm, sz_nm, r_min])
                added_site_p += 1
            if added_site_p > 0:
                system.addForce(site_force)

        integrator = mm.LangevinMiddleIntegrator(
            300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds
        )
        simulation = app.Simulation(fixer.topology, system, integrator)
        simulation.context.setPositions(fixer.positions)

        state_pre = simulation.context.getState(getEnergy=True)
        e_pre = state_pre.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)

        simulation.minimizeEnergy(maxIterations=max_iters)

        state_post = simulation.context.getState(getPositions=True, getEnergy=True)
        e_post = state_post.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        pos_post_qty = state_post.getPositions()
        pos_post_nm = pos_post_qty.value_in_unit(unit.nanometer)
        pos_post_A = np.array(
            [[float(p[0]) * 10.0, float(p[1]) * 10.0, float(p[2]) * 10.0] for p in pos_post_nm],
            dtype=float,
        )

        # Write minimized coordinates and merge retained metals (+ fallback waters if needed)
        tmp_openmm_pdb = minimized_pdb.parent / "_tmp_openmm_post.pdb"
        with open(tmp_openmm_pdb, "w", encoding="utf-8") as f_tmp:
            app.PDBFile.writeFile(fixer.topology, pos_post_qty, f_tmp, keepIds=True)

        written_lines = []
        max_serial = 1
        for ln in tmp_openmm_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
            if ln.startswith("END"):
                continue
            if ln.startswith(("ATOM  ", "HETATM")) and len(ln) >= 54:
                try:
                    max_serial = max(max_serial, int(ln[6:11].strip()))
                except ValueError:
                    max_serial += 1
                # Strip any spurious proton placed within 1.60 Å of a retained catalytic metal
                if len(metal_pts_A) > 0:
                    el_ln = _infer_element_from_pdb_line(ln, ln[12:16].strip(), ln[17:20].strip())
                    if el_ln in ("H", "D"):
                        try:
                            hx = float(ln[30:38].strip())
                            hy = float(ln[38:46].strip())
                            hz = float(ln[46:54].strip())
                            d_hm = float(np.linalg.norm(metal_pts_A - np.array([[hx, hy, hz]]), axis=1).min())
                            if d_hm < 1.60:
                                continue
                        except ValueError:
                            pass
            written_lines.append(ln + "\n")
        if tmp_openmm_pdb.is_file():
            tmp_openmm_pdb.unlink()

        serial_cursor = max_serial + 1
        for m in retained_metals:
            written_lines.append(
                format_strict_pdb_atom_or_hetatm(
                    "HETATM", serial_cursor, m["atom_name"], m["res_name"],
                    m["chain_id"], m["res_seq"], m["x"], m["y"], m["z"], m["element"],
                    i_code=m.get("i_code", ""),
                )
            )
            serial_cursor += 1
        if retained_metals:
            written_lines.append("TER\n")

        if retained_waters and not waters_in_openmm:
            polar_pts = np.array([
                pos_post_A[atom.index]
                for atom in fixer.topology.atoms()
                if atom.element is not None and atom.element.symbol.upper() in ("O", "N")
            ], dtype=float) if fixer.topology.getNumAtoms() > 0 else np.zeros((0, 3), dtype=float)

            for w in retained_waters:
                w_xyz = np.array([w["x"], w["y"], w["z"]], dtype=float)
                w_ic = w.get("i_code", "")
                written_lines.append(
                    format_strict_pdb_atom_or_hetatm(
                        "HETATM", serial_cursor, "O", "HOH",
                        w["chain_id"], w["res_seq"], w["x"], w["y"], w["z"], "O",
                        i_code=w_ic,
                    )
                )
                serial_cursor += 1
                near_pol = polar_pts[np.linalg.norm(polar_pts - w_xyz[None, :], axis=1) <= 4.0] if len(polar_pts) else np.zeros((0, 3))
                h1, h2 = _place_water_hydrogens_geometrically(w_xyz, near_pol)
                for h_name, h_pt in (("H1", h1), ("H2", h2)):
                    written_lines.append(
                        format_strict_pdb_atom_or_hetatm(
                            "HETATM", serial_cursor, h_name, "HOH",
                            w["chain_id"], w["res_seq"], float(h_pt[0]), float(h_pt[1]), float(h_pt[2]), "H",
                            i_code=w_ic,
                        )
                    )
                    serial_cursor += 1
            written_lines.append("TER\n")

        written_lines.append("END\n")
        minimized_pdb.write_text("".join(written_lines), encoding="utf-8")

        # 3. Extract exact 1-to-1 heavy atom pre/post records and 1-2 / 1-3 bond exclusion set B_{1-3}
        heavy_records: List[dict] = []
        topo_to_heavy: Dict[int, int] = {}
        for atom in fixer.topology.atoms():
            el_sym = atom.element.symbol.upper() if atom.element is not None else ""
            if not el_sym or el_sym in ("H", "D"):
                continue
            rname = atom.residue.name.strip().upper()
            ch_id = atom.residue.chain.id.strip() or "A"
            raw_ic = getattr(atom.residue, "insertionCode", "") or ""
            ic_str = str(raw_ic).strip()[:1]
            rid_str = str(atom.residue.id).strip()
            m_rid_exact = re.match(r"^(-?\d+)([A-Za-z]?)$", rid_str)
            if m_rid_exact:
                r_seq = int(m_rid_exact.group(1))
                if not ic_str and m_rid_exact.group(2):
                    ic_str = m_rid_exact.group(2)
            else:
                m_rid = re.search(r"(-?\d+)", rid_str)
                r_seq = int(m_rid.group(1)) if m_rid else (atom.residue.index + 1)

            h_idx = len(heavy_records)
            topo_to_heavy[atom.index] = h_idx
            is_wat = rname in WATER_RESNAMES
            is_prot = (rname in STANDARD_AA) and not is_wat
            heavy_records.append({
                "heavy_index": h_idx,
                "chain_id": ch_id,
                "res_seq": r_seq,
                "i_code": ic_str,
                "res_name": rname,
                "atom_name": atom.name.strip(),
                "element": el_sym,
                "is_protein": is_prot,
                "is_backbone": is_prot and atom.name.strip() in ("N", "CA", "C"),
                "is_water": is_wat,
                "is_metal": False,
                "pre_xyz": pos_pre_A[atom.index].copy(),
                "post_xyz": pos_post_A[atom.index].copy(),
            })

        adj: Dict[int, Set[int]] = {hi: set() for hi in range(len(heavy_records))}
        for bond in fixer.topology.bonds():
            a1, a2 = bond[0].index, bond[1].index
            if a1 in topo_to_heavy and a2 in topo_to_heavy:
                h1, h2 = topo_to_heavy[a1], topo_to_heavy[a2]
                if h1 != h2:
                    adj[h1].add(h2)
                    adj[h2].add(h1)

        excluded_1_3_pairs: Set[Tuple[int, int]] = set()
        for h1, nbrs in adj.items():
            for h2 in nbrs:
                if h1 < h2:
                    excluded_1_3_pairs.add((h1, h2))
                for h3 in adj[h2]:
                    if h1 < h3:
                        excluded_1_3_pairs.add((h1, h3))

        # Append merged retained metals (+ fallback water oxygens) to heavy_records for full receptor audit
        for m in retained_metals:
            m_xyz = np.array([m["x"], m["y"], m["z"]], dtype=float)
            heavy_records.append({
                "heavy_index": len(heavy_records),
                "chain_id": m["chain_id"],
                "res_seq": m["res_seq"],
                "i_code": m.get("i_code", ""),
                "res_name": m["res_name"],
                "atom_name": m["atom_name"],
                "element": m["element"],
                "is_protein": False,
                "is_backbone": False,
                "is_water": False,
                "is_metal": True,
                "pre_xyz": m_xyz.copy(),
                "post_xyz": m_xyz.copy(),
            })

        if retained_waters and not waters_in_openmm:
            for w in retained_waters:
                w_xyz = np.array([w["x"], w["y"], w["z"]], dtype=float)
                heavy_records.append({
                    "heavy_index": len(heavy_records),
                    "chain_id": w["chain_id"],
                    "res_seq": w["res_seq"],
                    "i_code": w.get("i_code", ""),
                    "res_name": "HOH",
                    "atom_name": "O",
                    "element": "O",
                    "is_protein": False,
                    "is_backbone": False,
                    "is_water": True,
                    "is_metal": False,
                    "pre_xyz": w_xyz.copy(),
                    "post_xyz": w_xyz.copy(),
                })

        info["openmm_minimized"] = True
        info["energy_pre_kcal_mol"] = round(float(e_pre), 2)
        info["energy_post_kcal_mol"] = round(float(e_post), 2)
        return info, heavy_records, excluded_1_3_pairs

    except Exception as exc:
        raise RuntimeError(
            f"[Stage 1 Physics Error] PDBFixer / OpenMM sidechain minimization failed: {exc}."
        ) from exc


# ── Rigid Receptor PDBQT Compilation (Supporting Retained Metals & Waters) ───

def _compile_pdb_line_to_ad4_pdbqt(line: str) -> Optional[str]:
    """Compiles a single PDB `ATOM` or `HETATM` line into a rigid AutoDock4/Vina PDBQT record."""
    if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 54:
        return None

    AROMATIC_ATOMS = {
        ("PHE", "CG"), ("PHE", "CD1"), ("PHE", "CD2"), ("PHE", "CE1"), ("PHE", "CE2"), ("PHE", "CZ"),
        ("TYR", "CG"), ("TYR", "CD1"), ("TYR", "CD2"), ("TYR", "CE1"), ("TYR", "CE2"), ("TYR", "CZ"),
        ("TRP", "CG"), ("TRP", "CD1"), ("TRP", "CD2"), ("TRP", "CE2"), ("TRP", "CE3"),
        ("TRP", "CZ2"), ("TRP", "CZ3"), ("TRP", "CH2"),
        ("HIS", "CG"), ("HIS", "CD2"), ("HIS", "CE1"),
        ("HID", "CG"), ("HID", "CD2"), ("HID", "CE1"),
        ("HIE", "CG"), ("HIE", "CD2"), ("HIE", "CE1"),
        ("HIP", "CG"), ("HIP", "CD2"), ("HIP", "CE1"),
    }

    atom_name = line[12:16].strip()
    res_name = line[17:20].strip().upper()
    el = _infer_element_from_pdb_line(line, atom_name, res_name)

    if res_name in CATALYTIC_METALS or (line.startswith("HETATM") and el in CATALYTIC_METALS):
        m_info = CATALYTIC_METALS.get(res_name) or CATALYTIC_METALS[el]
        ad_type = m_info["ad_type"]
        charge = float(m_info["charge"])
    elif res_name in WATER_RESNAMES:
        if el == "O":
            ad_type = "OA"
            charge = -0.834
        elif el in ("H", "D"):
            ad_type = "HD"
            charge = +0.417
        else:
            return None
    elif el in ("H", "D"):
        if not any(atom_name.startswith(p) for p in ("H", "HN", "HG", "HH", "HD", "HE", "HZ", "1H", "2H", "3H")):
            return None
        if atom_name.startswith(("HA", "HB", "HG1", "HG2", "HD1", "HD2", "HE1", "HE2", "HE3")):
            if res_name not in (
                "HIS", "HID", "HIE", "HIP", "TRP", "TYR", "SER", "THR",
                "CYS", "ASN", "GLN", "LYS", "ARG",
            ):
                return None
        ad_type = "HD"
        charge = 0.160
    elif el == "C":
        ad_type = "A" if (res_name, atom_name) in AROMATIC_ATOMS else "C"
        charge = 0.050
    elif el == "O":
        ad_type = "OA"
        charge = -0.550 if atom_name in ("O", "OD1", "OD2", "OE1", "OE2", "OXT") else -0.390
    elif el == "N":
        ad_type = "NA" if (res_name in ("HIS", "HID", "HIE") and atom_name in ("ND1", "NE2")) else "N"
        charge = -0.350
    elif el == "S":
        ad_type = "SA" if res_name == "CYS" else "S"
        charge = -0.180
    elif el == "SE":
        ad_type = "S"
        charge = -0.150
    elif el == "CL":
        ad_type = "Cl"
        charge = -0.100
    elif el == "BR":
        ad_type = "Br"
        charge = -0.080
    elif el in ("F", "P", "I"):
        ad_type = el
        charge = -0.150 if el == "F" else 0.100
    else:
        ad_type = el[:2].capitalize()
        charge = 0.000

    base_cols = line[:54]
    return f"{base_cols}  1.00  0.00    {charge:+6.3f} {ad_type:<2s}\n"


def _postprocess_obabel_receptor_pdbqt(
    minimized_pdb: Path,
    out_pdbqt: Path,
    retained_metals: List[dict],
    retained_waters: List[dict],
) -> None:
    """
    Ensures OpenBabel `-xr` rigid receptor PDBQT output:
      1. Contains no stray torsion-tree tags (`ROOT`, `BRANCH`, `MODEL`),
      2. Preserves accurate formal charges & case-sensitive AD4 atom types (`Zn`, `Mg`, `Fe`...)
         on retained catalytic metals,
      3. Preserves retained bridging crystallographic waters (`OA`/`HD`) even if OpenBabel
         omitted `HOH` records during `-xr` conversion.
    """
    forbidden_prefixes = ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF", "MODEL", "ENDMDL")
    cleaned: List[str] = []
    present_coords: List[Tuple[float, float, float]] = []

    for ln in out_pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith(forbidden_prefixes):
            continue
        if ln.startswith(("ATOM  ", "HETATM")) and len(ln) >= 54:
            rname = ln[17:20].strip().upper()
            try:
                x = float(ln[30:38].strip())
                y = float(ln[38:46].strip())
                z = float(ln[46:54].strip())
                present_coords.append((x, y, z))
            except ValueError:
                x = y = z = 0.0

            if rname in CATALYTIC_METALS:
                patched = _compile_pdb_line_to_ad4_pdbqt(ln)
                if patched is not None:
                    cleaned.append(patched)
                    continue
        cleaned.append(ln + "\n")

    # Append any retained metal or retained water lines from minimized_pdb that OpenBabel skipped
    if retained_metals or retained_waters:
        pts_arr = np.array(present_coords, dtype=float) if present_coords else np.zeros((0, 3), dtype=float)
        appended: List[str] = []
        for mln in minimized_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
            if not mln.startswith(("ATOM  ", "HETATM")) or len(mln) < 54:
                continue
            rname = mln[17:20].strip().upper()
            if rname not in CATALYTIC_METALS and rname not in WATER_RESNAMES:
                continue
            if rname in CATALYTIC_METALS and not retained_metals:
                continue
            if rname in WATER_RESNAMES and not retained_waters:
                continue
            try:
                mx = float(mln[30:38].strip())
                my = float(mln[38:46].strip())
                mz = float(mln[46:54].strip())
            except ValueError:
                continue
            if len(pts_arr) > 0:
                d_min = float(np.linalg.norm(pts_arr - np.array([[mx, my, mz]]), axis=1).min())
                if d_min < 0.15:
                    continue
            compiled = _compile_pdb_line_to_ad4_pdbqt(mln)
            if compiled is not None:
                appended.append(compiled)

        if appended:
            cleaned = [ln for ln in cleaned if not ln.startswith("END")]
            cleaned.extend(appended)

    out_pdbqt.write_text("".join(cleaned), encoding="utf-8")


def prepare_receptor_pdbqt(
    minimized_pdb: Path,
    out_pdbqt: Path,
    retained_metals: Optional[List[dict]] = None,
    retained_waters: Optional[List[dict]] = None,
) -> str:
    """Converts the pH 7.4 minimized receptor PDB into a rigid AutoDock Vina `.pdbqt` file."""
    metals = list(retained_metals or [])
    waters = list(retained_waters or [])

    obabel_bin = shutil.which("obabel")
    if obabel_bin:
        cmd = [obabel_bin, "-ipdb", str(minimized_pdb), "-opdbqt", "-O", str(out_pdbqt), "-xr"]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0 and out_pdbqt.is_file() and out_pdbqt.stat().st_size > 500:
            _postprocess_obabel_receptor_pdbqt(minimized_pdb, out_pdbqt, metals, waters)
            return "OpenBabel (-xr rigid receptor)"

    lines_out = []
    for line in minimized_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
        compiled = _compile_pdb_line_to_ad4_pdbqt(line)
        if compiled is not None:
            lines_out.append(compiled)

    out_pdbqt.write_text("".join(lines_out), encoding="utf-8")
    return "AnCore AD4 United-Atom Receptor Compiler"


# ── True Intra-Receptor Steric Clash Check (Eq. 2), Pocket Mapping & RMSDs ───

def evaluate_intra_receptor_clash_gate(
    heavy_records: List[dict],
    excluded_1_3_pairs: Set[Tuple[int, int]],
    clash_cutoff_A: float = 2.10,
    metal_coord_min_A: float = 1.65,
) -> dict:
    """
    Evaluates Manuscript Eq. 2:
        d_min = min_{(i, j) not in B_{1-3}} ||r_i - r_j||_2 >= clash_cutoff_A (2.10 Å)

    Excludes all 1-2 covalently bonded and 1-3 two-bond heavy-atom angle pairs from OpenMM's
    topology bond graph (`excluded_1_3_pairs`), and treats dative metal-heteroatom coordination
    bonds (`M ... O/N/S`, 1.65 - 2.60 Å) appropriately so catalytic Zn/Mg/Fe sites are not
    misclassified as organic steric clashes.
    """
    n_heavy = len(heavy_records)
    if n_heavy < 2:
        return {
            "status": "PASS",
            "threshold_A": round(float(clash_cutoff_A), 3),
            "min_nonbonded_heavy_dist_A": 99.0,
            "clash_pair_count": 0,
            "excluded_1_2_and_1_3_pairs": len(excluded_1_3_pairs),
            "metal_coordination_pairs_exempted": 0,
            "worst_pair": None,
        }

    coords = np.array([r["post_xyz"] for r in heavy_records], dtype=float)
    min_nonbonded = 999.0
    clash_count = 0
    metal_exempt_count = 0
    worst_pair: Optional[dict] = None

    block = 256
    for i0 in range(0, n_heavy, block):
        i1 = min(n_heavy, i0 + block)
        sub = coords[i0:i1]
        # Only need j > i, so compare against coords[i0:]
        tail = coords[i0:]
        diff = sub[:, None, :] - tail[None, :, :]
        dist_mat = np.sqrt(np.sum(diff * diff, axis=-1))

        for local_i in range(i1 - i0):
            gi = i0 + local_i
            ri = heavy_records[gi]
            row_d = dist_mat[local_i]
            # Start j at local_i + 1 so gj > gi
            close_rel = np.where(row_d[local_i + 1:] <= 6.0)[0]
            for rel in close_rel:
                gj = gi + 1 + int(rel)
                if (gi, gj) in excluded_1_3_pairs:
                    continue
                d_val = float(row_d[local_i + 1 + int(rel)])
                rj = heavy_records[gj]

                # Defensive disulfide SG-SG safeguard (in case a stretched disulfide wasn't in bonds)
                if (
                    ri["res_name"] in ("CYS", "CYX")
                    and rj["res_name"] in ("CYS", "CYX")
                    and ri["atom_name"] == "SG"
                    and rj["atom_name"] == "SG"
                    and 1.80 <= d_val <= 2.20
                ):
                    continue

                # Dative metal-donor coordination bond handling (M ... O/N/S)
                if ri["is_metal"] != rj["is_metal"]:
                    other = rj if ri["is_metal"] else ri
                    if other["element"] in ("O", "N", "S"):
                        if d_val >= metal_coord_min_A:
                            if d_val < clash_cutoff_A:
                                metal_exempt_count += 1
                            continue
                        else:
                            clash_count += 1
                            if d_val < min_nonbonded:
                                min_nonbonded = d_val
                                worst_pair = {
                                    "atom_1": f"{ri['chain_id']}:{ri['res_name']}{ri['res_seq']}{ri.get('i_code', '')}.{ri['atom_name']}",
                                    "atom_2": f"{rj['chain_id']}:{rj['res_name']}{rj['res_seq']}{rj.get('i_code', '')}.{rj['atom_name']}",
                                    "distance_A": round(d_val, 3),
                                }
                            continue

                if d_val < clash_cutoff_A:
                    clash_count += 1
                if d_val < min_nonbonded:
                    min_nonbonded = d_val
                    worst_pair = {
                        "atom_1": f"{ri['chain_id']}:{ri['res_name']}{ri['res_seq']}{ri.get('i_code', '')}.{ri['atom_name']}",
                        "atom_2": f"{rj['chain_id']}:{rj['res_name']}{rj['res_seq']}{rj.get('i_code', '')}.{rj['atom_name']}",
                        "distance_A": round(d_val, 3),
                    }

    if min_nonbonded > 900.0:
        # Fallback global scan if no nonbonded heavy pair fell within 6.0 Å
        for i0 in range(0, n_heavy, block):
            i1 = min(n_heavy, i0 + block)
            dist_mat = np.sqrt(np.sum((coords[i0:i1, None, :] - coords[None, :, :]) ** 2, axis=-1))
            for local_i in range(i1 - i0):
                gi = i0 + local_i
                for gj in range(gi + 1, n_heavy):
                    if (gi, gj) not in excluded_1_3_pairs:
                        d_val = float(dist_mat[local_i, gj])
                        if d_val < min_nonbonded:
                            min_nonbonded = d_val

    passed = bool(clash_count == 0 and min_nonbonded >= clash_cutoff_A)
    return {
        "status": "PASS" if passed else "FAIL",
        "threshold_A": round(float(clash_cutoff_A), 3),
        "min_nonbonded_heavy_dist_A": round(float(min_nonbonded), 3),
        "clash_pair_count": int(clash_count),
        "excluded_1_2_and_1_3_pairs": int(len(excluded_1_3_pairs)),
        "metal_coordination_pairs_exempted": int(metal_exempt_count),
        "worst_pair": worst_pair,
    }


def compute_pocket_box_and_structural_metrics(
    heavy_records: List[dict],
    selected_chains: List[str],
    is_apo: bool,
    box_definition_mode: str,
    lig_atoms: List[dict],
    pocket_cutoff_A: float = 5.0,
    box_padding_A: float = 4.0,
    s_min_A: float = 16.0,
    s_max_A: float = 24.0,
    explicit_center: Optional[Sequence[float]] = None,
    explicit_size: Optional[Sequence[float]] = None,
    seed_pocket_keys: Optional[List[Tuple[str, int, str]]] = None,
    apo_cavity_pts: Optional[np.ndarray] = None,
    clash_cutoff_A: float = 2.10,
) -> dict:
    """
    Computes:
      1. 5.0 Å active-site pocket residue table (multi-chain & insertion-code aware),
      2. 3D search box `(center, size, volume)` across holo & all 3 apo/custom modes,
      3. Honest post-minimization `receptor_ligand_clearance_A` (`None` in apo mode),
      4. Exact 1-to-1 pre- vs. post-minimization `binding_site_heavy_atom_rmsd_A`,
         `receptor_heavy_atom_rmsd_A`, and `backbone_heavy_atom_rmsd_A`.
    """
    multi_chain = len(selected_chains) > 1
    protein_heavy = [r for r in heavy_records if r["is_protein"]]

    # 1. Determine 3D docking box & reference pocket probe coordinates for 5.0 Å shell mapping
    if explicit_center is not None:
        center = np.array(
            [float(explicit_center[0]), float(explicit_center[1]), float(explicit_center[2])],
            dtype=float,
        )
        if explicit_size is not None:
            size = np.array(
                [float(explicit_size[0]), float(explicit_size[1]), float(explicit_size[2])],
                dtype=float,
            )
        else:
            size = np.array([20.0, 20.0, 20.0], dtype=float)

        # Sample interior pocket probe points inside the explicit box (or center itself)
        prot_xyz = np.array([r["post_xyz"] for r in protein_heavy], dtype=float) if protein_heavy else center[None, :]
        grid_offsets = np.mgrid[-3.0:3.01:1.5, -3.0:3.01:1.5, -3.0:3.01:1.5].reshape(3, -1).T
        cand_probes = center[None, :] + grid_offsets
        d_probes = np.linalg.norm(cand_probes[:, None, :] - prot_xyz[None, :, :], axis=-1).min(axis=1)
        valid_probes = cand_probes[(d_probes >= 2.4) & (d_probes <= 5.5)]
        shell_ref_coords = valid_probes if len(valid_probes) > 0 else center[None, :]

    elif seed_pocket_keys is not None:
        seed_set = set(seed_pocket_keys)
        seed_xyz = np.array(
            [
                r["post_xyz"]
                for r in protein_heavy
                if (r["chain_id"], r["res_seq"], r.get("i_code", "")) in seed_set
            ],
            dtype=float,
        )
        if len(seed_xyz) == 0:
            seed_xyz = np.array([r["post_xyz"] for r in protein_heavy], dtype=float)
        min_xyz = seed_xyz.min(axis=0)
        max_xyz = seed_xyz.max(axis=0)
        center = 0.5 * (min_xyz + max_xyz)
        if explicit_size is not None:
            size = np.array(
                [float(explicit_size[0]), float(explicit_size[1]), float(explicit_size[2])],
                dtype=float,
            )
        else:
            span = max_xyz - min_xyz
            size = np.minimum(max(s_max_A, 26.0), np.maximum(s_min_A, span + 2.0 * box_padding_A))
        shell_ref_coords = seed_xyz

    elif not is_apo and len(lig_atoms) > 0:
        lig_coords = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=float)
        min_xyz = lig_coords.min(axis=0)
        max_xyz = lig_coords.max(axis=0)
        center = 0.5 * (min_xyz + max_xyz)
        if explicit_size is not None:
            size = np.array(
                [float(explicit_size[0]), float(explicit_size[1]), float(explicit_size[2])],
                dtype=float,
            )
        else:
            span = max_xyz - min_xyz
            size = np.minimum(s_max_A, np.maximum(s_min_A, span + 2.0 * box_padding_A))
        shell_ref_coords = lig_coords

    else:
        cav_pts = apo_cavity_pts
        if cav_pts is None or len(cav_pts) == 0:
            prot_xyz = np.array([r["post_xyz"] for r in protein_heavy], dtype=float)
            cav_pts = detect_druggable_cavity_pure_python(prot_xyz)
        min_xyz = cav_pts.min(axis=0)
        max_xyz = cav_pts.max(axis=0)
        center = cav_pts.mean(axis=0)
        if explicit_size is not None:
            size = np.array(
                [float(explicit_size[0]), float(explicit_size[1]), float(explicit_size[2])],
                dtype=float,
            )
        else:
            span = max_xyz - min_xyz
            pad_eff = min(box_padding_A, 3.0)
            size = np.minimum(s_max_A, np.maximum(s_min_A, span + 2.0 * pad_eff))
        shell_ref_coords = cav_pts

    volume = float(size[0] * size[1] * size[2])

    # 2. Map 5.0 Å active-site pocket residues grouped by (chain_id, res_seq, i_code, res_name)
    res_groups: Dict[Tuple[str, int, str, str], List[np.ndarray]] = {}
    for r in protein_heavy:
        key = (r["chain_id"], r["res_seq"], r.get("i_code", ""), r["res_name"])
        res_groups.setdefault(key, []).append(r["post_xyz"])

    pocket_residues = []
    for (chain_id, res_seq, i_code, res_name), atom_pts in sorted(
        res_groups.items(), key=lambda item: (item[0][0], item[0][1], item[0][2])
    ):
        r_pts = np.vstack(atom_pts)
        min_d = float(np.linalg.norm(r_pts[:, None, :] - shell_ref_coords[None, :, :], axis=-1).min())
        if min_d <= pocket_cutoff_A:
            res_label = (
                f"{chain_id}:{res_name.capitalize()}{res_seq}{i_code}"
                if multi_chain
                else f"{res_name.capitalize()}{res_seq}{i_code}"
            )
            pocket_residues.append({
                "residue_id": res_label,
                "res_name": res_name,
                "chain_id": chain_id,
                "res_seq": res_seq,
                "i_code": i_code,
                "chemical_class": RESIDUE_CLASS_MAP.get(res_name, "Hydrophobic"),
                "min_distance_A": round(min_d, 3),
                "min_dist_A": round(min_d, 3),
                "heavy_atom_count": len(atom_pts),
            })

    # 3. Post-minimization receptor-ligand heavy-atom clearance (None / N/A_APO in apo mode)
    if not is_apo and len(lig_atoms) > 0:
        lig_coords = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=float)
        non_metal_heavy = [r["post_xyz"] for r in heavy_records if not r["is_metal"]]
        metal_heavy = [r["post_xyz"] for r in heavy_records if r["is_metal"]]

        if non_metal_heavy:
            nm_arr = np.vstack(non_metal_heavy)
            clearance_val = round(
                float(np.linalg.norm(nm_arr[:, None, :] - lig_coords[None, :, :], axis=-1).min()),
                3,
            )
        else:
            clearance_val = round(
                float(min((r["min_distance_A"] for r in pocket_residues), default=3.0)),
                3,
            )

        metal_lig_min: Optional[float] = None
        if metal_heavy:
            m_arr = np.vstack(metal_heavy)
            metal_lig_min = round(
                float(np.linalg.norm(m_arr[:, None, :] - lig_coords[None, :, :], axis=-1).min()),
                3,
            )

        metal_ok = (metal_lig_min is None) or (metal_lig_min >= 1.65)
        clearance_passed = bool(clearance_val >= clash_cutoff_A and metal_ok)
        clearance_gate = {
            "status": "PASS" if clearance_passed else "FAIL",
            "threshold_A": round(float(clash_cutoff_A), 3),
            "min_clearance_A": clearance_val,
            "metal_ligand_min_dist_A": metal_lig_min,
        }
        receptor_ligand_clearance_A: Optional[float] = clearance_val
    else:
        receptor_ligand_clearance_A = None
        clearance_gate = {
            "status": "N/A_APO",
            "threshold_A": round(float(clash_cutoff_A), 3),
            "min_clearance_A": None,
            "metal_ligand_min_dist_A": None,
        }

    # 4. Exact 1-to-1 pre- vs. post-minimization heavy-atom RMSDs (receptor, backbone & 5.0 Å binding site)
    if protein_heavy:
        pre_all = np.vstack([r["pre_xyz"] for r in protein_heavy])
        post_all = np.vstack([r["post_xyz"] for r in protein_heavy])
        rec_rmsd_A = float(np.sqrt(np.mean(np.sum((post_all - pre_all) ** 2, axis=1))))
    else:
        rec_rmsd_A = 0.0

    bb_heavy = [r for r in protein_heavy if r["is_backbone"]]
    if bb_heavy:
        pre_bb = np.vstack([r["pre_xyz"] for r in bb_heavy])
        post_bb = np.vstack([r["post_xyz"] for r in bb_heavy])
        bb_rmsd_A = float(np.sqrt(np.mean(np.sum((post_bb - pre_bb) ** 2, axis=1))))
    else:
        bb_rmsd_A = 0.0

    pocket_key_set = {(r["chain_id"], r["res_seq"], r.get("i_code", "")) for r in pocket_residues}
    bs_heavy = [
        r for r in protein_heavy
        if (r["chain_id"], r["res_seq"], r.get("i_code", "")) in pocket_key_set
    ]
    if not bs_heavy and protein_heavy:
        # Fallback if explicit box sat slightly outside 5.0 Å: atoms within half-box + 3 Å of center
        rad_fb = float(np.max(size)) * 0.5 + 3.0
        bs_heavy = [
            r for r in protein_heavy
            if float(np.linalg.norm(r["post_xyz"] - center)) <= rad_fb
        ]
    if bs_heavy:
        pre_bs = np.vstack([r["pre_xyz"] for r in bs_heavy])
        post_bs = np.vstack([r["post_xyz"] for r in bs_heavy])
        bs_rmsd_A = float(np.sqrt(np.mean(np.sum((post_bs - pre_bs) ** 2, axis=1))))
    else:
        bs_rmsd_A = rec_rmsd_A

    return {
        "pocket_residues": pocket_residues,
        "pocket_residue_count": len(pocket_residues),
        "receptor_ligand_clearance_A": receptor_ligand_clearance_A,
        "post_minimization_closest_heavy_atom_A": receptor_ligand_clearance_A,
        "receptor_ligand_clearance_gate": clearance_gate,
        "binding_site_heavy_atom_rmsd_A": round(bs_rmsd_A, 4),
        "receptor_heavy_atom_rmsd_A": round(rec_rmsd_A, 4),
        "backbone_heavy_atom_rmsd_A": round(bb_rmsd_A, 4),
        "shell_ref_coords": shell_ref_coords,
        "docking_box": {
            "center_x": round(float(center[0]), 3),
            "center_y": round(float(center[1]), 3),
            "center_z": round(float(center[2]), 3),
            "size_x": round(float(size[0]), 1),
            "size_y": round(float(size[1]), 1),
            "size_z": round(float(size[2]), 1),
            "padding_A": round(float(box_padding_A), 2),
            "volume_A3": round(volume, 1),
        },
    }


# ── Main End-to-End Stage 1 Pipeline Entrypoints ─────────────────────────────

def _resolve_keep_waters_arg(
    keep_waters: Union[bool, float, str, None],
    water_cutoff_A: Optional[float] = None,
) -> Tuple[bool, float]:
    """Normalizes `--keep-waters` (boolean or float cutoff) + `--water-cutoff` into `(flag, cutoff_A)`."""
    default_cut = 5.0
    if isinstance(keep_waters, bool):
        if keep_waters:
            cut = float(water_cutoff_A) if water_cutoff_A is not None else default_cut
            return True, cut
        if water_cutoff_A is not None and float(water_cutoff_A) > 0.0:
            return True, float(water_cutoff_A)
        return False, default_cut

    if isinstance(keep_waters, (int, float)):
        val = float(keep_waters)
        if val <= 0.0:
            return False, default_cut
        cut = float(water_cutoff_A) if water_cutoff_A is not None else val
        return True, cut

    if isinstance(keep_waters, str):
        s = keep_waters.strip().lower()
        if s in ("", "false", "0", "no", "none", "off"):
            return False, default_cut
        if s in ("true", "yes", "on"):
            cut = float(water_cutoff_A) if water_cutoff_A is not None else default_cut
            return True, cut
        val = float(s)
        if val <= 0.0:
            return False, default_cut
        cut = float(water_cutoff_A) if water_cutoff_A is not None else val
        return True, cut

    if water_cutoff_A is not None and float(water_cutoff_A) > 0.0:
        return True, float(water_cutoff_A)
    return False, default_cut


def run_stage1_target_prep(
    pdb_id: Optional[str] = None,
    out_dir: Union[str, Path] = Path("workspaces"),
    local_pdb: Optional[Union[str, Path]] = None,
    preferred_chain: Optional[str] = None,
    preferred_ligand: Optional[str] = None,
    ph: float = 7.4,
    pocket_cutoff_A: float = 5.0,
    box_padding_A: float = 4.0,
    search_dirs: Optional[List[Union[str, Path]]] = None,
    keep_interface_chains: bool = False,
    interface_cutoff_A: float = 10.0,
    keep_metals: bool = False,
    metal_cutoff_A: float = 6.0,
    keep_waters: Union[bool, float] = False,
    water_cutoff_A: Optional[float] = None,
    apo: bool = False,
    box_center: Optional[Sequence[float]] = None,
    box_size: Optional[Sequence[float]] = None,
    pocket_residues_spec: Optional[Union[str, Sequence[str]]] = None,
    backbone_restraint_kcal: float = 10.0,
    max_iters: int = 200,
    clash_cutoff_A: float = 2.10,
    strict_gate: bool = False,
    # Convenient parameter aliases for interactive / notebook callers
    chain: Optional[str] = None,
    ligand: Optional[str] = None,
    center: Optional[Sequence[float]] = None,
    size: Optional[Sequence[float]] = None,
    pocket_residues: Optional[Union[str, Sequence[str]]] = None,
) -> dict:
    """Executes Stage 1 v2.0 end-to-end for a single target and writes all manifests & PDB/CSV files."""
    local_pdb_path = Path(local_pdb) if local_pdb is not None else None
    resolved_pid = derive_pdb_id(pdb_id, local_pdb_path)
    out_dir_path = Path(out_dir).resolve()

    eff_chain = preferred_chain if preferred_chain is not None else chain
    eff_ligand = preferred_ligand if preferred_ligand is not None else ligand
    eff_center = box_center if box_center is not None else center
    eff_size = box_size if box_size is not None else size
    eff_pocket_spec = pocket_residues_spec if pocket_residues_spec is not None else pocket_residues
    keep_waters_flag, eff_water_cutoff_A = _resolve_keep_waters_arg(keep_waters, water_cutoff_A)

    s1_dir = out_dir_path / "01_Stage1_Target_and_Pocket"
    s1_dir.mkdir(parents=True, exist_ok=True)

    search_paths = [Path(p) for p in search_dirs] if search_dirs is not None else None
    raw_pdb = fetch_or_locate_raw_pdb(resolved_pid, local_pdb_path, out_dir_path, search_dirs=search_paths)

    comp = isolate_receptor_components(
        raw_pdb=raw_pdb,
        out_dir=out_dir_path,
        pdb_id=resolved_pid,
        preferred_chain=eff_chain,
        preferred_ligand=eff_ligand,
        keep_interface_chains=keep_interface_chains,
        interface_cutoff_A=interface_cutoff_A,
        keep_metals=keep_metals,
        metal_cutoff_A=metal_cutoff_A,
        keep_waters=keep_waters_flag,
        water_cutoff_A=eff_water_cutoff_A,
        apo=apo,
        box_center=eff_center,
        box_size=eff_size,
        pocket_residues_spec=eff_pocket_spec,
        allow_pdb1_fetch=(local_pdb_path is None),
    )

    is_apo = comp["is_apo"]
    lig_res_name = comp["cocrystal_ligand_id"]
    lig_atoms = comp["lig_atoms"]
    raw_rec_atoms = comp["rec_atoms"]
    retained_metals = comp["retained_metals"]
    retained_waters = comp["retained_waters"]
    selected_chains = comp["selected_chains"]

    raw_chain_pdb = s1_dir / "receptor_isolated_chain.pdb"
    _write_protein_chains_pdb(raw_rec_atoms, raw_chain_pdb)

    cocrystal_pdb_path: Optional[Path] = None
    s1_cocrystal = s1_dir / "cocrystal_reference_ligand.pdb"
    s2_dir = out_dir_path / "02_Stage2_Redocking_Gate"
    s2_cocrystal = s2_dir / "cocrystal_reference_ligand.pdb"

    if not is_apo and len(lig_atoms) > 0:
        with open(s1_cocrystal, "w", encoding="utf-8") as fl:
            for idx, a in enumerate(lig_atoms, start=1):
                fl.write(
                    format_strict_pdb_hetatm(
                        idx, a["atom_name"], a["x"], a["y"], a["z"],
                        a["element"], res_name=lig_res_name or "LIG", chain_id="L", res_seq=1,
                    )
                )
            fl.write("END\n")
        s2_dir.mkdir(parents=True, exist_ok=True)
        s2_cocrystal.write_bytes(s1_cocrystal.read_bytes())
        cocrystal_pdb_path = s1_cocrystal
    else:
        # Apo mode: never write a fake 1-atom C1 ligand; remove stale files if re-running in place
        for stale_f in (s1_cocrystal, s2_cocrystal):
            if stale_f.is_file():
                stale_f.unlink()

    minimized_pdb = s1_dir / "receptor_prepared_pH74_minimized.pdb"
    min_info, heavy_records, excluded_1_3_pairs = repair_and_minimize_receptor(
        raw_chain_pdb=raw_chain_pdb,
        minimized_pdb=minimized_pdb,
        ph=ph,
        max_iters=max_iters,
        backbone_restraint_kcal=backbone_restraint_kcal,
        retained_metals=retained_metals,
        retained_waters=retained_waters,
    )

    receptor_pdbqt = s1_dir / "receptor_prepared.pdbqt"
    pdbqt_compiler = prepare_receptor_pdbqt(
        minimized_pdb=minimized_pdb,
        out_pdbqt=receptor_pdbqt,
        retained_metals=retained_metals,
        retained_waters=retained_waters,
    )

    intra_clash_gate = evaluate_intra_receptor_clash_gate(
        heavy_records=heavy_records,
        excluded_1_3_pairs=excluded_1_3_pairs,
        clash_cutoff_A=clash_cutoff_A,
    )

    pocket_data = compute_pocket_box_and_structural_metrics(
        heavy_records=heavy_records,
        selected_chains=selected_chains,
        is_apo=is_apo,
        box_definition_mode=comp["box_definition_mode"],
        lig_atoms=lig_atoms,
        pocket_cutoff_A=pocket_cutoff_A,
        box_padding_A=box_padding_A,
        explicit_center=eff_center,
        explicit_size=eff_size,
        seed_pocket_keys=comp["seed_pocket_keys"],
        apo_cavity_pts=comp["apo_cavity_pts"],
        clash_cutoff_A=clash_cutoff_A,
    )

    min_info["binding_site_heavy_atom_rmsd_A"] = pocket_data["binding_site_heavy_atom_rmsd_A"]
    min_info["receptor_heavy_atom_rmsd_A"] = pocket_data["receptor_heavy_atom_rmsd_A"]
    min_info["backbone_heavy_atom_rmsd_A"] = pocket_data["backbone_heavy_atom_rmsd_A"]

    clearance_gate = pocket_data["receptor_ligand_clearance_gate"]
    overall_gate_passed = (
        intra_clash_gate["status"] == "PASS"
        and clearance_gate["status"] in ("PASS", "N/A_APO")
    )
    clash_gate_verdict = "PASS" if overall_gate_passed else "FAIL"

    # Write 5.0 Å binding pocket shell PDB filtering strictly by (chain_id, res_seq, i_code) tuple
    pocket_res_keys: Set[Tuple[str, int, str]] = {
        (r["chain_id"], int(r["res_seq"]), r.get("i_code", ""))
        for r in pocket_data["pocket_residues"]
    }
    shell_ref_pts = pocket_data["shell_ref_coords"]
    shell_lines = []
    for line in minimized_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  ") and len(line) >= 26:
            ch_id = line[21:22].strip() or "A"
            ic_ln = line[26:27].strip()[:1] if len(line) >= 27 else ""
            try:
                rseq = int(line[22:26].strip())
                if (ch_id, rseq, ic_ln) in pocket_res_keys:
                    shell_lines.append(line + "\n")
            except ValueError:
                pass
        elif line.startswith("HETATM") and len(line) >= 54:
            rname = line[17:20].strip().upper()
            if rname in CATALYTIC_METALS or rname in WATER_RESNAMES:
                try:
                    hx = float(line[30:38].strip())
                    hy = float(line[38:46].strip())
                    hz = float(line[46:54].strip())
                    d_sh = float(np.linalg.norm(shell_ref_pts - np.array([[hx, hy, hz]]), axis=1).min())
                    if d_sh <= max(pocket_cutoff_A, metal_cutoff_A if rname in CATALYTIC_METALS else eff_water_cutoff_A):
                        shell_lines.append(line + "\n")
                except ValueError:
                    pass

    shell_pdb = s1_dir / "binding_pocket_5A_shell.pdb"
    shell_pdb.write_text("".join(shell_lines) + "END\n", encoding="utf-8")

    pocket_csv = s1_dir / "pocket_residues_table.csv"
    csv_fields = [
        "residue_id", "res_name", "chain_id", "res_seq",
        "chemical_class", "min_distance_A", "heavy_atom_count",
    ]
    with open(pocket_csv, "w", newline="", encoding="utf-8") as fc:
        writer = csv.DictWriter(fc, fieldnames=csv_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(pocket_data["pocket_residues"])

    box = pocket_data["docking_box"]
    vina_cfg = s1_dir / "vina_grid_box_config.txt"
    vina_cfg.write_text(
        f"receptor = {receptor_pdbqt.name}\n"
        f"center_x = {box['center_x']:.3f}\n"
        f"center_y = {box['center_y']:.3f}\n"
        f"center_z = {box['center_z']:.3f}\n"
        f"size_x = {box['size_x']:.1f}\n"
        f"size_y = {box['size_y']:.1f}\n"
        f"size_z = {box['size_z']:.1f}\n"
        f"exhaustiveness = 8\n",
        encoding="utf-8",
    )

    retained_metals_summary = [
        {
            "res_name": m["res_name"],
            "element": m["element"],
            "ad_type": m.get("metal_ad_type", m["element"].capitalize()),
            "charge": m.get("metal_charge", 2.0),
            "chain_id": m["chain_id"],
            "res_seq": m["res_seq"],
            "x": round(float(m["x"]), 3),
            "y": round(float(m["y"]), 3),
            "z": round(float(m["z"]), 3),
            "min_dist_to_pocket_A": m.get("min_dist_to_pocket_A"),
        }
        for m in retained_metals
    ]

    manifest = {
        "stage": 1,
        "version": STAGE1_VERSION,
        "status": "FAILED_CLASH_GATE" if (strict_gate and clash_gate_verdict == "FAIL") else "COMPLETED",
        "pdb_id": resolved_pid,
        "is_apo": is_apo,
        "box_definition_mode": comp["box_definition_mode"],
        "selected_chain": comp["selected_chain_str"],
        "selected_chains": selected_chains,
        "biological_assembly_expanded": comp["biological_assembly_expanded"],
        "cocrystal_ligand_id": lig_res_name if not is_apo else None,
        "ligand_heavy_atoms": len(lig_atoms) if not is_apo else 0,
        "receptor_heavy_atoms": len(heavy_records),
        "retained_waters_count": len(retained_waters),
        "retained_metals_count": len(retained_metals_summary),
        "retained_metals": retained_metals_summary,
        "pocket_cutoff_A": pocket_cutoff_A,
        "pocket_residue_count": pocket_data["pocket_residue_count"],
        "pocket_residues": pocket_data["pocket_residues"],
        "docking_box": box,
        "backbone_restraint_kcal_mol_A2": round(float(backbone_restraint_kcal), 3),
        "receptor_ligand_clearance_A": pocket_data["receptor_ligand_clearance_A"],
        "post_minimization_closest_heavy_atom_A": pocket_data["post_minimization_closest_heavy_atom_A"],
        "intra_receptor_min_nonbonded_heavy_dist_A": intra_clash_gate["min_nonbonded_heavy_dist_A"],
        "intra_receptor_clash_count": intra_clash_gate["clash_pair_count"],
        "binding_site_heavy_atom_rmsd_A": pocket_data["binding_site_heavy_atom_rmsd_A"],
        "receptor_heavy_atom_rmsd_A": pocket_data["receptor_heavy_atom_rmsd_A"],
        "backbone_heavy_atom_rmsd_A": pocket_data["backbone_heavy_atom_rmsd_A"],
        "intra_receptor_clash_gate": intra_clash_gate,
        "receptor_ligand_clearance_gate": clearance_gate,
        "clash_gate_verdict": clash_gate_verdict,
        "strict_gate": bool(strict_gate),
        "minimization_report": min_info,
        "pdbqt_compiler": pdbqt_compiler,
        "files": {
            "raw_pdb": str(raw_pdb),
            "minimized_receptor_pdb": str(minimized_pdb),
            "receptor_pdbqt": str(receptor_pdbqt),
            "cocrystal_ligand_pdb": str(cocrystal_pdb_path) if cocrystal_pdb_path is not None else None,
            "pocket_shell_pdb": str(shell_pdb),
            "pocket_residues_csv": str(pocket_csv),
            "vina_config_txt": str(vina_cfg),
            "minimized_receptor_sha256": sha256_file(minimized_pdb),
        },
    }

    manifest_path = out_dir_path / "stage1_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    if strict_gate and clash_gate_verdict == "FAIL":
        reasons = []
        if intra_clash_gate["status"] == "FAIL":
            wp = intra_clash_gate.get("worst_pair") or {}
            reasons.append(
                f"intra_receptor_clash_gate FAILED (min_nonbonded_heavy_dist = "
                f"{intra_clash_gate['min_nonbonded_heavy_dist_A']:.3f} Å < {clash_cutoff_A:.2f} Å, "
                f"clash_pairs = {intra_clash_gate['clash_pair_count']}, "
                f"worst_pair = {wp.get('atom_1', '?')}..{wp.get('atom_2', '?')})"
            )
        if clearance_gate["status"] == "FAIL":
            reasons.append(
                f"receptor_ligand_clearance_gate FAILED (receptor_ligand_clearance = "
                f"{clearance_gate['min_clearance_A']:.3f} Å < {clash_cutoff_A:.2f} Å)"
            )
        raise ValueError(
            f"[Stage 1 Strict Clash Gate Failure] Target {resolved_pid} failed steric QC: "
            + "; ".join(reasons)
        )

    return manifest


def run_stage1_for_target(
    pdb_id: Optional[str] = None,
    out_dir: Optional[Union[str, Path]] = None,
    workspace_dir: Optional[Union[str, Path]] = None,
    **kwargs,
) -> dict:
    """
    Unified runner compatibility entrypoint (`ancore_custom_runner.py` Line 480:
    `s1.run_stage1_for_target(pid, wdir)`), accepting `str` or `Path` for `out_dir` / `workspace_dir`
    and arbitrary Stage 1 v2.0 keyword overrides.
    """
    target_dir = out_dir if out_dir is not None else workspace_dir
    if target_dir is None:
        local_p = kwargs.get("local_pdb")
        pid_tmp = derive_pdb_id(pdb_id, Path(local_p) if local_p else None)
        target_dir = Path("workspaces") / pid_tmp

    local_p = kwargs.get("local_pdb")
    resolved_pid = derive_pdb_id(pdb_id, Path(local_p) if local_p is not None else None)

    # Apply built-in benchmark defaults (e.g., 1STP -> preferred_chain="ALL") unless caller overrode them
    if resolved_pid in BENCHMARK_DEFAULTS:
        b_def = BENCHMARK_DEFAULTS[resolved_pid]
        pkt_spec_kw = kwargs.get("pocket_residues_spec") if kwargs.get("pocket_residues_spec") is not None else kwargs.get("pocket_residues")
        if (
            kwargs.get("preferred_chain") is None
            and kwargs.get("chain") is None
            and not kwargs.get("keep_interface_chains")
            and not _extract_chains_from_pocket_spec(pkt_spec_kw)
        ):
            kwargs.setdefault("preferred_chain", b_def["preferred_chain"])
        if (
            kwargs.get("preferred_ligand") is None
            and kwargs.get("ligand") is None
            and not kwargs.get("apo")
        ):
            kwargs.setdefault("preferred_ligand", b_def["preferred_ligand"])

    return run_stage1_target_prep(pdb_id=resolved_pid, out_dir=Path(target_dir), **kwargs)


# ── Command-Line Interface ────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "AnCore v2.0 Stage 1: Multi-Target Receptor Curation, Biological Assembly Expansion, "
            "Metals/Waters Retention, OpenMM AMBER14/GBn2 Relaxation, Eq. 2 Clash Gate & Holo/Apo Pocket Mapping"
        )
    )
    parser.add_argument("--pdb-id", type=str, default=None, help="4-character RCSB PDB ID or custom target ID")
    parser.add_argument("--run-all", action="store_true", help="Run all 5 benchmark targets (1IEP, 3ERT, 1UYG, 1M17, 1STP)")
    parser.add_argument("--include-4wkq", action="store_true", help="Also run custom target 4WKQ alongside the 5 benchmarks")
    parser.add_argument("--local-pdb", type=str, default=None, help="Path to a local .pdb/.pdb.gz structure file")
    parser.add_argument("--out-dir", type=str, default=None, help="Output target workspace directory (default: workspaces/<PDB_ID>)")

    # Chain & Biological Assembly flags
    parser.add_argument("--chain", type=str, default=None, help="Receptor chain(s): single ('A'), list ('A,B'), or 'ALL' (expands REMARK 350 BIOMT)")
    parser.add_argument("--keep-interface-chains", action="store_true", help="Retain biological assembly chains within --interface-cutoff of pocket")
    parser.add_argument("--interface-cutoff", type=float, default=10.0, help="Distance cutoff in Å for --keep-interface-chains (default: 10.0)")
    parser.add_argument("--ligand", type=str, default="AUTO", help="Preferred co-crystal ligand 3-letter residue code (default: AUTO)")

    # Metals & Crystallographic Waters flags
    parser.add_argument("--keep-metals", action="store_true", help="Retain catalytic/structural metals (ZN, MG, FE, MN, CA, CU, CO, NI) near pocket")
    parser.add_argument("--metal-cutoff", type=float, default=6.0, help="Distance cutoff in Å for --keep-metals (default: 6.0)")
    parser.add_argument(
        "--keep-waters",
        nargs="?",
        const=True,
        default=False,
        help="Retain bridging crystallographic waters (flag for 5.0 Å default, or pass float cutoff e.g. --keep-waters 4.0)",
    )
    parser.add_argument("--water-cutoff", type=float, default=None, help="Distance cutoff in Å for retaining bridging waters (default: 5.0)")

    # Apo / Custom Pocket & Box Definition flags
    parser.add_argument("--apo", action="store_true", help="Treat structure as apo / ligand-free (ignores co-crystal ligands)")
    parser.add_argument(
        "--center", "--box-center",
        dest="box_center",
        nargs=3,
        type=float,
        default=None,
        metavar=("X", "Y", "Z"),
        help="Explicit 3D search box center (x y z) in Å",
    )
    parser.add_argument(
        "--size", "--box-size",
        dest="box_size",
        nargs=3,
        type=float,
        default=None,
        metavar=("SX", "SY", "SZ"),
        help="Explicit 3D search box dimensions (sx sy sz) in Å",
    )
    parser.add_argument(
        "--pocket-residues",
        type=str,
        default=None,
        help="Comma-separated pocket residue specifiers (e.g. 'A:315,A:318,A:381' or '315,318,381')",
    )
    parser.add_argument("--pocket-cutoff", type=float, default=5.0, help="Active-site pocket residue cutoff in Å (default: 5.0)")
    parser.add_argument("--padding", type=float, default=4.0, help="Search box padding in Å (default: 4.0)")

    # Physics, Restraints & Clash Gate QC flags
    parser.add_argument("--ph", type=float, default=7.4, help="Protonation pH (default: 7.4)")
    parser.add_argument("--max-iters", type=int, default=200, help="Maximum OpenMM L-BFGS minimization iterations (default: 200)")
    parser.add_argument(
        "--backbone-restraint-kcal",
        type=float,
        default=10.0,
        help="Harmonic restraint constant on backbone (N, CA, C) atoms in kcal/mol/Å² (default: 10.0)",
    )
    parser.add_argument("--clash-cutoff", type=float, default=2.10, help="Steric clash gate threshold in Å for Eq. 2 (default: 2.10)")
    parser.add_argument("--strict-gate", action="store_true", help="Raise ValueError if any active steric clash gate fails")

    args, _ = parser.parse_known_args()

    cwd = Path.cwd()
    search_dirs = [
        cwd / "benchmarks",
        cwd.parent / "benchmarks",
        cwd.parent / "AnCore-Scientific-Studio" / "benchmarks",
    ]

    # Run multi-target benchmark suite ONLY when --run-all is passed or neither --pdb-id nor --local-pdb was specified
    if args.run_all or (args.pdb_id is None and args.local_pdb is None):
        targets = list(BENCHMARK_SUITE)
        if args.include_4wkq:
            targets.append(CUSTOM_4WKQ_TARGET)
        base_out = Path(args.out_dir) if args.out_dir else Path("workspaces")

        print("=" * 124)
        print("ANCORE v2.0 — STAGE 1 MULTI-TARGET SUITE: BIOLOGICAL ASSEMBLIES + AMBER14/GBn2 + EQ. 2 CLASH GATE + 5.0 Å POCKET MAPPING")
        print("=" * 124)
        print(
            f"{'PDB':<6} {'Chains':<9} {'Ligand':<7} {'5Å Res':<7} {'Box Size (Å)':<16} "
            f"{'IntraMin':<9} {'Clearance':<10} {'BS_RMSD':<8} {'E_post (kcal/mol)':<18} {'Gate'}"
        )
        print("-" * 124)

        summary_rows = []
        for t in targets:
            pid = t["pdb_id"]
            t_dir = base_out / pid
            m = run_stage1_target_prep(
                pdb_id=pid,
                out_dir=t_dir,
                preferred_chain=args.chain if args.chain is not None else t["preferred_chain"],
                preferred_ligand=args.ligand if args.ligand != "AUTO" else t["preferred_ligand"],
                ph=args.ph,
                pocket_cutoff_A=args.pocket_cutoff,
                box_padding_A=args.padding,
                search_dirs=search_dirs,
                keep_interface_chains=args.keep_interface_chains,
                interface_cutoff_A=args.interface_cutoff,
                keep_metals=args.keep_metals,
                metal_cutoff_A=args.metal_cutoff,
                keep_waters=args.keep_waters,
                water_cutoff_A=args.water_cutoff,
                apo=args.apo,
                box_center=args.box_center,
                box_size=args.box_size,
                pocket_residues_spec=args.pocket_residues,
                backbone_restraint_kcal=args.backbone_restraint_kcal,
                max_iters=args.max_iters,
                clash_cutoff_A=args.clash_cutoff,
                strict_gate=args.strict_gate,
            )
            box = m["docking_box"]
            min_rep = m["minimization_report"]
            bsize = f"{box['size_x']:.1f}x{box['size_y']:.1f}x{box['size_z']:.1f}"
            intra_d = m["intra_receptor_min_nonbonded_heavy_dist_A"]
            clr = m["receptor_ligand_clearance_A"]
            clr_str = f"{clr:.3f}" if clr is not None else "N/A_APO"
            lig_str = m["cocrystal_ligand_id"] or "APO"
            bs_rmsd = m["binding_site_heavy_atom_rmsd_A"]
            e_post = min_rep.get("energy_post_kcal_mol", 0.0)
            print(
                f"{pid:<6} {m['selected_chain'][:8]:<9} {lig_str:<7} {m['pocket_residue_count']:<7d} "
                f"{bsize:<16} {intra_d:<9.3f} {clr_str:<10} {bs_rmsd:<8.3f} {e_post:<18,.2f} {m['clash_gate_verdict']}"
            )
            summary_rows.append(m)

        print("=" * 124)
        suite_json = base_out / "stage1_suite_summary.json"
        suite_json.write_text(json.dumps(summary_rows, indent=2), encoding="utf-8")
        print(f"Saved multi-target Stage 1 v2.0 summary -> {suite_json}")
        return

    # Single custom or benchmark target execution
    local_pdb = Path(args.local_pdb) if args.local_pdb else None
    resolved_pid = derive_pdb_id(args.pdb_id, local_pdb)
    out_dir = Path(args.out_dir) if args.out_dir else Path("workspaces") / resolved_pid

    default_chain = args.chain
    if (
        default_chain is None
        and local_pdb is None
        and resolved_pid in BENCHMARK_DEFAULTS
        and not args.keep_interface_chains
        and not _extract_chains_from_pocket_spec(args.pocket_residues)
    ):
        default_chain = BENCHMARK_DEFAULTS[resolved_pid]["preferred_chain"]

    m = run_stage1_target_prep(
        pdb_id=resolved_pid,
        out_dir=out_dir,
        local_pdb=local_pdb,
        preferred_chain=default_chain,
        preferred_ligand=args.ligand,
        ph=args.ph,
        pocket_cutoff_A=args.pocket_cutoff,
        box_padding_A=args.padding,
        search_dirs=search_dirs,
        keep_interface_chains=args.keep_interface_chains,
        interface_cutoff_A=args.interface_cutoff,
        keep_metals=args.keep_metals,
        metal_cutoff_A=args.metal_cutoff,
        keep_waters=args.keep_waters,
        water_cutoff_A=args.water_cutoff,
        apo=args.apo,
        box_center=args.box_center,
        box_size=args.box_size,
        pocket_residues_spec=args.pocket_residues,
        backbone_restraint_kcal=args.backbone_restraint_kcal,
        max_iters=args.max_iters,
        clash_cutoff_A=args.clash_cutoff,
        strict_gate=args.strict_gate,
    )

    box = m["docking_box"]
    min_rep = m["minimization_report"]
    hotspots_str = ", ".join(r["residue_id"] for r in m["pocket_residues"][:8])
    lig_label = "APO (Ligand-Free)" if m["is_apo"] else f"{m['cocrystal_ligand_id']} ({m['ligand_heavy_atoms']} heavy atoms)"
    clr = m["receptor_ligand_clearance_A"]
    clr_line = (
        f"{clr:.3f} Å ({m['receptor_ligand_clearance_gate']['status']})"
        if clr is not None
        else "N/A_APO (Apo Mode)"
    )

    print("=" * 94)
    print(f"ANCORE v2.0 — STAGE 1 COMPLETED: {m['pdb_id']} (Chains: {m['selected_chain']} | Mode: {m['box_definition_mode']})")
    print("=" * 94)
    print(f"  Receptor Heavy Atoms     : {m['receptor_heavy_atoms']} (Metals: {m['retained_metals_count']}, Waters: {m['retained_waters_count']})")
    print(f"  Reference Ligand         : {lig_label}")
    print(f"  PDBFixer + OpenMM AMBER14: E_pre = {min_rep.get('energy_pre_kcal_mol')} -> E_post = {min_rep.get('energy_post_kcal_mol')} kcal/mol")
    print(f"  Backbone Restraint       : {m['backbone_restraint_kcal_mol_A2']:.1f} kcal/mol/Å² (Backbone RMSD = {m['backbone_heavy_atom_rmsd_A']:.4f} Å)")
    print(f"  Binding-Site Heavy RMSD  : {m['binding_site_heavy_atom_rmsd_A']:.4f} Å (Full Receptor RMSD = {m['receptor_heavy_atom_rmsd_A']:.4f} Å)")
    print(f"  Intra-Receptor Clash Eq.2: min d_ij = {m['intra_receptor_min_nonbonded_heavy_dist_A']:.3f} Å ({m['intra_receptor_clash_gate']['status']})")
    print(f"  Receptor-Ligand Clearance: {clr_line}")
    print(f"  Overall Clash Verdict    : {m['clash_gate_verdict']}")
    print(f"  5.0 Å Pocket Residues    : {m['pocket_residue_count']} residues ({hotspots_str}{'...' if m['pocket_residue_count'] > 8 else ''})")
    print(f"  Docking Box Center (Å)   : ({box['center_x']:.2f}, {box['center_y']:.2f}, {box['center_z']:.2f})")
    print(f"  Docking Box Size (Å)     : {box['size_x']:.1f} x {box['size_y']:.1f} x {box['size_z']:.1f} (Volume = {box['volume_A3']:,.1f} Å³)")
    print(f"  Manifest Written         : {out_dir / 'stage1_manifest.json'}")
    print("=" * 94)


if __name__ == "__main__":
    main()
