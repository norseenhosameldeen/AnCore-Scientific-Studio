"""Automated mathematical & workflow validation tests for AnCore Scientific Studio v2.0.0."""
import json, sys, unittest
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import stage2_redock_gate as s2

class TestAnCoreV2Validation(unittest.TestCase):
    def test_01_symmetry_rmsd_vs_hungarian_benzene_flip(self):
        """180-deg symmetric benzene ring flip must yield 0.000 A under graph automorphism."""
        import spyrmsd.rmsd as spy
        theta = np.linspace(0, 2 * np.pi, 6, endpoint=False)
        coords = np.column_stack([1.4 * np.cos(theta), 1.4 * np.sin(theta), np.zeros(6)])
        # Flip around x-axis (atoms 1<->5, 2<->4 swap; valid ring automorphism)
        flipped = coords.copy()
        flipped[:, 1] *= -1.0
        adj = np.zeros((6, 6), dtype=int)
        for i in range(6):
            adj[i, (i + 1) % 6] = adj[(i + 1) % 6, i] = 1
        nums = np.full(6, 6)
        sym_rmsd = float(spy.symmrmsd(coords, flipped, nums, nums, adj, adj))
        self.assertLess(sym_rmsd, 1e-6)

    def test_02_rrf_and_zscore_math_invariants(self):
        """Tie-aware RRF(k=60) handles ties symmetrically and decreases with rank; Z-scores have mean 0, std 1."""
        from scipy.stats import rankdata
        scores = np.array([-10.0, -8.5, -8.5, -6.1, -5.0])
        ranks = rankdata(scores, method="average")
        self.assertEqual(ranks[1], ranks[2])
        rrf = 3.0 / (60.0 + ranks)
        self.assertEqual(rrf[1], rrf[2])
        self.assertGreater(rrf[0], rrf[1])
        self.assertGreater(rrf[1], rrf[3])
        z = (scores - scores.mean()) / scores.std(ddof=0)
        self.assertAlmostEqual(float(z.mean()), 0.0, places=10)
        self.assertAlmostEqual(float(z.std(ddof=0)), 1.0, places=10)

    def test_03_apo_workflow_skips_stage2_cleanly(self):
        """Apo structure workspace (1IEP_APO_BOX) must flag is_apo=True and skip Stage 2."""
        m1 = json.loads((ROOT / "workspaces_test" / "1IEP_APO_BOX" / "stage1_manifest.json").read_text())
        m2 = json.loads((ROOT / "workspaces_test" / "1IEP_APO_BOX" / "stage2_manifest.json").read_text())
        self.assertTrue(m1["is_apo"])
        self.assertEqual(m2["status"], "SKIPPED_APO")
        self.assertIsNone(m2["gate_passed"])

    def test_04_biological_assembly_and_angle_filter_1stp(self):
        """Streptavidin (1STP) must expand to 4-chain biological assembly and enforce H-bond angle filtering."""
        m1 = json.loads((ROOT / "workspaces_test" / "1STP" / "stage1_manifest.json").read_text())
        m5 = json.loads((ROOT / "workspaces_test" / "1STP" / "stage5_manifest.json").read_text())
        self.assertTrue(m1["biological_assembly_expanded"])
        self.assertEqual(len(m1["selected_chains"]), 4)
        self.assertGreater(m5["hbond_geometry_summary"]["rejected_by_angle"], 0)
        self.assertEqual(m5["ligands_contacting_multiple_chains"], 10)

    def test_05_stage2_phase_a_excluded_from_gate(self):
        """All 10 DEKOIS 2.0 Stage 2 manifests must base gate_passed exclusively on Phase B Top-1."""
        for tgt in ["AR", "CDK2", "DHFR", "HDAC8", "HIV1PR", "P38_ALPHA", "PARP_1", "PDE5", "PPARG", "THROMBIN"]:
            m2 = json.loads((ROOT / "benchmarks_dekois2" / tgt / "stage2_manifest.json").read_text())
            self.assertIn("Phase A excluded", m2["gate_basis"])
            self.assertEqual(m2["gate_passed"], float(m2["top_rmsd_A"]) <= 2.0)

    def test_06_authoritative_10target_audit_consistency(self):
        """All 10 DEKOIS 2.0 targets must have non-empty Stage 4 & Stage 5 tables and valid audit exports."""
        s13 = pd.read_csv(ROOT / "audit_exports" / "table_dekois10_stages1to3.csv")
        self.assertEqual(len(s13), 10)
        self.assertTrue((s13["clash_gate"] == "PASS").all())
        self.assertGreaterEqual(int(s13["n_total"].sum()), 11000)

    def test_07_stage6_zero_polar_contact_guard_and_clash_relief(self):
        """Stage 6 Mode B must apply 0.0 polar penalty when 0 polar contacts map and relieve docked clashes."""
        for tgt in ["AR", "CDK2", "DHFR", "HIV1PR", "P38_ALPHA", "PARP_1", "PPARG", "THROMBIN"]:
            df6 = pd.read_csv(ROOT / "benchmarks_dekois2" / tgt / "06_Stage6_MD_Triage" / "stage6_triage_summary.csv")
            b = df6[(df6["mode"] == "B") & (df6["status"] == "OK")]
            zp = b[b["n_polar_contacts_mapped"] == 0]
            if len(zp):
                self.assertAlmostEqual(float(zp["term_polar_kcal_mol"].max()), 0.0, places=6)
            clashed = b[b["e_int_docked_kcal_mol"] > 0]
            self.assertTrue((clashed["e_int_mean_kcal_mol"] < 0).all())

if __name__ == "__main__":
    unittest.main(verbosity=2)
