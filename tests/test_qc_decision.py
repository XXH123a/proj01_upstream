import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "02_scripts"))
import generate_cellranger_qc_report as qc


def base_inputs():
    sample_row = {"GEX: Cells": 1221, "GEX: Median genes per cell": 3290}
    metrics = {
        "Q30 barcodes": 0.94,
        "Q30 UMI": 0.92,
        "Q30 RNA read": 0.90,
        "Valid barcodes": 0.97,
        "Valid UMI Sequences": 0.99,
        "Confidently mapped reads in cells": 0.95,
        "Confidently mapped to transcriptome": 0.81,
        "Confidently mapped to intergenic regions": 0.04,
        "Sequencing saturation": 0.71,
        "Mean reads per cell": 54547,
        "Cells": 1221,
    }
    cell_stats = {
        "n_cells": 1221,
        "median_mt": 6.76,
        "n_high_mt_20": 48,
        "pct_high_mt_20": 0.039,
        "n_low_gene_500": 43,
        "pct_low_gene_500": 0.035,
    }
    return sample_row, metrics, cell_stats


class TestQCDecisionEngine(unittest.TestCase):
    def test_all_pass(self):
        sr, m, cs = base_inputs()
        overall, findings = qc.diagnose_sample(sr, m, cs)
        self.assertTrue(overall.startswith("ALL PASS"))
        self.assertTrue(any("DELIVER_TO_DOWNSTREAM" in f[0] for f in findings))

    def test_resequence_on_low_q30(self):
        sr, m, cs = base_inputs()
        m["Q30 RNA read"] = 0.55
        overall, findings = qc.diagnose_sample(sr, m, cs)
        self.assertTrue(overall.startswith("ACTION REQUIRED"))
        self.assertTrue(any("RESEQUENCE_RUN" in f[0] for f in findings))

    def test_add_depth_on_low_saturation(self):
        sr, m, cs = base_inputs()
        m["Sequencing saturation"] = 0.35
        m["Mean reads per cell"] = 12000
        overall, findings = qc.diagnose_sample(sr, m, cs)
        self.assertTrue(any("ADD_DEPTH" in f[0] for f in findings))

    def test_reprep_when_saturated_but_low_genes(self):
        sr, m, cs = base_inputs()
        m["Sequencing saturation"] = 0.78
        m["Mean reads per cell"] = 45000
        sr["GEX: Median genes per cell"] = 320
        overall, findings = qc.diagnose_sample(sr, m, cs)
        self.assertTrue(any("REPREP_EXHAUSTED" in f[0] for f in findings))

    def test_check_ref_on_low_transcriptome(self):
        sr, m, cs = base_inputs()
        m["Confidently mapped to transcriptome"] = 0.12
        overall, findings = qc.diagnose_sample(sr, m, cs)
        self.assertTrue(any("CHECK_REF_OR_REPREP" in f[0] for f in findings))


if __name__ == "__main__":
    unittest.main()
