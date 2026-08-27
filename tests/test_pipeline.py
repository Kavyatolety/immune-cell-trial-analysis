import sqlite3
import tempfile
import unittest
from pathlib import Path

from load_data import load
from analysis import frequencies, statistics, subset

CSV = """project,subject,condition,age,sex,treatment,response,sample,sample_type,time_from_treatment_start,b_cell,cd8_t_cell,cd4_t_cell,nk_cell,monocyte
p1,s1,melanoma,50,M,miraclib,yes,a,PBMC,0,20,20,20,20,20
p1,s2,melanoma,55,F,miraclib,no,b,PBMC,0,10,20,30,20,20
"""

class PipelineTest(unittest.TestCase):
    def test_load_frequency_statistics_and_subset(self):
        with tempfile.TemporaryDirectory() as d:
            csv = Path(d) / "cell-count.csv"; db = Path(d) / "trial.db"
            csv.write_text(CSV, encoding="utf-8")
            result = load(csv, db)
            self.assertEqual(result["cell_counts"], 10)
            with sqlite3.connect(db) as con:
                freq = frequencies(con)
                self.assertEqual(len(freq), 10)
                self.assertAlmostEqual(freq.groupby("sample").percentage.sum().iloc[0], 100)
                from analysis import responder_data
                stats = statistics(responder_data(con))
                self.assertEqual(len(stats), 5)
                self.assertIn("significant_unadjusted_0_05", stats.columns)
                self.assertIn("significant_fdr_0_05", stats.columns)
                baseline, summary = subset(con)
                self.assertEqual(len(baseline), 2)
                self.assertEqual(summary["melanoma_male_responder_average_b_cells_at_time_0"], 20.0)
            con.close()

if __name__ == "__main__": unittest.main()
